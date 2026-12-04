#!/usr/bin/env python3
"""
Build the NIS runtime image for one library, from the processed data in data/.

Process the data first (processing/process.py or workflow.py data), then for example:

    python3 docker/build_image.py --reactions jeff4 --decay jeff4                # image nis:jeff4-jeff4
    python3 docker/build_image.py --reactions tendl2025 --decay jeff4 --yields jeff4   # nis:tendl2025-jeff4
    python3 docker/build_image.py --decay jeff311                                 # decay only: nis:decay-jeff311
    python3 docker/build_image.py --reactions jeff4 --decay jeff4 --platform linux/amd64   # for an amd64 VM

The tag of the image is nis:<reactions>-<decay> (a Docker tag can not have a +). The label in library.json is
<reactions>+<decay>, the same as the labels of the benchmark results. Give another tag with --tag.

The files are data/<decay>.dec, data/<reactions>.reac, data/<yields>.nfy and data/<yields>.sfy. Give other
files with --decay-file, --reactions-file, --nfy-file and --sfy-file. The script puts the files in a temporary
folder (links, not copies, when it can), with the names that docker/Dockerfile uses, and runs docker build.
It needs only Python 3.9 or newer and docker.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# a Docker image reference with no digest: [registry[:port]/]name[/name...][:tag]
_COMPONENT = r"[a-z0-9]+(?:(?:[._]|__|-+)[a-z0-9]+)*"
_HOST = r"[a-zA-Z0-9](?:[a-zA-Z0-9-]*[a-zA-Z0-9])?"
_DOMAIN = rf"{_HOST}(?:\.{_HOST})*(?::[0-9]+)?"
IMAGE_REFERENCE = re.compile(rf"(?:{_DOMAIN}/)?{_COMPONENT}(?:/{_COMPONENT})*(?::[A-Za-z0-9_][A-Za-z0-9_.-]{{0,127}})?")


def valid_tag(tag: str) -> bool:
    """If tag is a valid Docker image reference (name and tag, e.g. nis:jeff4-jeff4 or ghcr.io/me/nis:jeff4-jeff4)."""
    name = tag.rsplit(":", 1)[0] if ":" in tag.rsplit("/", 1)[-1] else tag
    return len(name) <= 255 and IMAGE_REFERENCE.fullmatch(tag) is not None


def put(src: Path, dst: Path):
    """Link src to dst, or copy it if a link is not possible (another file system)."""
    if not src.is_file():
        sys.exit(f"error: {src} does not exist, process the data first (processing/process.py)")
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--decay", default="jeff4", help="the decay library (default jeff4)")
    parser.add_argument("--reactions", help="the reaction library, e.g. jeff4 or tendl2025 (none: decay only)")
    parser.add_argument("--yields", help="the fission yield library (default: the same as --decay, if there)")
    parser.add_argument("--decay-file", type=Path)
    parser.add_argument("--reactions-file", type=Path)
    parser.add_argument("--nfy-file", type=Path)
    parser.add_argument("--sfy-file", type=Path)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data")
    parser.add_argument("--tag", help="the image tag (default nis:<reactions>-<decay>, or nis:decay-<decay>)")
    parser.add_argument("--platform", help="e.g. linux/amd64: build for a VM with another CPU than this machine "
                                           "(an Apple Silicon Mac builds linux/arm64 if not given)")
    parser.add_argument("--dry-run", action="store_true", help="show the docker command and stop")
    args = parser.parse_args()

    data = args.data_dir
    decay = args.decay_file or data / f"{args.decay}.dec"
    reactions = args.reactions_file or (data / f"{args.reactions}.reac" if args.reactions else None)
    yields = args.yields or args.decay
    nfy = args.nfy_file or data / f"{yields}.nfy"
    sfy = args.sfy_file or data / f"{yields}.sfy"
    # the yields are optional, unless they are asked for
    explicit_yields = args.yields or args.nfy_file or args.sfy_file

    # the label of the data (library.json) is <reactions>+<decay>, but a Docker tag can not have a +
    label = f"{args.reactions}+{args.decay}" if args.reactions else f"decay-{args.decay}"
    tag = args.tag or (f"nis:{args.reactions}-{args.decay}" if args.reactions else f"nis:decay-{args.decay}")
    if not valid_tag(tag):
        what = "--tag" if args.tag else "the tag from --reactions and --decay"
        sys.exit(f"error: {tag!r} ({what}) is not a valid Docker image tag: use lowercase letters, digits and "
                 f". _ - in the name, e.g. nis:jeff4-jeff4 (give another with --tag)")

    with tempfile.TemporaryDirectory(prefix="nisdata-", dir=data if data.is_dir() else None) as tmp:
        ctx = Path(tmp)
        put(decay, ctx / "decay.dec")
        if reactions:
            put(reactions, ctx / "reactions.reac")
        library = {"label": label, "decay": args.decay, "reactions": args.reactions, "yields": None}
        for src, name in ((nfy, "yields.nfy"), (sfy, "yields.sfy")):
            if src.is_file():
                put(src, ctx / name)
                library["yields"] = yields
            elif explicit_yields:
                sys.exit(f"error: {src} does not exist")
        (ctx / "library.json").write_text(json.dumps(library, indent=2) + "\n")
        print(f"library.json: {json.dumps(library)}", flush=True)

        cmd = ["docker", "build", "-f", str(ROOT / "docker" / "Dockerfile"),
               "--build-context", f"nisdata={ctx}", "-t", tag]
        if args.platform:
            cmd += ["--platform", args.platform]
        cmd.append(str(ROOT))
        print(" ".join(cmd), flush=True)
        if args.dry_run:
            return 0
        return subprocess.call(cmd)


if __name__ == "__main__":
    sys.exit(main())
