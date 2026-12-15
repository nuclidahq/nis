"""
Get and build PREPRO: prustpro, the Rust port of the PREPRO codes in the rustjoy repository (needs git and cargo).

prustpro gives the same output as the Fortran PREPRO, byte for byte, and is about 2 times faster. It is one program
with a subcommand for each PREPRO code; called through a link with the name of a code (linear, recent, ...), it runs
that code. So 'tools' makes <prefix>/prepro/<code> links to it, and the processing runs them as before.

The NJOY step uses the Python package rustjoy (pip install 'rustjoy>=0.4,<0.5'), not this build. The NJOY2016
repository is cloned (it is not built), because the processing tests use its test files.
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

from .pipeline import PREPRO_CODES, Tools

NJOY_REPO = "https://github.com/njoy/NJOY2016"
RUSTJOY_REPO = "https://github.com/nuclidahq/rustjoy"
# the rustjoy release of prustpro: the same as the Python package (pipeline.RUSTJOY)
RUSTJOY_TAG = "v0.4.0"


def default_tools(prefix: Path) -> Tools:
    return Tools(prepro_dir=Path(prefix) / "prepro")


def _run(command: list, cwd: Path = None) -> None:
    print("+", " ".join(str(c) for c in command), file=sys.stderr, flush=True)
    subprocess.run([str(c) for c in command], cwd=cwd, check=True)


def _clone(repo: str, folder: Path, ref: str = None) -> None:
    if folder.is_dir():
        print(f"{folder} is there, not cloned again", file=sys.stderr)
        return
    command = ["git", "clone", "--depth", "1"] + (["--branch", ref] if ref else []) + [repo, folder]
    _run(command)


def build_prepro(source: Path, prefix: Path, jobs: int) -> Path:
    """
    Build prustpro, copy it to <prefix>/prepro, and make a link to it there for each PREPRO code that the
    processing uses (relative links: the folder can move, and it does not need the build folder).
    """
    _run(["cargo", "build", "--release", "--locked", "--bin", "prustpro", "-j", jobs], cwd=source)
    target = Path(prefix) / "prepro"
    target.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source / "target" / "release" / "prustpro", target / "prustpro")
    for code in PREPRO_CODES:
        link = target / code
        # a Fortran program of an older 'tools' is replaced
        if link.exists() or link.is_symlink():
            link.unlink()
        link.symlink_to("prustpro")
    return target


def build(prefix: Path, jobs: int = None, rustjoy_ref: str = RUSTJOY_TAG) -> Tools:
    """Clone into <prefix>/src and build. Run it again to build again (the clones are kept)."""
    for program in ("git", "cargo"):
        if shutil.which(program) is None:
            raise SystemExit(f"{program} is needed to build prustpro (PREPRO)")
    jobs = jobs or os.cpu_count() or 1
    prefix = Path(prefix)
    sources = prefix / "src"
    sources.mkdir(parents=True, exist_ok=True)
    _clone(NJOY_REPO, sources / "NJOY2016")  # only for the test files
    _clone(RUSTJOY_REPO, sources / f"rustjoy-{rustjoy_ref}", rustjoy_ref)
    build_prepro(sources / f"rustjoy-{rustjoy_ref}", prefix, jobs)
    tools = default_tools(prefix)
    tools.check_prepro()  # the rustjoy Python package is not needed to build prustpro
    return tools
