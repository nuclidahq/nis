"""Download the nuclear data that NIS needs: the decay data, the fission yields and the neutron cross sections."""

import gzip
import hashlib
import lzma
import os
import re
import shutil
import sys
import urllib.request
import warnings
from pathlib import Path
from typing import NamedTuple

from ._nisdata import custom, fetch, libraries, pipeline

# The decay data and the fission yields, ready to use, are on a GitHub release of NIS (made by
# .github/workflows/data.yml). A new data release (data-v2, ...) is made when a library changes or is added.
DATA_RELEASE = "data-v1"
RELEASE_URL = "https://github.com/nuclidahq/nis/releases/download/{tag}/{name}"
SUMS = "SHA256SUMS"


class CrossSections(NamedTuple):
    """A release of github.com/nuclidahq/datasets, which never changes: its tag, the file for NIS and its SHA-256."""
    tag: str
    name: str
    sha256: str


# The neutron cross sections are on the releases of nuclidahq/datasets, one for each library. For a new version of the
# data, change the tag, the name and the SHA-256 (from SHA256SUMS of the release): the old files are then replaced.
CROSS_SECTIONS_URL = "https://github.com/nuclidahq/datasets/releases/download/{tag}/{name}"
CROSS_SECTIONS = {
    "jeff4": CrossSections("jeff40-groupwise-v1", "jeff40-groupwise-293K-v1.reac.gz",
                           "aa8e672fdcfa819e02d2f490c587832fb05be673458be9aa59c5b51a62e46a95"),
    "endfbviii1": CrossSections("endfbviii1-groupwise-v1", "endfbviii1-groupwise-293K-v1.reac.gz",
                                "a45e417966076bcb22abdf18a020cfcd509a1a8675c93d62fced3c4f11144574"),
}

_SUFFIX = {"decay": "dec", "nfy": "nfy", "sfy": "sfy", "reactions": "reac"}
# the parts that download() gets with source="original" if no parts are given: the cross sections need rustjoy
_ORIGINAL = ("decay", "nfy", "sfy")


def _has(lib, part: str) -> bool:
    return getattr(lib, "neutron" if part == "reactions" else part) is not None


def _parts(lib) -> list:
    return [part for part in _SUFFIX if _has(lib, part)]


# the libraries and the files that download() can get: {key: [parts]}
LIBRARIES = {key: _parts(lib) for key, lib in libraries.LIBRARIES.items()}


def data_folder() -> Path:
    """
    The folder of the downloads: $NIS_DATA if it is set, else <cache>/nis, where <cache> is
    $XDG_CACHE_HOME or ~/.cache.
    """
    if os.environ.get("NIS_DATA"):
        return Path(os.environ["NIS_DATA"]).expanduser()
    cache = os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    return Path(cache).expanduser() / "nis"


def processed_folder() -> Path:
    """The folder of the libraries that nis.data.process made."""
    return data_folder() / "libraries"


def processed_libraries() -> dict:
    """The libraries that nis.data.process made: {name: {"title": ..., "files": {part: path}, ...}}."""
    return custom.find_libraries(processed_folder())


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _sums(tag: str) -> dict:
    """{file name: SHA-256} of the files of the data release."""
    request = urllib.request.Request(RELEASE_URL.format(tag=tag, name=SUMS), headers={"User-Agent": fetch.USER_AGENT})
    with urllib.request.urlopen(request, timeout=120) as response:
        text = response.read().decode()
    sums = {}
    for line in text.splitlines():
        if line.strip():
            digest, name = line.split()
            sums[name.lstrip("*")] = digest
    return sums


def _from_release(name: str, target: Path, sums: dict, tag: str) -> Path:
    """Download <name>.xz of the data release, check its SHA-256, and unpack it to target."""
    packed = f"{name}.xz"
    if packed not in sums:
        raise ValueError(f"the data release {tag} has no {packed}")
    return _download_packed(RELEASE_URL.format(tag=tag, name=packed), packed, sums[packed], target)


def _download_packed(url: str, packed: str, sha256: str, target: Path) -> Path:
    """Download a .xz or .gz file, check its SHA-256, and unpack it to target."""
    path = fetch.download(url, target.parent / "raw" / packed)
    found = _sha256(path)
    if found != sha256:
        path.unlink()
        raise ValueError(f"{packed}: the SHA-256 is {found}, not {sha256}. The download is removed, try again")
    partial = target.with_suffix(target.suffix + ".part")
    with (gzip.open if packed.endswith(".gz") else lzma.open)(path) as src, open(partial, "wb") as out:
        shutil.copyfileobj(src, out, 1 << 20)
    partial.replace(target)
    path.unlink()
    return target


def _is_old(path: Path, release: CrossSections) -> bool:
    """
    If a cross section file is from an older release, or from an older version of the processing (its first line gives
    them). The JEFF-4.0 file of the NIS data release data-v1 is one: its (n,p) of Cl35 and (n,alpha) of O16 are wrong.
    """
    with open(path, errors="replace") as f:
        first = f.readline()
    processing = re.search(r"nisdata (\d+)\)", first)
    if processing:
        return int(processing[1]) < pipeline.VERSION
    dataset = re.search(r"\S+-groupwise-v\d+", first)
    return dataset is not None and dataset[0] != release.tag


def _cross_sections(lib, target: Path) -> Path:
    """Download the cross sections of a library from nuclidahq/datasets."""
    release = CROSS_SECTIONS[lib.key]
    print(f"{lib.title} reactions: from the release {release.tag} of github.com/nuclidahq/datasets", file=sys.stderr)
    return _download_packed(CROSS_SECTIONS_URL.format(tag=release.tag, name=release.name), release.name,
                            release.sha256, target)


def _replace_old(lib, target: Path) -> None:
    """Replace an old cross section file. With no connection, the old file stays, with a warning."""
    print(f"{target} is from an older release, so it is replaced", file=sys.stderr)
    try:
        _cross_sections(lib, target)
    except OSError as e:
        warnings.warn(f"{target} is from an older release, which has known errors, and the download of the new file "
                      f"failed ({e}). The old file is used", stacklevel=3)
        return
    cache = target.with_suffix(".nisreac")
    if cache.is_file():
        warnings.warn(f"{cache} was made from the old {target.name}: make it again", stacklevel=3)


def _from_original(lib, part: str, folder: Path) -> Path:
    """Download the raw file of the publisher (NEA, NNDC), check its MD5, and make the NIS data file here."""
    raw = folder / "raw" / lib.key
    target = libraries.make(lib, part, raw.parent, folder, force=True)
    # the raw download is not needed after the file is made: remove it to save space
    (raw / getattr(lib, part).name).unlink(missing_ok=True)
    return target


def download(library: str = "jeff4", parts=None, folder=None, force: bool = False,
             source: str = "release") -> dict:
    """
    Download the nuclear data of a library, as NIS data files.

    library: "jeff4" (JEFF-4.0: all the parts), "jeff311" (JEFF-3.1.1: decay data and yields), "endfbvii1"
             (ENDF/B-VII.1: decay data), "endfbviii0" (ENDF/B-VIII.0: decay data) or "endfbviii1" (ENDF/B-VIII.1:
             cross sections).
    parts:   a list of "decay" (the decay data), "nfy" (the neutron induced fission yields), "sfy" (the
             spontaneous fission yields) and "reactions" (the neutron cross sections in 1102 groups, JEFF-4.0:
             223 MB to download and 930 MB on disk). None: all the files of the library (with source="original":
             all but the reactions).
    folder:  where the files go. None: data_folder().
    force:   download the files again, also if they are there.
    source:  "release": the NIS data files on GitHub, made from the files of the publisher (fast): the cross
             sections from the releases of nuclidahq/datasets, the other parts from the NIS data release.
             "original": the raw files of the publisher (the NEA or the NNDC), made into NIS data files here. Not
             for "reactions": they need NJOY and PREPRO, see processing/README.md.

    Returns {part: path of the file}, for example {"decay": ".../jeff4.dec", "nfy": ".../jeff4.nfy", ...}.
    A file that is there is not downloaded again, but a cross section file of an older release is replaced. Each
    download is checked (SHA-256 or MD5).
    """
    lib = libraries.get(library)
    if parts is None:
        parts = [p for p in _parts(lib) if source != "original" or p in _ORIGINAL]
    parts = list(parts)
    for part in parts:
        if part not in _SUFFIX:
            raise ValueError(f"no part '{part}', the parts are: {', '.join(_SUFFIX)}")
        if not _has(lib, part):
            raise ValueError(f"{lib.title} has no '{part}' file, it has: {', '.join(_parts(lib))}")
    if source not in ("release", "original"):
        raise ValueError(f"no source '{source}', the sources are: release, original")
    if source == "original" and ("reactions" in parts or not parts):
        raise ValueError("the reactions are made with NJOY and PREPRO, so they come only from the "
                         "release (source='release'), or see processing/README.md")
    folder = Path(folder).expanduser() if folder is not None else data_folder()
    folder.mkdir(parents=True, exist_ok=True)
    files, sums = {}, None
    for part in parts:
        target = folder / f"{lib.key}.{_SUFFIX[part]}"
        if not force and libraries.is_there(target):
            if part == "reactions" and _is_old(target, CROSS_SECTIONS[lib.key]):
                _replace_old(lib, target)
            files[part] = str(target)
            continue
        if part == "reactions":
            files[part] = str(_cross_sections(lib, target))
        elif source == "release":
            if sums is None:
                sums = _sums(DATA_RELEASE)
            print(f"{lib.title} {part}: from the NIS data release {DATA_RELEASE}", file=sys.stderr)
            files[part] = str(_from_release(target.name, target, sums, DATA_RELEASE))
        else:
            files[part] = str(_from_original(lib, part, folder))
    for empty in (folder / "raw" / lib.key, folder / "raw"):
        if empty.is_dir() and not any(empty.iterdir()):
            empty.rmdir()
    return files
