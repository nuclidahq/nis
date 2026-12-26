"""Download the nuclear data that NIS needs: the decay data, the fission yields and the neutron cross sections."""

import hashlib
import lzma
import os
import shutil
import sys
import urllib.request
from pathlib import Path

from ._nisdata import custom, fetch, libraries

# The NIS data files, ready to use, are on a GitHub release of NIS (made by .github/workflows/data.yml).
# A new data release (data-v2, ...) is made when the processing changes or a library is added.
DATA_RELEASE = "data-v1"
RELEASE_URL = "https://github.com/nuclidahq/nis/releases/download/{tag}/{name}"
SUMS = "SHA256SUMS"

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
    raw = target.parent / "raw"
    path = fetch.download(RELEASE_URL.format(tag=tag, name=packed), raw / packed)
    found = _sha256(path)
    if found != sums[packed]:
        path.unlink()
        raise ValueError(f"{packed}: the SHA-256 is {found}, not {sums[packed]}. The download is removed, "
                         f"try again")
    partial = target.with_suffix(target.suffix + ".part")
    with lzma.open(path) as src, open(partial, "wb") as out:
        shutil.copyfileobj(src, out, 1 << 20)
    partial.replace(target)
    path.unlink()
    return target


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

    library: "jeff4" (JEFF-4.0), "jeff311" (JEFF-3.1.1), "endfbvii1" (ENDF/B-VII.1) or "endfbviii0"
             (ENDF/B-VIII.0). The ENDF/B libraries have only the decay data.
    parts:   a list of "decay" (the decay data), "nfy" (the neutron induced fission yields), "sfy" (the
             spontaneous fission yields) and "reactions" (the neutron cross sections in 1102 groups, JEFF-4.0
             only, 106 MB to download and 900 MB on disk). None: all the files of the library (with
             source="original": all but the reactions).
    folder:  where the files go. None: data_folder().
    force:   download the files again, also if they are there.
    source:  "release": the NIS data files of the NIS data release on GitHub, made from the files of the
             publisher with processing/process.py (fast). "original": the raw files of the publisher (the NEA or
             the NNDC), made into NIS data files here. Not for "reactions": they need NJOY and PREPRO, see
             processing/README.md.

    Returns {part: path of the file}, for example {"decay": ".../jeff4.dec", "nfy": ".../jeff4.nfy", ...}.
    A file that is there is not downloaded again. Each download is checked (SHA-256 or MD5).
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
    if source == "original" and "reactions" in parts:
        raise ValueError("the reactions are made with NJOY and PREPRO, so they come only from the "
                         "release (source='release'), or see processing/README.md")
    folder = Path(folder).expanduser() if folder is not None else data_folder()
    folder.mkdir(parents=True, exist_ok=True)
    files, sums = {}, None
    for part in parts:
        target = folder / f"{lib.key}.{_SUFFIX[part]}"
        if not force and libraries.is_there(target):
            files[part] = str(target)
            continue
        if source == "release":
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
