"""Download the nuclear data that NIS needs: the decay data, the fission yields and the neutron cross sections."""

import gzip
import hashlib
import http.client
import lzma
import os
import re
import shutil
import sys
import urllib.request
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import NamedTuple

from ._nisdata import custom, fetch, libraries, locks, pipeline


class Dataset(NamedTuple):
    """A release of github.com/nuclidahq/datasets, which never changes: its tag, the file for NIS and its SHA-256."""
    tag: str
    name: str
    sha256: str


# The files, ready to use, on the releases of nuclidahq/datasets: {library: {part: Dataset}}. For a new version of the
# data, change the tag, the name and the SHA-256 (from SHA256SUMS of the release): the old files are then replaced.
DATASETS_URL = "https://github.com/nuclidahq/datasets/releases/download/{tag}/{name}"
DATASETS = {
    "jeff4": {
        "decay": Dataset("jeff40-decay-v1", "jeff40-decay-v1.dec.gz",
                         "cd69498cf72013aeeced84cc8142c6e9c3ac3c94a14197c5b8a143d2b8ff3a01"),
        "nfy": Dataset("jeff40-nfy-v1", "jeff40-nfy-v1.nfy.gz",
                       "9063c1b7e8883f2e66aa934c890568aaa935902c826b766e2283389a68a8487f"),
        "sfy": Dataset("jeff40-sfy-v1", "jeff40-sfy-v1.sfy.gz",
                       "dda6b7bd353af2c14cc28020f648dfd3a51636bd15d93b8e6448fe7a984720ef"),
        "reactions": Dataset("jeff40-groupwise-v3", "jeff40-groupwise-293K-v3.reac.gz",
                             "46abb28be3a00ae6e002ffc8f42db397526a649df7a13bb09b9686d52f4542b0"),
    },
    "endfbviii1": {
        "reactions": Dataset("endfbviii1-groupwise-v3", "endfbviii1-groupwise-293K-v3.reac.gz",
                             "32852197392f09c602f84673870ffd010274dc27a3bfc455a5654b7940ee8b44"),
    },
}

# The files of the libraries that nuclidahq/datasets does not have (JEFF-3.1.1, ENDF/B-VII.1 and ENDF/B-VIII.0) are on a
# GitHub release of NIS, made by .github/workflows/data.yml. A new one (data-v2, ...) is made when a library changes.
DATA_RELEASE = "data-v1"
RELEASE_URL = "https://github.com/nuclidahq/nis/releases/download/{tag}/{name}"
SUMS = "SHA256SUMS"
LOCK_FILE = "download.lock"     # in the data folder: only one process at a time downloads to it

# Files of the NIS data release with errors, which are replaced: {name: (size, SHA-256)}. In jeff4.reac of data-v1,
# (n,p) of Cl35 and (n,alpha) of O16 are wrong.
WRONG_FILES = {
    "jeff4.reac": (896498062, "ee7587c22989d2857b119eff1ffb3b46580e77a537acca2b73af60cb10e3e912"),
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


def _download_packed(url: str, packed: str, sha256: str, target: Path, **options) -> Path:
    """Download a .xz or .gz file, check its SHA-256, and unpack it to target. options: of fetch.download."""
    path = fetch.download(url, target.parent / "raw" / packed, **options)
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


def _is_old(path: Path, dataset: Dataset) -> bool:
    """
    If a file must be replaced: it is from an older version of the dataset (its first line gives it), or it is one of
    WRONG_FILES. A file that the user made with an older version of the NIS processing stays, with a warning. The decay
    data and the yields of data-v1 are correct, and they stay.
    """
    with open(path, errors="replace") as f:
        first = f.readline()
    processing = re.search(r"nisdata (\d+)\)", first)
    if processing:
        if int(processing[1]) >= pipeline.VERSION:
            return False
        size, sha256 = WRONG_FILES.get(path.name, (None, None))
        if path.stat().st_size == size and _sha256(path) == sha256:
            return True
        warnings.warn(f"{path} was made with an older version of the NIS processing, which can have errors. It is not "
                      f"a file that NIS downloaded, so it is not replaced: make it again, or use "
                      f"nis.data.download(..., force=True) to replace it", stacklevel=3)
        return False
    name = dataset.tag.rpartition("-v")[0]
    found = re.search(rf"\b{re.escape(name)}-v\d+", first)
    return found is not None and found[0] != dataset.tag


def _from_datasets(dataset: Dataset, target: Path, **options) -> Path:
    """Download a file of nuclidahq/datasets. options: of fetch.download."""
    return _download_packed(DATASETS_URL.format(tag=dataset.tag, name=dataset.name), dataset.name, dataset.sha256,
                            target, **options)


@contextmanager
def _downloading(folder: Path, lib):
    """Only one process at a time downloads to a folder, the others wait. Gives True if this one waited."""
    with locks.wait_for(folder / LOCK_FILE, f"another process downloads to {folder}: wait until it ends") as waited:
        try:
            yield waited
        finally:
            for empty in (folder / "raw" / lib.key, folder / "raw"):
                if empty.is_dir() and not any(empty.iterdir()):
                    empty.rmdir()


def _replace_old(lib, dataset: Dataset, target: Path) -> None:
    """
    Replace a file of an older version. If the download fails, the old file stays, with a warning. There is a file to
    use, so this does not wait for the connection: a download that stopped continues the next time.
    """
    print(f"{target} is from an older release, so it is replaced with {dataset.tag}", file=sys.stderr)
    try:
        with _downloading(target.parent, lib) as waited:
            if not waited:
                _from_datasets(dataset, target, tries=1, timeout=15)
            elif _is_old(target, dataset):
                # many processes do not try one after the other
                raise OSError("another process tried it")
    except (OSError, ValueError, http.client.HTTPException) as e:       # ValueError: not the correct SHA-256
        warnings.warn(f"{target} is from an older release, which can have errors, and the download of the new file "
                      f"failed ({e}). The old file is used", stacklevel=3)
        return
    cache = target.with_suffix(".nisreac")
    if target.suffix == ".reac" and cache.is_file():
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
    source:  "release": the NIS data files on GitHub, made from the files of the publisher (fast): JEFF-4.0
             and ENDF/B-VIII.1 from the releases of nuclidahq/datasets, the others from the NIS data release.
             "original": the raw files of the publisher (the NEA or the NNDC), made into NIS data files here. Not
             for "reactions": they need NJOY and PREPRO, see processing/README.md.

    Returns {part: path of the file}, for example {"decay": ".../jeff4.dec", "nfy": ".../jeff4.nfy", ...}.
    A file that is there is not downloaded again, but these are replaced: a file of an older version of
    nuclidahq/datasets, and the cross sections of the first NIS data release. Each download is checked (SHA-256 or MD5).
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
        dataset = DATASETS.get(lib.key, {}).get(part) if source == "release" else None
        if not force and libraries.is_there(target):
            if dataset is not None and _is_old(target, dataset):
                _replace_old(lib, dataset, target)
            files[part] = str(target)
            continue
        with _downloading(folder, lib) as waited:
            if waited and not force and libraries.is_there(target):
                pass        # the other process downloaded it
            elif dataset is not None:
                print(f"{lib.title} {part}: {dataset.tag} of github.com/nuclidahq/datasets", file=sys.stderr)
                _from_datasets(dataset, target)
            elif source == "release":
                if sums is None:
                    sums = _sums(DATA_RELEASE)
                print(f"{lib.title} {part}: from the NIS data release {DATA_RELEASE}", file=sys.stderr)
                _from_release(target.name, target, sums, DATA_RELEASE)
            else:
                _from_original(lib, part, folder)
        files[part] = str(target)
    return files
