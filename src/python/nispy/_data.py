"""Download the nuclear data that NIS needs: the decay data and the fission yields."""

import os
from pathlib import Path

from ._nisdata import libraries

_SUFFIX = {"decay": "dec", "nfy": "nfy", "sfy": "sfy"}


def _parts(lib) -> list:
    return [part for part in _SUFFIX if getattr(lib, part)]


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


def download(library: str = "jeff4", parts=None, folder=None, force: bool = False) -> dict:
    """
    Download the decay data and the fission yields of a library, and make the NIS data files from them.

    library: "jeff4" (JEFF-4.0), "jeff311" (JEFF-3.1.1), "endfbvii1" (ENDF/B-VII.1) or "endfbviii0"
             (ENDF/B-VIII.0). The ENDF/B libraries have only the decay data.
    parts:   a list of "decay" (the decay data), "nfy" (the neutron induced fission yields) and "sfy"
             (the spontaneous fission yields). None: all the parts of the library.
    folder:  where the files go. None: data_folder().
    force:   download and make the files again, also if they are there.

    Returns {part: path of the file}, for example {"decay": ".../jeff4.dec", "nfy": ".../jeff4.nfy", ...}.
    A file that is there is not downloaded again. The MD5 of each download is checked.
    """
    lib = libraries.get(library)
    parts = list(parts) if parts is not None else _parts(lib)
    for part in parts:
        if part not in _SUFFIX:
            raise ValueError(f"no part '{part}', the parts are: {', '.join(_SUFFIX)}")
        if getattr(lib, part) is None:
            raise ValueError(f"{lib.title} has no '{part}' file, it has: {', '.join(_parts(lib))}")
    folder = Path(folder).expanduser() if folder is not None else data_folder()
    raw = folder / "raw" / lib.key
    files = {}
    for part in parts:
        target = folder / f"{lib.key}.{_SUFFIX[part]}"
        if not force and libraries.is_there(target):
            files[part] = str(target)
            continue
        files[part] = str(libraries.make(lib, part, raw.parent, folder, force=True))
        # the raw download is not needed after the file is made: remove it to save space
        (raw / getattr(lib, part).name).unlink(missing_ok=True)
    for empty in (raw, raw.parent):
        if empty.is_dir() and not any(empty.iterdir()):
            empty.rmdir()
    return files
