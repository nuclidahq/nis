"""
A NIS library from any ENDF-6 files: the files of a library that NIS does not know, or your own evaluations.

    process_library("jendl5", ["jendl5-n.tar.gz", "jendl5-n_upd1.tar.gz", "jendl5-dec/"], folder)

The sources are files, folders and archives (zip, tar, gz, bz2, xz). The type of each material (cross sections, decay
data, fission yields) comes from its header (NSUB). If a nuclide is in more than one source, the last source is used,
so the corrections of a library come after the library.

The library is in <folder>/<name>/:

    library.json         what is in the library (written last, so a stopped run leaves no half library)
    <name>.dec           the decay data
    <name>.nfy, .sfy     the neutron induced and the spontaneous fission yields
    <name>.reac          the neutron cross sections in 1102 groups, made with rustjoy (NJOY and PREPRO)
    process.lock         locked while a run makes the library (the file stays, but not the lock)
    nuclides/            the cross sections of each nuclide (<nuclide>.asc), and what they were made from
                         (<nuclide>.key): the next run only processes the nuclides that changed

The sources are read two times: first to find all the materials (so an error stops the run at the start, not after
an hour), then to process the neutron files. No source is unpacked to the disk, only the files that are processed at
that time are written to a staging folder.
"""

import bz2
import gzip
import hashlib
import io
import json
import lzma
import math
import numbers
import os
import re
import shutil
import sys
import tarfile
import tempfile
import threading
import time
import zipfile
import zlib
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, nullcontext
from dataclasses import dataclass, field
from pathlib import Path

from . import endf, libraries, locks
from .decks import DEFAULT_TEMPERATURE
from .pipeline import VERSION, check_rustjoy, default_work_root, process_file, recipe_threads
from .runner import RunView, write_summary

LIBRARY_FILE = "library.json"
LOCK_FILE = "process.lock"
# the format of library.json
FORMAT = 1

# the parts of a library: {part: (NSUB, suffix of the file, name)}
PARTS = {
    "decay": (libraries.DECAY_SUBLIBRARY, "dec", "decay data"),
    "nfy": (libraries.NF_YIELD_SUBLIBRARY, "nfy", "neutron fission yields"),
    "sfy": (libraries.SF_YIELD_SUBLIBRARY, "sfy", "spontaneous fission yields"),
    "reactions": (endf.NEUTRON_SUBLIBRARY, "reac", "cross sections"),
}
_PART_OF_NSUB = {nsub: part for part, (nsub, _, _) in PARTS.items()}

_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
# the end line of a material (MEND: MAT=0, MF=0, MT=0), from column 67
_MEND = b"   0 0  0"
_MAT_COLUMN = 66
# an ENDF file has its first material at the start: this is enough to see it
_HEAD_BYTES = 4096


# ---------------------------------------------------------------------------------------------------------------
# the materials in the sources

def is_endf(head: bytes) -> bool:
    """If the first bytes of a file are the start of an ENDF file: MF1/MT451 on its first or second line."""
    return any(line[70:75] == b" 1451" for line in head.splitlines()[:2])


def split_materials(data: bytes) -> list:
    """
    The materials of an ENDF tape: (endf.Material, its lines as bytes) for each. It also reads tapes with no first line
    (TPID), with no end line (TEND), and tapes that were joined with their first and end lines ("cat"). ValueError if
    a material is not complete.
    """
    materials = []
    if b"\r" in data:
        data = data.replace(b"\r\n", b"\n")
    start = 0
    while start < len(data):
        end = _end_of_material(data, start)
        # before a material, there can be a TPID line, a TEND line and empty lines
        position = _start_of_material(data, start, len(data) if end is None else end)
        if position is not None:
            body = data[position:end]
            head = [line.decode("ascii", "replace") + "\n" for line in body[:400].split(b"\n")[:3]]
            material = endf.material_from_lines(["\n", *head], "a material")
            if end is None:
                raise ValueError(f"{material.name} has no end line (MEND), so the file is not complete")
            materials.append((material, body))
        if end is None:
            break
        start = end
    return materials


def _end_of_material(data: bytes, start: int):
    """the position after the MEND line of the material, None if there is none"""
    position = data.find(_MEND, start)
    while position >= 0:
        if position - (data.rfind(b"\n", 0, position) + 1) == _MAT_COLUMN:
            newline = data.find(b"\n", position)
            return len(data) if newline < 0 else newline + 1
        position = data.find(_MEND, position + 1)
    return None


def _start_of_material(data: bytes, start: int, end: int):
    """the position of the first MF1/MT451 line, None if there is none"""
    while start < end:
        if data[start + 70:start + 75] == b" 1451" and b"\n" not in data[start:start + 75]:
            return start
        newline = data.find(b"\n", start, end)
        if newline < 0:
            return None
        start = newline + 1
    return None


# the errors of a file that is damaged, encrypted, or compressed with a method that Python cannot read
_READ_ERRORS = (tarfile.TarError, zipfile.BadZipFile, lzma.LZMAError, zlib.error, EOFError, OSError, RuntimeError,
                ValueError)
_COMPRESSED = ((b"\x1f\x8b", gzip.open), (b"BZh", bz2.open), (b"\xfd7zXZ\x00", lzma.open))


def _files_of(folder: Path) -> list:
    """The files of a folder and its subfolders, also those of linked folders (each folder only one time)."""
    files, seen = [], set()
    for root, folders, names in os.walk(folder, followlinks=True):
        real = os.path.realpath(root)
        if real in seen:            # a link to a folder that was read, or to a folder above it
            folders.clear()
            continue
        seen.add(real)
        folders.sort()              # the same order each time
        files += [Path(root) / name for name in names]
    return sorted(files)


def read_source(path: Path, ignored: list = None):
    """
    The ENDF files of a source (a file, a folder or an archive, also archives in a folder or in an archive): (its name,
    its bytes) for each. ignored: gets the name of each file that is not an ENDF file. ValueError, with the name of the
    file, if it cannot be read.
    """
    path = Path(path)
    ignored = ignored if ignored is not None else []
    for file in _files_of(path) if path.is_dir() else [path]:
        if not file.is_file():      # e.g. a link to a file that does not exist
            ignored.append(str(file.relative_to(path)))
            continue
        try:
            with open(file, "rb") as f:
                yield from _read_stream(str(file.relative_to(path)) if path.is_dir() else path.name, f, ignored)
        except _READ_ERRORS as e:
            raise ValueError(f"cannot read {file}: {str(e) or type(e).__name__}") from e


def _read_stream(name: str, stream, ignored: list):
    """the ENDF files of a stream that can seek: an ENDF file, an archive or a compressed file"""
    head = stream.read(_HEAD_BYTES)
    stream.seek(0)
    if is_endf(head):
        yield name, stream.read()
    elif head.startswith(b"PK\x03\x04"):
        with zipfile.ZipFile(stream) as z:
            for member in z.infolist():
                if not member.is_dir():
                    with z.open(member) as f:
                        yield from _read_member(f"{name}:{member.filename}", f, ignored)
    elif _is_tar(stream):
        # "r|" reads the archive one time from start to end (fast, also for a large tar.gz)
        opener = next((opener for magic, opener in _COMPRESSED if head.startswith(magic)), None)
        with opener(stream) if opener else nullcontext(stream) as f:
            with tarfile.open(fileobj=f, mode="r|" if opener else "r|*") as tar:
                for member in tar:
                    if member.isfile():
                        yield from _read_member(f"{name}:{member.name}", tar.extractfile(member), ignored)
            # the checksum of a compressed file is after its data, and tarfile does not read it
            while f.read(1 << 20):
                pass
    else:
        for magic, opener in _COMPRESSED:
            if head.startswith(magic):
                with opener(stream) as f:
                    yield from _read_member(name, f, ignored)
                return
        ignored.append(name)


def _read_member(name: str, stream, ignored: list):
    """a file in an archive, or the content of a compressed file: only read whole if it can have ENDF data"""
    head = stream.read(_HEAD_BYTES)
    if is_endf(head):
        yield name, head + stream.read()
    elif head.startswith((b"PK\x03\x04", *(magic for magic, _ in _COMPRESSED))) or head[257:262] == b"ustar":
        yield from _read_stream(name, io.BytesIO(head + stream.read()), ignored)
    else:
        ignored.append(name)


def _is_tar(stream) -> bool:
    try:
        with tarfile.open(fileobj=stream, mode="r:*"):
            return True
    except (tarfile.TarError, EOFError, OSError, lzma.LZMAError, zlib.error):
        return False
    finally:
        stream.seek(0)


# ---------------------------------------------------------------------------------------------------------------
# the index of the sources

@dataclass
class Found:
    """A material in a source. text: only for the decay data and the yields (the neutron files are large)."""
    material: endf.Material
    source: int
    file: str
    digest: str
    size: int
    text: str = None


@dataclass
class Index:
    """What is in the sources: parts[part][zai] is the Found that is used."""
    parts: dict = field(default_factory=lambda: {part: {} for part in PARTS})
    ignored: list = field(default_factory=list)     # not ENDF files
    broken: dict = field(default_factory=dict)      # {file: error} for the ENDF files that cannot be read
    other: int = 0                                  # materials that NIS does not use, e.g. thermal scattering


def _full_name(source: Path, file: str) -> str:
    """a file of a source, for a message (the name of a file in an archive has the name of the archive)"""
    return str(source / file) if source.is_dir() else file


def index_sources(sources: list, log=None) -> Index:
    """
    Find all the materials of the sources. A later source replaces the nuclides of the sources before it. The same
    nuclide two times in one source, with different data, is an error: there is no way to know which one is correct.
    """
    index = Index()
    clashes = []
    for number, source in enumerate(sources):
        if log:
            log(f"reading {source}")
        here = {part: {} for part in PARTS}
        ignored, empty = [], True
        for file, data in read_source(source, ignored):
            empty = False
            try:
                materials = split_materials(data)
            except ValueError as e:
                index.broken[_full_name(source, file)] = str(e)
                continue
            for material, body in materials:
                part = _PART_OF_NSUB.get(material.nsub)
                if part is None:
                    index.other += 1
                    continue
                try:
                    name = material.name
                except ValueError as e:
                    index.broken[f"{_full_name(source, file)}, MAT={material.mat}"] = str(e)
                    continue
                found = Found(material, number, file, hashlib.sha256(body).hexdigest(), len(body),
                              None if part == "reactions" else body.decode("ascii", "replace"))
                first = here[part].setdefault(material.zai, found)
                if first.digest != found.digest:
                    clashes.append(f"{name} ({PARTS[part][2]}): {first.file}, {file}")
        if empty:
            # e.g. a web page that was saved as an archive: the library would be made without this source
            raise ValueError(f"{source} has no ENDF-6 files"
                             + (f", only: {_first(ignored, 5)}" if ignored else ": it is empty"))
        index.ignored += [_full_name(source, name) for name in ignored]
        for part, found in here.items():
            index.parts[part].update(found)
    if clashes:
        more = f"\n    ... and {len(clashes) - 10} more" if len(clashes) > 10 else ""
        raise ValueError("the same nuclide is more than one time in one source, with different data. If one is a "
                         "correction of the other, give them as two sources, the correction last:\n    "
                         + "\n    ".join(clashes[:10]) + more)
    return index


# ---------------------------------------------------------------------------------------------------------------
# the cross sections

def _key(found: Found, temperature: float) -> str:
    """what the cross sections of a nuclide are made from: if it did not change, they are not made again"""
    return f"{found.digest} {temperature:g} K, nisdata {VERSION}\n"


def _process_neutrons(wanted: dict, sources: list, folder: Path, title: str, temperature: float, jobs: int,
                      progress: str) -> dict:
    """
    Make folder/<nuclide>.asc for the materials {zai: Found} that have none, or that changed. Returns {nuclide: error}
    for the nuclides that failed.
    """
    folder.mkdir(parents=True, exist_ok=True)

    def paths(found: Found) -> tuple:
        return folder / f"{found.material.name}.asc", folder / f"{found.material.name}.key"

    def is_done(found: Found) -> bool:
        output, key = paths(found)
        return output.is_file() and key.is_file() and key.read_text() == _key(found, temperature)

    to_do = {(found.source, zai): found for zai, found in wanted.items() if not is_done(found)}
    if not to_do:
        return {}
    check_rustjoy()
    recipe_threads()  # a bad NISDATA_THREADS stops here, not in each nuclide
    # the largest files that can be there at the same time
    needed = sum(sorted((found.size for found in to_do.values()), reverse=True)[:2 * jobs])
    staging = Path(tempfile.mkdtemp(prefix="nisdata_library_", dir=default_work_root(needed)))
    slots = threading.BoundedSemaphore(2 * jobs)
    results = []
    view = RunView(title, len(to_do), jobs, progress)

    def work(staged: Path, found: Found) -> None:
        try:
            output, key = paths(found)
            key.unlink(missing_ok=True)
            output.unlink(missing_ok=True)
            result = process_file(staged, folder, temperature, force=True, progress=view.step)
            result.source = Path(_full_name(sources[found.source], found.file))
            if result.ok:
                key.write_text(_key(found, temperature))
            results.append(result)
            view.finished(result)
        finally:
            staged.unlink(missing_ok=True)
            slots.release()

    start = time.perf_counter()
    try:
        with view, ThreadPoolExecutor(max_workers=jobs) as pool:
            futures, left = [], dict(to_do)
            files = {(number, found.file) for (number, _), found in to_do.items()}
            try:
                for number in sorted({source for source, _ in to_do}):
                    for file, data in read_source(sources[number]):
                        if (number, file) not in files:
                            continue
                        for material, body in split_materials(data):
                            found = left.get((number, material.zai))
                            if found is None or found.file != file or material.nsub != endf.NEUTRON_SUBLIBRARY:
                                continue
                            del left[(number, material.zai)]
                            slots.acquire()
                            staged = staging / f"{material.name}.endf"
                            _write_tape(staged, title, [body])
                            futures.append(pool.submit(work, staged, found))
                        if not any(source == number for source, _ in left):
                            break
                for future in futures:
                    future.result()
            except BaseException:
                # an error or Ctrl-C: only wait for the nuclides that run now, not for those that wait
                for future in futures:
                    future.cancel()
                raise
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    elapsed = time.perf_counter() - start
    write_summary(folder / "summary.json", results, elapsed, jobs)
    view.summary(results, elapsed)
    errors = {r.name: r.error for r in results if not r.ok}
    errors.update({found.material.name: "the source changed during the run" for found in left.values()})
    return errors


# ---------------------------------------------------------------------------------------------------------------
# the files of the library

def _ascii(title: str) -> str:
    """the first line of a tape: ASCII, because the columns of ENDF are bytes"""
    return " ".join(title.encode("ascii", "replace").decode().split())


def _write_tape(path: Path, title: str, bodies) -> None:
    """Write one tape of materials (bytes, each with its MEND line), with \\n line ends on all systems."""
    partial = path.with_name(path.name + ".part")
    with open(partial, "wb") as out:
        out.write(endf.tpid_line(_ascii(title)).encode())
        for body in bodies:
            out.write(body)
            if not body.endswith(b"\n"):
                out.write(b"\n")
        out.write(endf.tend_line().encode())
    partial.replace(path)


def _write_part(path: Path, title: str, materials: dict, part: str, count) -> dict:
    """
    Write one part of the library from {zai: (nuclide, function that gives its bytes)}, in the order of the ZAI.
    count(part, path): reads the file with NIS, and gives the number of nuclides that NIS found (None: not known). If
    NIS cannot read all the nuclides, they are tried one by one, and those with an error are left out of the file.
    Returns {nuclide: error}.
    """
    def write(target: Path, zais) -> None:
        _write_tape(target, title, (materials[zai][1]() for zai in zais))

    def error(target: Path, expected: int) -> str:
        try:
            read = count(part, target)
        except Exception as e:      # noqa: BLE001 - each error of the reader is for the user
            return f"NIS cannot read it: {str(e) or type(e).__name__}"
        return "" if read is None or read == expected else f"NIS finds no {PARTS[part][2]} in it"

    order = sorted(materials)
    write(path, order)
    if count is None or not error(path, len(order)):
        return {}
    errors, single = {}, path.with_name(path.name + ".one")
    try:
        for zai in order:
            write(single, [zai])
            message = error(single, 1)
            if message:
                errors[materials[zai][0]] = message
    finally:
        single.unlink(missing_ok=True)
    good = [zai for zai in order if materials[zai][0] not in errors]
    write(path, good)
    if good and error(path, len(good)):
        # each nuclide is correct, but not all of them together
        raise ValueError(f"NIS cannot read the {PARTS[part][2]} of all the nuclides together: "
                         f"{error(path, len(good))}")
    return errors


@dataclass
class Processed:
    """
    The result of process_library.

    nuclides:  {part: the number of nuclides}, files: {part: path}
    failed:    {part: {nuclide: error}}, not in the library. The part "files" has the ENDF files that cannot be read
    ignored:   the files of the sources that are not ENDF files
    other:     the number of materials that NIS does not use (e.g. thermal scattering)
    available: the number of nuclides with cross sections in the sources
    """
    name: str
    title: str
    folder: Path
    temperature: float
    nuclides: dict
    files: dict
    failed: dict
    ignored: list
    other: int = 0
    available: int = 0

    @property
    def ok(self) -> bool:
        """True if no nuclide failed"""
        return not any(self.failed.values())

    def __str__(self) -> str:
        lines = [f"{self.title}: the library {self.name!r} in {self.folder}"]
        for part, (_, _, what) in PARTS.items():
            if part in self.nuclides:
                text = f"{self.nuclides[part]} nuclides"
                if part == "reactions":
                    text += f", 1102 groups at {self.temperature:g} K"
                    chosen = self.nuclides[part] + len(self.failed.get(part, {}))
                    if chosen < self.available:
                        text += f" (only some of the {self.available} nuclides of the sources)"
            else:
                text = "none"
            lines.append(f"  {what:27s} {text}")
        if self.other:
            lines.append(f"  not used by NIS             {self.other} materials (other types of data)")
        if self.ignored:
            lines.append(f"  ignored                     {len(self.ignored)} files that are not ENDF files: "
                         + _first(self.ignored, 3))
        for part, errors in self.failed.items():
            what = PARTS[part][2] if part in PARTS else "ENDF file"
            for nuclide, error in list(errors.items())[:10]:
                lines.append(f"  FAILED, not in the library  {nuclide} ({what}): {error}")
            if len(errors) > 10:
                lines.append(f"  FAILED, not in the library  ... and {len(errors) - 10} more ({what}), "
                             f"see .failed")
        return "\n".join(lines)

    def __repr__(self) -> str:
        parts = ", ".join(f"{part}: {n}" for part, n in self.nuclides.items())
        failed = sum(len(errors) for errors in self.failed.values())
        return f"Processed({self.name!r}: {parts}{f', {failed} failed' if failed else ''})"


def _first(items: list, n: int) -> str:
    return ", ".join(items[:n]) + (", ..." if len(items) > n else "")


def check_name(name: str) -> str:
    """A name for a library: it is the name of a folder, and not the name of a library that NIS can download."""
    if not isinstance(name, str) or not _NAME.fullmatch(name) or name.endswith("."):
        raise ValueError(f"{name!r} cannot be the name of a library: use letters, digits, '-', '_' and '.', "
                         f"for example 'jendl5'")
    if name.lower() in libraries.LIBRARIES:
        raise ValueError(f"{name!r} is a library that NIS can download: give your library another name")
    return name


class LibraryInUse(RuntimeError):
    """Another run makes the same library at this time."""


@contextmanager
def _only_one_run(folder: Path):
    """Two runs that make the same library at the same time would write the same files: the second one is an error."""
    with open(folder / LOCK_FILE, "ab") as file:
        if not locks.try_lock(file):
            raise LibraryInUse(f"another run makes the library {folder.name!r} now ({folder}): wait until it ends, or "
                               f"use another name")
        yield


def process_library(name: str, sources, folder: Path, title: str = None, only=None,
                    temperature: float = DEFAULT_TEMPERATURE, jobs: int = None, progress: str = "auto",
                    count=None) -> Processed:
    """
    Make the library folder/<name>/ from the sources (see the top of this file).

    title:       the name in the results, e.g. "JENDL-5". None: the name.
    only:        the nuclides to make cross sections for, e.g. ["Fe56"] (names or ZAI). None: all. The library then has
                 the cross sections of these nuclides only, with all the decay data and the yields.
    temperature: of the cross sections (K).
    jobs:        the number of nuclides to process at the same time. None: the number of cores.
    count:       count(part, path) reads a file with NIS, and gives its number of nuclides (see _write_part).
    """
    check_name(name)
    title = title or name
    sources = [sources] if isinstance(sources, (str, os.PathLike)) else list(sources)
    sources = [Path(source).expanduser() for source in sources]
    if not sources:
        raise ValueError("give the ENDF files: a file, a folder, an archive, or a list of them")
    for source in sources:
        if not source.exists():
            raise FileNotFoundError(f"no file or folder {source}")
    if isinstance(temperature, bool) or not math.isfinite(temperature) or temperature <= 0:
        raise ValueError(f"the temperature must be more than 0 K, not {temperature!r}")
    if jobs is not None and (isinstance(jobs, bool) or int(jobs) != jobs or jobs < 1):
        raise ValueError(f"jobs must be a whole number, 1 or more, not {jobs!r}")
    jobs = int(jobs) if jobs is not None else os.cpu_count() or 1
    if only is not None:
        only = [only] if isinstance(only, (str, numbers.Integral)) else only
        only = {endf.nuclide_name(nuclide) for nuclide in only}
        if not only:
            raise ValueError("only is empty: give the nuclides, or None for all")

    index = index_sources(sources, log=lambda text: print(text, file=sys.stderr, flush=True))
    neutrons = index.parts["reactions"]
    available = len(neutrons)
    if only is not None:
        missing = only - {found.material.name for found in neutrons.values()}
        if missing:
            raise ValueError(f"the sources have no cross sections of {', '.join(sorted(missing))}")
        neutrons = {zai: found for zai, found in neutrons.items() if found.material.name in only}
    if not any(index.parts.values()):
        raise ValueError("the sources have no ENDF-6 decay data, fission yields or neutron data")

    folder = Path(folder) / name
    folder.mkdir(parents=True, exist_ok=True)
    with _only_one_run(folder):
        return _make_library(name, title, sources, index, neutrons, available, folder, float(temperature), jobs,
                             progress, count)


def _make_library(name: str, title: str, sources: list, index: Index, neutrons: dict, available: int, folder: Path,
                  temperature: float, jobs: int, progress: str, count) -> Processed:
    """Make the files of the library in folder (see process_library). neutrons: the cross sections to make."""
    nuclide_folder = folder / "nuclides"
    failed = {"files": index.broken}
    if neutrons:
        failed["reactions"] = _process_neutrons(neutrons, sources, nuclide_folder, f"{title} cross sections",
                                                temperature, jobs, progress)

    # {part: {zai: (nuclide, function that gives its bytes)}}
    materials = {}
    for part in ("decay", "nfy", "sfy"):
        materials[part], errors = {}, {}
        for zai, found in index.parts[part].items():
            try:
                body = libraries.fix_tape(found.text, title)
            except ValueError as e:
                errors[found.material.name] = str(e)
                continue
            # fix_tape adds a first line, _write_tape writes its own
            materials[part][zai] = (found.material.name,
                                    lambda body=body: endf.tape_body(body).encode("ascii", "replace"))
        failed[part] = errors
    materials["reactions"] = {
        zai: (found.material.name,
              lambda path=nuclide_folder / f"{found.material.name}.asc": endf.materials_text(path).encode())
        for zai, found in neutrons.items() if found.material.name not in failed["reactions"]}

    # the old library is not complete from here until the new library.json
    (folder / LIBRARY_FILE).unlink(missing_ok=True)
    nuclides, files = {}, {}
    for part, (_, suffix, what) in PARTS.items():
        path = folder / f"{name}.{suffix}"
        if not materials[part]:
            path.unlink(missing_ok=True)        # from a run with other sources
            continue
        errors = _write_part(path, f"{title} {what}", materials[part], part, count)
        failed.setdefault(part, {}).update(errors)
        if len(errors) < len(materials[part]):
            nuclides[part] = len(materials[part]) - len(errors)
            files[part] = str(path)
        else:
            path.unlink()
    failed = {part: errors for part, errors in failed.items() if errors}
    result = Processed(name, title, folder, temperature, nuclides, files, failed, index.ignored, index.other,
                       available)
    if not files:
        raise ValueError(f"no nuclide could be processed:\n{result}")
    description = {"format": FORMAT, "name": name, "title": title, "temperature": temperature,
                   "processing": VERSION, "sources": [str(source) for source in sources],
                   "files": {part: Path(path).name for part, path in files.items()}, "nuclides": nuclides,
                   "failed": failed}
    partial = folder / (LIBRARY_FILE + ".part")
    partial.write_text(json.dumps(description, indent=1) + "\n")
    partial.replace(folder / LIBRARY_FILE)
    return result


def find_libraries(folder: Path) -> dict:
    """The processed libraries in a folder: {name: library.json as a dictionary, with the full paths in "files"}."""
    found = {}
    for path in sorted(Path(folder).glob(f"*/{LIBRARY_FILE}")):
        try:
            description = json.loads(path.read_text())
            if description["format"] != FORMAT:
                continue
            description["files"] = {part: str(path.parent / file) for part, file in description["files"].items()}
            found[path.parent.name] = description
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            continue
    return found
