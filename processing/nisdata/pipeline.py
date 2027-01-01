"""
Process one ENDF neutron file to 1102 group cross sections (INT=1), the form that NIS reads.

All the processing is one rustjoy recipe (decks.recipe): a PREPRO branch (LINEAR, RECENT, SIGMA1, SIXPAK, MERGER,
ACTIVATE, MT5) and an NJOY branch (RECONR, BROADR, UNRESR, HEATR, GASPR) that run at the same time, then MERGER,
FIXUP, DICTIN and GROUPIE. After the recipe, levels.py corrects the reactions that are less than their levels.
rustjoy is the Rust port of NJOY2016 and of PREPRO (the same tapes, faster): the recipe runs in this process without
the GIL, the tapes stay in memory, each tape is freed when no operation needs it, and only the output is written. A
nuclide uses up to 2 cores for part of its time.
"""

import os
import shutil
import tempfile
import threading
import time
import traceback
from dataclasses import dataclass, field
from pathlib import Path

from . import decks, levels
from .endf import Material, mat_mf_mt, read_material

# The version of the processing. Change it when a change to the steps changes the output, so that the files of
# an older version are made again (process.py checks it). 1: the first version. 2: the products of MT=5 in MF10
# (wrong: a step in the MT=5 cross section was made a slope, so the products were not 0 below the threshold).
# 3: the products of MT=5, with the steps kept. 4: the SIXPAK range line with its leading spaces (before, SIXPAK
# read MAT 11-9999 and MT 999-999, so there was no isomer production (MF9) from the MF6 data). 5: (n,p) to (n,alpha)
# are not less than the sum of their levels (levels.py).
VERSION = 5
# the versions that must not be used, also with --allow-old (3: no MF9 from MF6, 2: also the MT=5 error). The
# files of version 1 have no version in their first line, and --allow-old can use them.
BAD_VERSIONS = (2, 3)

# the steps of a nuclide, in order (for the progress of a nuclide). NJOY runs at the same time as the PREPRO
# steps before "njoy", which is the wait for NJOY to end.
STEPS = ("linear", "recent", "sigma1", "sixpak", "merger 0", "activate", "mt5", "njoy", "merger 2",
         "merger 3", "merger 4", "fixup", "dictin", "groupie")


class StepError(RuntimeError):
    pass


# the rustjoy versions that give the same output (the recipe uses rustjoy.operations of 0.7)
RUSTJOY = "rustjoy>=0.7,<0.8"


def check_rustjoy() -> None:
    """rustjoy (NJOY and PREPRO) is installed, at a version that the processing knows."""
    try:
        import rustjoy
    except ImportError:
        raise FileNotFoundError(f"the Python package rustjoy is missing (Python 3.10 or newer): "
                                f"pip install '{RUSTJOY}'") from None
    major, minor = (int(v) for v in rustjoy.__version__.split(".")[:2])
    if (major, minor) != (0, 7):
        raise FileNotFoundError(f"rustjoy {rustjoy.__version__} is not a version that the processing knows: "
                                f"pip install '{RUSTJOY}'")


def recipe_threads() -> int:
    """
    The threads of a nuclide, from the environment variable NISDATA_THREADS. Default 2: the two branches of the
    recipe at the same time. 1: one branch after the other (slower, with a lower peak memory). It does not change
    the output.
    """
    value = os.environ.get("NISDATA_THREADS", "").strip() or "2"
    if not value.isdecimal() or int(value) < 1:
        raise ValueError(f"NISDATA_THREADS must be a whole number, 1 or more, not '{value}'")
    return int(value)


@dataclass
class Result:
    source: Path
    name: str = ""
    output: Path = None
    ok: bool = False
    skipped: bool = False
    seconds: float = 0.0
    error: str = ""
    # time of each step (s)
    steps: dict = field(default_factory=dict)


def default_work_root(needed: int = 1 << 30) -> Path:
    """
    A folder for the files of an archive, and for the tapes of --keep: a memory file system if there is one with more
    than two times the needed space (bytes), else the temporary folder. In Docker, /dev/shm has only 64 MB.
    """
    shm = Path("/dev/shm")
    if shm.is_dir() and os.access(shm, os.W_OK) and shutil.disk_usage(shm).free > 2 * needed:
        return shm
    return Path(tempfile.gettempdir())


def error_text(log: str) -> str:
    """The first error message in the output of a program, else its last line."""
    lines = [line.strip() for line in log.splitlines() if line.strip()]
    for i, line in enumerate(lines):
        if line.startswith(("ERROR", "Fortran runtime error", "***error", "*** error")) or "error in" in line:
            return " ".join(lines[i:i + 2])
    return lines[-1] if lines else "no output"


class _Hook:
    """
    The hook of the recipe of a nuclide: the time and the listing of each step, the progress (with NJOY at the same
    time), and with keep, the tape of each step in a folder. The two branches call it from their own threads.
    """

    def __init__(self, timings: dict, progress, keep: Path = None):
        self.timings, self.progress, self.keep = timings, progress, keep
        self.log = []
        self.running = {}
        self._lock = threading.Lock()

    @staticmethod
    def label(position) -> str:
        return decks.LABELS[position - 1] if position and 0 < position <= len(decks.LABELS) else "rustjoy"

    def __call__(self, event) -> None:
        label = self.label(event.position)
        if label == "keep" or event.phase == "warning":
            return
        with self._lock:
            if event.phase == "start":
                self.running[label] = event.path.startswith(decks.NJOY_BRANCH)
            else:
                self.running.pop(label, None)
                self.timings[label] = self.timings.get(label, 0.0) + (event.seconds or 0.0)
                self.log.append(f"==== {label}\n{event.log or ''}\n")
            prepro = [name for name, njoy in self.running.items() if not njoy]
            njoy = any(self.running.values())
        if self.progress is not None and (prepro or njoy):
            self.progress(prepro[-1] if prepro else "njoy", bool(prepro) and njoy)
        if event.phase == "end" and self.keep is not None and event.output is not None \
                and not isinstance(event.output, tuple):
            # written at once, and no reference kept: the tape is freed as in a run without keep
            event.output.tape.to_file(str(self.keep / f"{label.replace(' ', '_').upper()}.OUT"))

    def failed(self, e: Exception) -> StepError:
        """The StepError of an error of the recipe, with its listing in the log."""
        label = self.label(getattr(e, "position", None))
        listing = "\n".join(text for text in (getattr(e, "listing", ""), getattr(e, "terminal", "")) if text)
        self.log.append(f"==== {label} failed\n{listing or e}\n")
        detail = getattr(e, "message", "") or getattr(e, "detail", "") or (error_text(listing) if listing else str(e))
        return StepError(f"{label} failed: {' '.join(str(detail).split())}")


def check_output(path: Path, material: Material) -> None:
    """The output file has the material and the 1102 group total cross section (MF3/MT1)."""
    check_text(Path(path).read_text(), material)


def check_text(text: str, material: Material) -> None:
    """The output has the material and the 1102 group total cross section (MF3/MT1)."""
    lines = iter(text.splitlines())
    next(lines, "")
    first = next(lines, "")
    if mat_mf_mt(first)[0] != material.mat:
        raise StepError(f"the output has MAT {mat_mf_mt(first)[0]}, not {material.mat}")
    for line in lines:
        if mat_mf_mt(line)[1:] == (3, 1):
            points = int(next(lines, "")[55:66] or 0)
            if points != decks.NGROUPS + 1:
                raise StepError(f"MF3/MT1 has {points} points, not {decks.NGROUPS + 1}")
            return
    raise StepError("the output has no MF3/MT1")


def process_file(source: Path, output_dir: Path, temperature: float = decks.DEFAULT_TEMPERATURE,
                 work_root: Path = None, keep: bool = False, force: bool = False, progress=None) -> Result:
    """
    Process one ENDF file into output_dir/<name>.asc. The log of a failure is in output_dir/logs.
    keep: write the tape of each step, and the log, to a folder in work_root (to find a problem).
    progress(name, step, njoy): called when a step of the nuclide `name` starts or ends (step: a name of STEPS);
    njoy is True while NJOY runs at the same time. It is not called for a nuclide that is done (skipped).
    """
    threads = recipe_threads()
    source = Path(source)
    result = Result(source=source)
    start = time.perf_counter()
    try:
        material = read_material(source)
        result.name = material.name
    except (ValueError, OSError) as e:
        result.error = str(e)
        return result
    result.output = Path(output_dir) / f"{material.name}.asc"
    if result.output.is_file() and not force:
        result.ok = result.skipped = True
        return result

    folder = None
    if keep:
        folder = Path(tempfile.mkdtemp(prefix=f"nisdata_{material.name}_", dir=work_root or default_work_root()))
    notify = None if progress is None else (lambda step, njoy: progress(material.name, step, njoy))
    hook = _Hook(result.steps, notify, folder)
    try:
        from rustjoy import Evaluation, FlowError
        try:
            groups = decks.recipe(material.mat, temperature).run(
                Evaluation.from_file(str(source)), hooks=[hook], threads=threads)
        except FlowError as e:
            raise hook.failed(e) from None
        except Exception as e:
            # a Python error, in an operation (MT5) or in the hook
            hook.log.append(f"==== Python error\n{traceback.format_exc()}\n")
            raise StepError(str(e) if isinstance(e, decks.OperationError) else f"{type(e).__name__}: {e}") from None
        text = groups.to_bytes().decode()
        del groups
        check_text(text, material)
        try:
            text, changed = levels.complete_reactions(text)
        except ValueError as e:
            raise StepError(f"levels failed: {e}") from None
        data = text.encode()
        if changed:
            hook.log.append(f"==== levels\nless than the sum of their levels, corrected: MT={changed}\n")

        result.output.parent.mkdir(parents=True, exist_ok=True)
        # write to a temporary name first, so a stopped run never leaves a part file
        partial = result.output.with_suffix(".part")
        partial.write_bytes(data)
        partial.replace(result.output)
        result.ok = True
    except (StepError, OSError) as e:
        result.error = str(e)
    finally:
        if not result.ok:
            logs = Path(output_dir) / "logs"
            logs.mkdir(parents=True, exist_ok=True)
            (logs / f"{material.name}.log").write_text("".join(hook.log))
        if folder is not None:
            (folder / "steps.log").write_text("".join(hook.log))
        result.seconds = time.perf_counter() - start
    return result
