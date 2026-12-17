"""
Process one ENDF neutron file to 1102 group cross sections (INT=1), the form that NIS reads.

    NJOY:    RECONR, BROADR, UNRESR, HEATR (kerma, damage), GASPR  ->  the PENDF
    PREPRO:  LINEAR, RECENT, SIGMA1, SIXPAK (+ LINEAR of MF9), MERGER, ACTIVATE
    then:    MERGER (the NJOY heating, damage and gas data with the PREPRO data), MERGER, MERGER,
             MT5 (the products of MT=5 in MF10), FIXUP, DICTIN, GROUPIE (1102 groups)  ->  the output

All the steps are rustjoy calls in this process (rustjoy is the Rust port of NJOY2016 and of PREPRO, the same tapes,
faster): the tapes stay in memory, and only the output is written. NJOY runs in a thread at the same time as the
first PREPRO steps (they do not need each other, and rustjoy runs without the GIL), so a nuclide uses up to 2 cores
for part of its time.
"""

import os
import tempfile
import threading
import time
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from . import decks
from .endf import Material, mat_mf_mt, read_material
from .mt5 import add_residual_production_text

# The version of the processing. Change it when a change to the steps changes the output, so that the files of
# an older version are made again (process.py checks it). 1: the first version. 2: the products of MT=5 in MF10
# (wrong: a step in the MT=5 cross section was made a slope, so the products were not 0 below the threshold).
# 3: the products of MT=5, with the steps kept.
VERSION = 3
# the versions that must not be used, also with --allow-old
BAD_VERSIONS = (2,)

# the steps of a nuclide, in order (for the progress of a nuclide).
# NJOY runs at the same time as the steps before "njoy", which is the wait for NJOY to end.
STEPS = ("linear", "recent", "sigma1", "sixpak", "merger 0", "activate", "njoy", "merger 1", "merger 2",
         "merger 3", "merger 4", "mt5", "fixup", "dictin", "groupie")


class StepError(RuntimeError):
    pass


# the rustjoy versions that give the same output (the PREPRO steps use the prustpro API of 0.5)
RUSTJOY = "rustjoy>=0.5,<0.6"


def check_rustjoy() -> None:
    """rustjoy (NJOY and PREPRO) is installed, at a version that the processing knows."""
    try:
        import rustjoy
    except ImportError:
        raise FileNotFoundError(f"the Python package rustjoy is missing (Python 3.10 or newer): "
                                f"pip install '{RUSTJOY}'") from None
    major, minor = (int(v) for v in rustjoy.__version__.split(".")[:2])
    if (major, minor) != (0, 5):
        raise FileNotFoundError(f"rustjoy {rustjoy.__version__} is not a version that the processing knows: "
                                f"pip install '{RUSTJOY}'")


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


def default_work_root() -> Path:
    """A memory file system if there is one (for the files of an archive, and the tapes of --keep)."""
    shm = Path("/dev/shm")
    if shm.is_dir() and os.access(shm, os.W_OK):
        return shm
    return Path(tempfile.gettempdir())


def error_text(log: str) -> str:
    """The first error message in the output of a program, else its last line."""
    lines = [line.strip() for line in log.splitlines() if line.strip()]
    for i, line in enumerate(lines):
        if line.startswith(("ERROR", "Fortran runtime error", "***error", "*** error")) or "error in" in line:
            return " ".join(lines[i:i + 2])
    return lines[-1] if lines else "no output"


class _Steps:
    """
    Runs the PREPRO steps of a nuclide: the time of each step, the listings (for the log of a failure) and, with
    keep, each tape in a folder.
    """

    def __init__(self, timings: dict, notify, keep: Path = None):
        self.timings, self.notify, self.keep = timings, notify, keep
        self.log = []

    def add_log(self, text: str) -> None:
        self.log.append(text)

    def run(self, label: str, function, *args):
        from rustjoy.prustpro import PreproError
        self.notify(label)
        start = time.perf_counter()
        try:
            tape = function(*args)
        except PreproError as e:
            self.add_log(f"==== {label}\n{e.listing or ''}\n{e.terminal or ''}\n")
            raise StepError(f"{label} failed: {e.message or error_text(e.listing or '')}") from None
        finally:
            self.timings[label] = self.timings.get(label, 0.0) + time.perf_counter() - start
        if tape is not None:
            self.add_log(f"==== {label}\n{tape.listing or ''}\n")
            self.write(label, tape)
        return tape

    def run_pipeline(self, pipeline, data):
        from rustjoy import FlowError, PreproError

        current = ""

        def hook(event) -> None:
            nonlocal current
            label = event.name.lower()
            if event.phase == "start":
                current = label
                self.notify(label)
            elif event.phase == "end":
                self.timings[label] = self.timings.get(label, 0.0) + (event.seconds or 0.0)
                self.add_log(f"==== {label}\n{event.log or ''}\n")
                if event.output is not None:
                    self.write(label, event.output.tape)

        try:
            return pipeline.run(data, hooks=[hook])
        except PreproError as e:
            label = current or (e.step or "prepro")
            self.add_log(f"==== {label}\n{e.listing or ''}\n{e.terminal or ''}\n")
            raise StepError(f"{label} failed: {e.message or error_text(e.listing or '')}") from None
        except FlowError as e:
            label = current or "prepro"
            self.add_log(f"==== {label}\n{e}\n")
            raise StepError(f"{label} failed: {e}") from None

    def write(self, label: str, tape) -> None:
        if self.keep is not None:
            tape.to_file(str(self.keep / f"{label.replace(' ', '_').upper()}.OUT"))


class _Stopped(Exception):
    """The nuclide failed in PREPRO, so NJOY stops after its current module."""


class _Njoy:
    """The NJOY step in a thread of its own, at the same time as PREPRO."""

    def __init__(self, material: Material, source: Path, temperature: float):
        self.stop = threading.Event()
        self.seconds = 0.0
        self._pool = ThreadPoolExecutor(max_workers=1, thread_name_prefix=f"njoy_{material.name}")
        self.future: Future = self._pool.submit(self._run, material, source, temperature)

    def _run(self, material: Material, source: Path, temperature: float):
        from rustjoy import Evaluation

        def stop_hook(event) -> None:
            if self.stop.is_set():
                raise _Stopped()
        start = time.perf_counter()
        try:
            # One thread for each module: the run has many nuclides at the same time, and with the rustjoy default
            # (a thread for each core) -j N gives about N x N threads. NJOY_THREADS changes it (not the output).
            return decks.njoy(material.mat, temperature).run(
                Evaluation.from_file(source), hooks=[stop_hook], threads=int(os.environ.get("NJOY_THREADS", "1")))
        finally:
            self.seconds = time.perf_counter() - start

    def finish(self, steps: _Steps):
        """Wait for NJOY: its PENDF tape."""
        from rustjoy import FlowError, NjoyError
        try:
            pendf = self.future.result()
        except NjoyError as e:
            steps.add_log(f"==== njoy: {e.step}\n{e.listing}\n{e.terminal}\n")
            raise StepError(f"njoy failed in {e.step or e.module}: {e.detail or e.message}") from None
        except FlowError as e:
            steps.add_log(f"==== njoy: {e}\n")
            raise StepError(f"njoy failed: {e}") from None
        finally:
            steps.timings["njoy"] = self.seconds
            self._pool.shutdown(wait=False)
        steps.add_log(f"==== njoy\n{pendf.log}\n")
        steps.write("njoy", pendf.tape)
        return pendf.tape

    def cancel(self) -> None:
        """Stop after the current module, without waiting."""
        self.stop.set()
        self._pool.shutdown(wait=False)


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


def _residual_production(steps: _Steps, tape, products_from):
    """The products of MT=5 from MF6 into MF10 (SIXPAK does not make them)."""
    from rustjoy import Pointwise
    steps.notify("mt5")
    start = time.perf_counter()
    text, products = add_residual_production_text(tape.to_bytes().decode(), products_from.to_bytes().decode())
    out = Pointwise.from_bytes(text.encode())
    steps.timings["mt5"] = time.perf_counter() - start
    steps.add_log(f"==== mt5: {products} products of MT=5 added to MF10\n")
    steps.write("mt5", out.tape)
    return out


def process_file(source: Path, output_dir: Path, temperature: float = decks.DEFAULT_TEMPERATURE,
                 work_root: Path = None, keep: bool = False, force: bool = False, progress=None) -> Result:
    """
    Process one ENDF file into output_dir/<name>.asc. The log of a failure is in output_dir/logs.
    keep: write the tape of each step, and the log, to a folder in work_root (to find a problem).
    progress(name, step, njoy): called when a step of the nuclide `name` starts (step: a name of STEPS); njoy is
    True while NJOY runs. It is not called for a nuclide that is done (skipped).
    """
    source = Path(source)
    result = Result(source=source)
    start = time.perf_counter()
    try:
        material = read_material(source)
    except (ValueError, OSError) as e:
        result.error = str(e)
        return result
    result.name = material.name
    result.output = Path(output_dir) / f"{material.name}.asc"
    if result.output.is_file() and not force:
        result.ok = result.skipped = True
        return result

    folder = None
    if keep:
        folder = Path(tempfile.mkdtemp(prefix=f"nisdata_{material.name}_", dir=work_root or default_work_root()))
    njoy = None

    def notify(step: str) -> None:
        if progress is not None:
            progress(material.name, step, njoy is not None)
    steps = _Steps(result.steps, notify, folder)
    try:
        from rustjoy.njoy import Tape
        njoy = _Njoy(material, source, temperature)
        endf_tape = Tape.from_file(str(source))

        linear = steps.run("linear", decks.linear, endf_tape)
        recent = steps.run("recent", decks.recent, linear)
        sigma1 = steps.run("sigma1", decks.sigma1, recent, temperature)
        # the isomer production (MF9) from the MF6 data, if the file has it
        isomers = steps.run("sixpak", decks.isomer_production, sigma1)
        prepro = steps.run("merger 0", decks.merger, [sigma1] + ([isomers] if isomers else []), decks.MERGE_PREPRO)
        activated = steps.run("activate", decks.activate, prepro)

        notify("njoy")
        running, njoy = njoy, None
        pendf = running.finish(steps)
        merged = steps.run("merger 1", decks.merger, [pendf], decks.MERGE_NJOY)
        merged = steps.run("merger 2", decks.merger, [activated, merged], decks.MERGE_BOTH)
        merged = steps.run("merger 3", decks.merger, [merged], decks.MERGE_SELECT)
        merged = steps.run("merger 4", decks.merger, [merged], decks.MERGE_FINAL)
        with_mt5 = _residual_production(steps, merged, sigma1)
        groups = steps.run_pipeline(decks.prepro_group(), with_mt5)
        data = groups.to_bytes()
        check_text(data.decode(), material)

        result.output.parent.mkdir(parents=True, exist_ok=True)
        # write to a temporary name first, so a stopped run never leaves a part file
        partial = result.output.with_suffix(".part")
        partial.write_bytes(data)
        partial.replace(result.output)
        result.ok = True
    except (StepError, OSError) as e:
        result.error = str(e)
    finally:
        if njoy is not None:
            njoy.cancel()
        if not result.ok:
            logs = Path(output_dir) / "logs"
            logs.mkdir(parents=True, exist_ok=True)
            (logs / f"{material.name}.log").write_text("".join(steps.log))
        if folder is not None:
            (folder / "steps.log").write_text("".join(steps.log))
        result.seconds = time.perf_counter() - start
    return result
