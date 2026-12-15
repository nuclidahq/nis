"""
Process one ENDF neutron file to 1102 group cross sections (INT=1), the form that NIS reads.

    NJOY:    RECONR, BROADR, UNRESR, HEATR (kerma, damage), GASPR  ->  NJOY.OUT (PENDF)
             (a rustjoy pipeline in this process: rustjoy is the Rust port of NJOY2016, the same tapes, faster)
    PREPRO:  LINEAR, RECENT, SIGMA1, SIXPAK (+ LINEAR of MF9), MERGER, ACTIVATE  ->  ACTIVATE.OUT
    then:    MERGER (the NJOY heating, damage and gas data with the PREPRO data), MERGER, MERGER,
             FIXUP, DICTIN, GROUPIE (1102 groups)  ->  the output

All the steps of a nuclide run in one work folder. NJOY runs in a thread at the same time as the first PREPRO
steps (they do not need each other), so a nuclide uses up to 2 cores for part of its time. NJOY writes only its
output (NJOY.OUT), because MERGER reads it.
"""

import os
import shutil
import subprocess
import tempfile
import threading
import time
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

from . import decks
from .endf import Material, mat_mf_mt, read_material
from .mt5 import add_residual_production

# The version of the processing. Change it when a change to the steps changes the output, so that the files of
# an older version are made again (process.py checks it). 1: the first version. 2: the products of MT=5 in MF10
# (wrong: a step in the MT=5 cross section was made a slope, so the products were not 0 below the threshold).
# 3: the products of MT=5, with the steps kept.
VERSION = 3
# the versions that must not be used, also with --allow-old
BAD_VERSIONS = (2,)

# the steps of a nuclide, in order (for the progress of a nuclide; "linear (MF9)" only if the file has MF6 isomers).
# NJOY runs at the same time as the steps before "njoy", which is the wait for NJOY to end.
STEPS = ("linear", "recent", "sigma1", "sixpak", "linear (MF9)", "merger 0", "activate", "njoy", "merger 1",
         "merger 2", "merger 3", "merger 4", "mt5", "fixup", "dictin", "groupie")

PREPRO_CODES = ("linear", "recent", "sigma1", "sixpak", "merger", "activate", "fixup", "dictin", "groupie")


class StepError(RuntimeError):
    pass


# the rustjoy versions that give the same output (the NJOY step uses the pipeline API of 0.4)
RUSTJOY = "rustjoy>=0.4,<0.5"


def check_rustjoy() -> None:
    """rustjoy (the NJOY step) is installed, at a version that the processing knows."""
    try:
        import rustjoy
    except ImportError:
        raise FileNotFoundError(f"the Python package rustjoy is missing (Python 3.10 or newer): "
                                f"pip install '{RUSTJOY}'") from None
    major, minor = (int(v) for v in rustjoy.__version__.split(".")[:2])
    if (major, minor) != (0, 4):
        raise FileNotFoundError(f"rustjoy {rustjoy.__version__} is not a version that the processing knows: "
                                f"pip install '{RUSTJOY}'")


@dataclass
class Tools:
    prepro_dir: Path

    def prepro(self, code: str) -> Path:
        return self.prepro_dir / code

    def check_prepro(self) -> None:
        """The PREPRO programs are there."""
        missing = [str(p) for p in [self.prepro(c) for c in PREPRO_CODES]
                   if not (p.is_file() and os.access(p, os.X_OK))]
        if missing:
            raise FileNotFoundError("these programs are missing (build them with: process.py tools): "
                                    + ", ".join(missing))

    def check(self) -> None:
        """All that the processing needs: the PREPRO programs and rustjoy."""
        self.check_prepro()
        check_rustjoy()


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
    """A memory file system if there is one (PREPRO reads and writes many scratch files)."""
    shm = Path("/dev/shm")
    if shm.is_dir() and os.access(shm, os.W_OK):
        return shm
    return Path(tempfile.gettempdir())


def _log(work: Path, text: str) -> None:
    with open(work / "steps.log", "a") as f:
        f.write(text)


def _prepro(tools: Tools, code: str, deck: str, work: Path, outputs: list, timings: dict, label: str = "",
            notify=None) -> None:
    """Run one PREPRO code with its input deck (<CODE>.INP) in the work folder. notify(step): the step starts."""
    if notify is not None:
        notify(label or code)
    start = time.perf_counter()
    (work / f"{code.upper()}.INP").write_text(deck)
    run = subprocess.run([str(tools.prepro(code))], cwd=work, stdin=subprocess.DEVNULL,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log = run.stdout.decode(errors="replace")
    _log(work, f"==== {label or code} (exit {run.returncode})\n{log}\n")
    timings[label or code] = time.perf_counter() - start
    missing = [o for o in outputs if not (work / o).is_file() or (work / o).stat().st_size == 0]
    # a PREPRO code can stop on an error in the data with exit code 0
    if run.returncode != 0 or missing or "Execution Terminated" in log:
        raise StepError(f"{label or code} failed (exit {run.returncode}"
                        f"{', no ' + ', '.join(missing) if missing else ''}): {error_text(log)}")


def error_text(log: str) -> str:
    """The first error message in the output of a program, else its last line."""
    lines = [line.strip() for line in log.splitlines() if line.strip()]
    for i, line in enumerate(lines):
        if line.startswith(("ERROR", "Fortran runtime error", "***error", "*** error")) or "error in" in line:
            return " ".join(lines[i:i + 2])
    return lines[-1] if lines else "no output"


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

    def finish(self, work: Path, timings: dict) -> Path:
        """Wait for NJOY and write its PENDF to NJOY.OUT."""
        from rustjoy import FlowError, NjoyError
        try:
            pendf = self.future.result()
        except NjoyError as e:
            _log(work, f"==== njoy: {e.step}\n{e.listing}\n{e.terminal}\n")
            raise StepError(f"njoy failed in {e.step or e.module}: {e.detail or e.message}") from None
        except FlowError as e:
            _log(work, f"==== njoy: {e}\n")
            raise StepError(f"njoy failed: {e}") from None
        finally:
            timings["njoy"] = self.seconds
            self._pool.shutdown(wait=False)
        _log(work, f"==== njoy\n{pendf.log}\n")
        target = work / "NJOY.OUT"
        pendf.to_file(target)
        return target

    def cancel(self) -> None:
        """Stop after the current module, without waiting (nothing of NJOY is in the work folder)."""
        self.stop.set()
        self._pool.shutdown(wait=False)


def check_output(path: Path, material: Material) -> None:
    """The output has the material and the 1102 group total cross section (MF3/MT1)."""
    with open(path) as f:
        f.readline()
        first = f.readline()
        if mat_mf_mt(first)[0] != material.mat:
            raise StepError(f"the output has MAT {mat_mf_mt(first)[0]}, not {material.mat}")
        for line in f:
            if mat_mf_mt(line)[1:] == (3, 1):
                points = int(f.readline()[55:66])
                if points != decks.NGROUPS + 1:
                    raise StepError(f"MF3/MT1 has {points} points, not {decks.NGROUPS + 1}")
                return
    raise StepError("the output has no MF3/MT1")


def process_file(source: Path, output_dir: Path, tools: Tools, temperature: float = decks.DEFAULT_TEMPERATURE,
                 work_root: Path = None, keep: bool = False, force: bool = False, progress=None) -> Result:
    """
    Process one ENDF file into output_dir/<name>.asc. The logs of a failure are in output_dir/logs.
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

    work = Path(tempfile.mkdtemp(prefix=f"nisdata_{material.name}_", dir=work_root or default_work_root()))
    timings = result.steps
    njoy = None

    def notify(step: str) -> None:
        if progress is not None:
            progress(material.name, step, njoy is not None)
    try:
        njoy = _Njoy(material, source, temperature)
        (work / "ENDF.IN").symlink_to(source.resolve())

        _prepro(tools, "linear", decks.linear("ENDF.IN", "LINEAR.OUT", "1.00000-04"), work, ["LINEAR.OUT"], timings,
                notify=notify)
        _prepro(tools, "recent", decks.recent("LINEAR.OUT", "RECENT.OUT"), work, ["RECENT.OUT"], timings, notify=notify)
        _prepro(tools, "sigma1", decks.sigma1("RECENT.OUT", "SIGMA1.OUT", temperature), work, ["SIGMA1.OUT"],
                timings, notify=notify)
        _prepro(tools, "sixpak", decks.sixpak("SIGMA1.OUT"), work, [], timings, notify=notify)
        sources = ["SIGMA1.OUT"]
        # the isomer production (MF9) from the MF6 data, if the file has it
        if (work / "ENDFB.MF9").is_file() and (work / "ENDFB.MF9").stat().st_size > 0:
            _prepro(tools, "linear", decks.linear("ENDFB.MF9", "MF9.LINEAR", "1.00000-02"), work, ["MF9.LINEAR"],
                    timings, "linear (MF9)", notify=notify)
            sources.append("MF9.LINEAR")
        _prepro(tools, "merger", decks.merger("MERGER.OUT0", sources, decks.MERGE_PREPRO), work, ["MERGER.OUT0"],
                timings, "merger 0", notify=notify)
        _prepro(tools, "activate", decks.activate("MERGER.OUT0", "ACTIVATE.OUT"), work, ["ACTIVATE.OUT"], timings,
                notify=notify)

        notify("njoy")
        running, njoy = njoy, None
        running.finish(work, timings)
        _prepro(tools, "merger", decks.merger("MERGER.OUT1", ["NJOY.OUT"], decks.MERGE_NJOY), work,
                ["MERGER.OUT1"], timings, "merger 1", notify=notify)
        _prepro(tools, "merger", decks.merger("MERGER.OUT2", ["ACTIVATE.OUT", "MERGER.OUT1"], decks.MERGE_BOTH),
                work, ["MERGER.OUT2"], timings, "merger 2", notify=notify)
        _prepro(tools, "merger", decks.merger("MERGER.OUT3", ["MERGER.OUT2"], decks.MERGE_SELECT), work,
                ["MERGER.OUT3"], timings, "merger 3", notify=notify)
        _prepro(tools, "merger", decks.merger("MERGER.OUT4", ["MERGER.OUT3"], decks.MERGE_FINAL), work,
                ["MERGER.OUT4"], timings, "merger 4", notify=notify)
        # the products of MT=5 from MF6 into MF10 (SIXPAK does not make them)
        notify("mt5")
        step_start = time.perf_counter()
        products = add_residual_production(work / "MERGER.OUT4", work / "MT5.OUT", work / "SIGMA1.OUT")
        timings["mt5"] = time.perf_counter() - step_start
        _log(work, f"mt5: {products} products of MT=5 added to MF10")
        _prepro(tools, "fixup", decks.fixup("MT5.OUT", "FIXUP.OUT"), work, ["FIXUP.OUT"], timings, notify=notify)
        _prepro(tools, "dictin", decks.dictin("FIXUP.OUT", "DICTIN.OUT"), work, ["DICTIN.OUT"], timings, notify=notify)
        _prepro(tools, "groupie", decks.groupie("DICTIN.OUT", "GROUPIE.OUT"), work, ["GROUPIE.OUT"], timings,
                notify=notify)
        check_output(work / "GROUPIE.OUT", material)

        result.output.parent.mkdir(parents=True, exist_ok=True)
        # write to a temporary name first, so a stopped run never leaves a part file
        partial = result.output.with_suffix(".part")
        shutil.copyfile(work / "GROUPIE.OUT", partial)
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
            if (work / "steps.log").is_file():
                shutil.copyfile(work / "steps.log", logs / f"{material.name}.log")
        if not keep:
            shutil.rmtree(work, ignore_errors=True)
        result.seconds = time.perf_counter() - start
    return result
