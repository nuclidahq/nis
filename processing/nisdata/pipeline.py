"""
Process one ENDF neutron file to 1102 group cross sections (INT=1), the form that NIS reads.

    NJOY:    RECONR, BROADR, UNRESR, HEATR (kerma, damage), GASPR  ->  NJOY.OUT (PENDF)
             (rustjoy by default, the Rust port of NJOY2016: the same tapes, faster)
    PREPRO:  LINEAR, RECENT, SIGMA1, SIXPAK (+ LINEAR of MF9), MERGER, ACTIVATE  ->  ACTIVATE.OUT
    then:    MERGER (the NJOY heating, damage and gas data with the PREPRO data), MERGER, MERGER,
             FIXUP, DICTIN, GROUPIE (1102 groups)  ->  the output

All the steps of a nuclide run in one work folder. NJOY runs at the same time as the first PREPRO
steps (they do not need each other), so a nuclide uses up to 2 cores for part of its time.
"""

import os
import shutil
import subprocess
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import decks
from .endf import Material, mat_mf_mt, read_material
from .mt5 import add_residual_production

# The version of the processing. Change it when a change to the steps changes the output, so that the files of
# an older version are made again (process.py checks it). 1: the first version. 2: the products of MT=5 in MF10
# (wrong: a step in the MT=5 cross section was made a slope, so the products were not 0 below the threshold).
# 3: the products of MT=5, with the steps kept. 4: the SIXPAK range line with its leading spaces (before, SIXPAK
# read MAT 11-9999 and MT 999-999, so there was no isomer production (MF9) from the MF6 data).
VERSION = 4
# the versions that must not be used, also with --allow-old (3: no MF9 from MF6, 2: also the MT=5 error). The
# files of version 1 have no version in their first line, and --allow-old can use them.
BAD_VERSIONS = (2, 3)

# the steps of a nuclide, in order (for the progress of a nuclide; "linear (MF9)" only if the file has MF6 isomers).
# NJOY runs at the same time as the steps before "njoy", which is the wait for NJOY to end.
STEPS = ("linear", "recent", "sigma1", "sixpak", "linear (MF9)", "merger 0", "activate", "njoy", "merger 1",
         "merger 2", "merger 3", "merger 4", "mt5", "fixup", "dictin", "groupie")

PREPRO_CODES = ("linear", "recent", "sigma1", "sixpak", "merger", "activate", "fixup", "dictin", "groupie")


class StepError(RuntimeError):
    pass


@dataclass
class Tools:
    njoy: Path
    prepro_dir: Path

    def prepro(self, code: str) -> Path:
        return self.prepro_dir / code

    def check(self) -> None:
        missing = [str(p) for p in [self.njoy] + [self.prepro(c) for c in PREPRO_CODES]
                   if not (p.is_file() and os.access(p, os.X_OK))]
        if missing:
            raise FileNotFoundError("these programs are missing (build them with: process.py tools): "
                                    + ", ".join(missing))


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


def _start_njoy(tools: Tools, material: Material, source: Path, work: Path, temperature: float):
    folder = work / "njoy"
    folder.mkdir()
    (folder / "tape20").symlink_to(source.resolve())
    deck = decks.njoy(material.mat, temperature)
    (folder / "input").write_text(deck)
    log = open(folder / "stdout", "wb")
    # One rustjoy thread: the run has many nuclides at the same time, and with the rustjoy default (a thread for
    # each core) -j N gives about N x N threads. Set NJOY_THREADS to change it (the output does not change).
    env = {**os.environ, "NJOY_THREADS": os.environ.get("NJOY_THREADS", "1")}
    with open(folder / "input") as stdin:
        process = subprocess.Popen([str(tools.njoy)], cwd=folder, stdin=stdin, stdout=log, stderr=subprocess.STDOUT,
                                   env=env)
    return process, log, time.perf_counter()


def _finish_njoy(process, log, start, work: Path, timings: dict) -> Path:
    code = process.wait()
    log.close()
    timings["njoy"] = time.perf_counter() - start
    folder = work / "njoy"
    output = folder / "tape35"
    text = (folder / "stdout").read_text(errors="replace")
    _log(work, f"==== njoy (exit {code})\n{text}\n")
    if code != 0 or not output.is_file() or output.stat().st_size == 0:
        raise StepError(f"njoy failed (exit {code}): {error_text(text)}")
    target = work / "NJOY.OUT"
    output.rename(target)
    return target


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
        njoy = _start_njoy(tools, material, source, work, temperature)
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

        process, log, njoy_start = njoy
        notify("njoy")
        njoy = None
        _finish_njoy(process, log, njoy_start, work, timings)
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
            process, log, _ = njoy
            process.kill()
            process.wait()
            log.close()
        if not result.ok:
            logs = Path(output_dir) / "logs"
            logs.mkdir(parents=True, exist_ok=True)
            if (work / "steps.log").is_file():
                shutil.copyfile(work / "steps.log", logs / f"{material.name}.log")
        if not keep:
            shutil.rmtree(work, ignore_errors=True)
        result.seconds = time.perf_counter() - start
    return result
