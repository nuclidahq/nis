"""Paths to the nuclear data, the benchmarks and the programs, for the python tests."""

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent.parent
DATA_DIR = ROOT / "data"
BENCHMARKS_DIR = ROOT / "benchmarks"
FNS_DIR = BENCHMARKS_DIR / "fns"
# the NIS results of all the FNS cases, the FNS regression test compares with it
FNS_REFERENCE = FNS_DIR / "results" / "nis_reference.csv"

JEFF311_DECAY = DATA_DIR / "jeff311.dec"
ENDFBVII_DECAY = DATA_DIR / "endfbvii1.dec"
JEFF4_REACTION = DATA_DIR / "jeff4.reac"
# fission yields, from the NEA data bank (see the README)
JEFF311_NFY = DATA_DIR / "jeff311.nfy"
JEFF311_SFY = DATA_DIR / "jeff311.sfy"

# The tests that compare the results with the full reaction data (data/jeff4.reac) to a reference
# (benchmarks/*/results/nis_reference.csv) allow this relative difference. The reaction data is made on each
# machine, and its last digits depend on the versions of the processing tools (NJOY2016 or rustjoy, PREPRO):
# a cross section can change by up to ~1e-4 between them. 1e-3 is 10 times that, so these tests do not fail on
# processing noise, but they still find a real change of the results. A small change of NIS itself is found by
# src/tests/python/minidatatests.py and the C++ tests, which use committed data and a tolerance of 1e-9.
REACTION_DATA_REL_TOL = 1e-3

# the nis program, from the CMake build (or give its path in NIS_BIN)
NIS_BIN = Path(os.environ.get("NIS_BIN", ROOT / "build" / "bin" / "nis"))

# the benchmark scripts are not a package, so add their folder to the path
SCRIPTS_DIR = ROOT / "scripts"
# the data processing package (processing/nisdata)
PROCESSING_DIR = ROOT / "processing"
for _folder in (SCRIPTS_DIR, PROCESSING_DIR):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))


def has_data(path: Path, min_size: int = 100_000) -> bool:
    """True if the data file is there (an old git lfs checkout can have a small text pointer file in its place)."""
    return path.exists() and path.stat().st_size > min_size
