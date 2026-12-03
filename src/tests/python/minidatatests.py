"""
Integration tests with the small nuclear data in src/tests/resources/mini (an extract of JEFF-3.1.1 decay data
and JEFF-4.0 reaction data for Al27, Co59 and Nb93, made by scripts/make_test_data.py). They need no downloads,
so they always run, also in CI where the full reaction data (hours to make) is not there.

The benchmark cases of Al27, Co59 and Nb93 (FNS decay heat, IRDFF-II and EXFOR14 cross sections) run with
pynis, the same as scripts/bench.py, and the results must be the same as in
src/tests/resources/mini/expected_benchmarks.csv. The values are not physics references (the data is only an
extract): the test shows that NIS gives the same results as before. If a change is intended, make the file again:

    NIS_WRITE_EXPECTED=1 uv run pytest src/tests/python/minidatatests.py

and say why in the commit.
"""

import csv
import math
import os
import unittest

from .testdata import ROOT

from nisbench import load_benchmark
from nisbench.engines import NuclearData, run
from nisbench.results import case_rows

MINI_DIR = ROOT / "src" / "tests" / "resources" / "mini"
MINI_DECAY = MINI_DIR / "decay.dec"
MINI_REACTIONS = MINI_DIR / "reactions.reac"
EXPECTED = MINI_DIR / "expected_benchmarks.csv"
BENCHMARKS = ROOT / "benchmarks"

TARGETS = ("Al", "Co", "Nb", "Al27", "Co59", "Nb93")
# the results on another machine or compiler are not the same to the last digit
REL_TOL = 1e-9
# CRAM48 puts rounding noise of ~1e-16 of the largest value into the small ones, so a value is also close if it
# is within this fraction of the largest value of the same case and quantity (100 times the noise)
FLOOR_FRACTION = 1e-14


def _selected(case) -> bool:
    """The cases of the targets: fns/Co/..., exfor14/Co59/..., irdff2/Cf252/Co59-Co58."""
    parts = case.name.replace("-", "/").split("/")
    return any(p in TARGETS for p in parts[:2])


def _text(value) -> str:
    """A number as the same text after a round trip through the CSV file."""
    try:
        return repr(float(value))
    except (TypeError, ValueError):
        return str(value)


# the columns that say which point a value is (the other columns are the experiment and other codes)
KEY_FIELDS = ("benchmark", "case", "quantity", "unit", "time_s", "energy_ev", "source")


def _key(row: dict) -> tuple:
    return tuple(_text(row.get(k, "")) for k in KEY_FIELDS)


class MiniDataBenchmarkTests(unittest.TestCase):
    rows = None

    @classmethod
    def setUpClass(cls) -> None:
        data = NuclearData(decay=MINI_DECAY, reaction=MINI_REACTIONS)
        cls.rows = []
        for name in ("fns", "irdff2", "exfor14"):
            cases = [c for c in load_benchmark(BENCHMARKS / name).cases if _selected(c)]
            for case, results in zip(cases, run(cases, data, "pynis", jobs=1)):
                cls.rows += case_rows(case, results)

    def test_cases_found(self) -> None:
        benchmarks = {r["benchmark"] for r in self.rows}
        self.assertEqual(benchmarks, {"fns", "irdff2", "exfor14"})
        self.assertGreater(len(self.rows), 100)

    def test_same_as_expected(self) -> None:
        if os.environ.get("NIS_WRITE_EXPECTED") == "1":
            with open(EXPECTED, "w", newline="") as f:
                writer = csv.writer(f)
                writer.writerow(KEY_FIELDS + ("nis",))
                for r in self.rows:
                    writer.writerow([r.get(k, "") for k in KEY_FIELDS] + [repr(float(r["nis"]))])
            self.skipTest(f"wrote {EXPECTED}")

        with open(EXPECTED, newline="") as f:
            expected = [(_key(r), float(r["nis"])) for r in csv.DictReader(f)]
        results = [(_key(r), float(r["nis"])) for r in self.rows]
        self.assertEqual([k for k, _ in expected], [k for k, _ in results],
                         "not the same cases and points as in the expected results")
        # the largest value of each (benchmark, case, quantity)
        largest = {}
        for k, v in expected:
            largest[k[:3]] = max(largest.get(k[:3], 0.0), abs(v))
        changed = [f"{k[0]} {k[1]} {k[2]} {k[4] or k[5]}: {r:.12e}, expected {v:.12e}"
                   for (k, v), (_, r) in zip(expected, results)
                   if not math.isclose(r, v, rel_tol=REL_TOL, abs_tol=FLOOR_FRACTION * largest[k[:3]])]
        self.assertFalse(changed, f"{len(changed)} values are not the same as expected, the first ones:\n"
                         + "\n".join(changed[:20]))
