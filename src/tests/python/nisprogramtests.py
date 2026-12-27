"""
Tests of the nis program (from the CMake build, or NIS_BIN). Some FNS decks are run with the program and
must give the same decay heat as benchmarks/fns/results/nis_reference.csv (made with nispy). This tests the parts
that only the program has: the input decks, the steps with a flux and the cooling steps, and the output.

Needs the nuclear data (processing/process.py bootstrap).
"""

import csv
import math
import re
import subprocess
import tempfile
import unittest
from pathlib import Path

import pytest

from .testdata import FNS_DIR, FNS_REFERENCE, JEFF311_DECAY, JEFF4_REACTION, NIS_BIN, has_data

from nisbench import load_benchmark
from nisbench.engines import NuclearData, parse_nis_output, reaction_cache, run
from nisbench.results import case_rows

CASES = ["Co/2000exp_5min", "Fe/1996exp_7hour", "Ni/2000exp_5min"]


def _nis(*arguments, stdin=None) -> subprocess.CompletedProcess:
    return subprocess.run([str(NIS_BIN), *map(str, arguments)], capture_output=True, text=True, input=stdin)


@pytest.mark.slow
@unittest.skipUnless(NIS_BIN.exists(), f"needs the nis program ({NIS_BIN}), build it with CMake or give NIS_BIN")
@unittest.skipUnless(has_data(JEFF311_DECAY) and has_data(JEFF4_REACTION),
                     "needs data/jeff311.dec and data/jeff4.reac (processing/process.py bootstrap)")
class NisProgramTests(unittest.TestCase):
    def test_decks_same_as_reference(self) -> None:
        # nis_cache next to nis makes the cache, if it is not there yet
        cache = reaction_cache(JEFF4_REACTION, NIS_BIN.parent / "nis_cache")
        with open(FNS_REFERENCE) as f:
            reference = list(csv.DictReader(f))

        cases = load_benchmark(FNS_DIR, CASES).cases
        self.assertEqual([c.name for c in cases], CASES)
        results = run(cases, NuclearData(decay=JEFF311_DECAY, reaction=cache), engine="nis", nis=NIS_BIN, jobs=3)
        for case, step_results in zip(cases, results):
            expected = [float(r["nis"]) for r in reference if r["case"] == case.name]
            heats = [float(r["nis"]) for r in case_rows(case, step_results)]
            self.assertEqual(len(heats), len(expected), case.name)
            for heat, value in zip(heats, expected):
                self.assertTrue(math.isclose(heat, value, rel_tol=1e-4),
                                f"{case.name}: {heat:.6e} uW/g, reference {value:.6e}")

    def test_decay_only_steps(self) -> None:
        # Co60: 2 steps of one half life with no spectrum, so no reaction data is needed
        half_life = 1.6634e8
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "co60.inp"
            deck.write_text(f"dt {half_life}\ndt {half_life} 0\n\nnuclides\n    Co60 1e+20\n")
            result = _nis("-d", JEFF311_DECAY, "-i", deck)
        self.assertEqual(result.returncode, 0, result.stderr)

        # one block for each step
        self.assertEqual(re.findall(r"^step (\d+)$", result.stdout, re.MULTILINE), ["1", "2"])
        co60 = [float(v) for v in re.findall(r"^\s*Co60\s+([0-9.eE+-]+)", result.stdout, re.MULTILINE)]
        self.assertEqual(len(co60), 2)
        self.assertTrue(math.isclose(co60[0], 0.5e20, rel_tol=1e-3), co60)
        self.assertTrue(math.isclose(co60[1], 0.25e20, rel_tol=1e-3), co60)
        heats = [step["decay_heat"] for step in parse_nis_output(result.stdout)]
        self.assertEqual(len(heats), 2)
        self.assertTrue(math.isclose(heats[1] / heats[0], 0.5, rel_tol=1e-3))

    def test_flux_without_spectrum_fails(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "bad.inp"
            deck.write_text("dt 10 1e14\n\nnuclides\n    Co59 1e+20\n")
            result = _nis("-d", JEFF311_DECAY, "-i", deck)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("spectrum", result.stderr)

    def test_spectrum_without_reaction_data_fails(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "bad.inp"
            deck.write_text("dt 10\n\nnuclides\n    Co59 1e+20\n\nspectrum\n    1e6 2e6\n    1e10\n")
            result = _nis("-d", JEFF311_DECAY, "-i", deck)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("--reaction-data", result.stderr)


@unittest.skipUnless(NIS_BIN.exists(), f"needs the nis program ({NIS_BIN}), build it with CMake or give NIS_BIN")
class NisInputTests(unittest.TestCase):
    """The JSON input and the checks before a run. Only the decay only run needs data."""

    HIGH_FLUX = ('{"nuclides": {"Co59": 1e20}, "steps": [{"dt": 10, "flux": 1e20}, {"dt": 60, "flux": 0}],'
                 ' "spectrum": {"energies": [1e6, 2e6], "values": [1]}, "threshold": 1e10}')

    def test_check_warns_for_high_flux(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "run.json"
            deck.write_text(self.HIGH_FLUX)
            result = _nis("-i", deck, "--check")
            strict = _nis("-i", deck, "--check", "--strict")
            higher = _nis("-i", deck, "--check", "--high-flux", "1e21")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("warning: Step 1", result.stderr)
        self.assertEqual(strict.returncode, 2, strict.stderr)
        self.assertEqual(higher.returncode, 0, higher.stderr)
        self.assertNotIn("warning", higher.stderr)

    def test_bad_input_gives_exit_code_2(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            bad_json = Path(directory) / "bad.json"
            bad_json.write_text('{"nuclides": {"H3": 1}, "steps": [{"dt": 1},]}')
            bad_values = Path(directory) / "bad_values.json"
            bad_values.write_text('{"nuclides": {"Xx1": 1}, "steps": [{"dt": 0}]}')
            syntax = _nis("-i", bad_json, "--check")
            values = _nis("-i", bad_values, "--check")
        self.assertEqual(syntax.returncode, 2, syntax.stderr)
        self.assertIn("line 1", syntax.stderr)
        self.assertEqual(values.returncode, 2, values.stderr)
        self.assertIn("Xx1", values.stderr)
        self.assertIn("Step 1", values.stderr)

    def test_default_run_does_not_check(self) -> None:
        # no -d: the same error as before the options that do not run
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "run.json"
            deck.write_text(self.HIGH_FLUX)
            result = _nis("-i", deck)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("--decay-data is required", result.stderr)

    @unittest.skipUnless(has_data(JEFF311_DECAY), "needs data/jeff311.dec (processing/process.py bootstrap)")
    def test_validate_then_run(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "h3.json"
            # back in time: possible, but usually a mistake
            deck.write_text('{"nuclides": {"H3": 1e20}, "steps": [{"dt": -3.888e8}]}')
            default = _nis("-d", JEFF311_DECAY, "-i", deck)
            validated = _nis("-d", JEFF311_DECAY, "-i", deck, "--validate")
        # by default only the errors that make the result empty or wrong with no message stop the run
        self.assertEqual(default.returncode, 0, default.stderr)
        self.assertEqual(default.stderr, "")
        h3 = float(re.search(r"^\s*H3\s+(\S+)", default.stdout, re.MULTILINE).group(1))
        self.assertTrue(math.isclose(h3, 2e20, rel_tol=1e-2), h3)
        self.assertEqual(validated.returncode, 2, validated.stderr)
        self.assertIn("Step 1", validated.stderr)
        self.assertEqual(validated.stdout, "")

    @unittest.skipUnless(has_data(JEFF311_DECAY), "needs data/jeff311.dec (processing/process.py bootstrap)")
    def test_nuclide_that_a_run_would_leave_out_is_an_error(self) -> None:
        # 99Tcm is not a name that NIS knows, and h3 is the same nuclide as H3
        for name, text in (("99Tcm", "Unknown nuclide"), ("h3", "are the same nuclide")):
            with self.subTest(name), tempfile.TemporaryDirectory() as directory:
                deck = Path(directory) / "run.inp"
                deck.write_text(f"dt 60\n\nnuclides\n    H3 1e20\n    {name} 1e20\n")
                result = _nis("-d", JEFF311_DECAY, "-i", deck)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(name, result.stderr)
                self.assertIn(text, result.stderr)
                self.assertEqual(result.stdout, "")

    @unittest.skipUnless(has_data(JEFF311_DECAY), "needs data/jeff311.dec (processing/process.py bootstrap)")
    def test_input_that_gives_an_empty_or_wrong_result_is_an_error(self) -> None:
        inputs = {"": "no nuclides", "dt 60\n": "no nuclides", "nuclides\n  H3 1\n": "Step 1",
                  "dt 60\n\nnuclides\n  H3 nan\n": "H3", "dt 60\n\nnuclides\n  H3 -1\n": "H3",
                  "dt 60\ndt 0\n\nnuclides\n  H3 1\n": "Step 2", "dt 60 -1e14\n\nnuclides\n  H3 1\n": "flux"}
        for text, message in inputs.items():
            with self.subTest(text), tempfile.TemporaryDirectory() as directory:
                deck = Path(directory) / "run.inp"
                deck.write_text(text)
                result = _nis("-d", JEFF311_DECAY, "-i", deck)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(message, result.stderr)
                self.assertEqual(result.stdout, "")

    @unittest.skipUnless(Path("/dev/stdin").exists(), "needs /dev/stdin")
    def test_input_from_a_pipe(self) -> None:
        # a pipe can be read only one time
        with tempfile.TemporaryDirectory() as directory:
            deck, text = Path(directory) / "run.json", Path(directory) / "run.inp"
            deck.write_text(self.HIGH_FLUX)
            self.assertEqual(_nis("-i", deck, "--write-input", text).returncode, 0)
            for content in (deck.read_text(), text.read_text()):
                with self.subTest(content[:10]):
                    again = Path(directory) / "again.inp"
                    result = _nis("-i", "/dev/stdin", "--write-input", again, stdin=content)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(again.read_text(), text.read_text())

    @unittest.skipUnless(Path("/dev/full").exists(), "needs /dev/full")
    @unittest.skipUnless(has_data(JEFF311_DECAY), "needs data/jeff311.dec (processing/process.py bootstrap)")
    def test_output_to_a_full_disk_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as directory, open("/dev/full", "w") as full:
            deck = Path(directory) / "run.inp"
            deck.write_text("dt 60\n\nnuclides\n    H3 1e20\n")
            result = subprocess.run([str(NIS_BIN), "-d", str(JEFF311_DECAY), "-i", str(deck)],
                                    stdout=full, stderr=subprocess.PIPE, text=True)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("output", result.stderr)

    @unittest.skipUnless(Path("/dev/full").exists(), "needs /dev/full")
    def test_full_disk_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "run.json"
            deck.write_text(self.HIGH_FLUX)
            result = _nis("-i", deck, "--write-input", "/dev/full")
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("/dev/full", result.stderr)

    def test_write_input_json_and_text(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "run.json"
            deck.write_text(self.HIGH_FLUX)
            text, again = Path(directory) / "run.inp", Path(directory) / "again.json"
            self.assertEqual(_nis("-i", deck, "--write-input", text).returncode, 0)
            self.assertEqual(_nis("-i", text, "--write-input", again).returncode, 0)
            self.assertIn("dt 10 1e+20", text.read_text())
            self.assertIn('"Co59": 1e+20', again.read_text())

    @unittest.skipUnless(has_data(JEFF311_DECAY), "needs data/jeff311.dec (processing/process.py bootstrap)")
    def test_json_gives_same_result_as_text(self) -> None:
        half_life = 1.6634e8
        with tempfile.TemporaryDirectory() as directory:
            text = Path(directory) / "co60.inp"
            text.write_text(f"dt {half_life}\ndt {half_life} 0\n\nnuclides\n    Co60 1e+20\n")
            json_deck = Path(directory) / "co60.json"
            json_deck.write_text('{"nuclides": {"Co60": 1e20}, "steps": [{"dt": %r}, {"dt": %r, "flux": 0}]}'
                                 % (half_life, half_life))
            from_text = _nis("-d", JEFF311_DECAY, "-i", text)
            from_json = _nis("-d", JEFF311_DECAY, "-i", json_deck)
        self.assertEqual(from_text.returncode, 0, from_text.stderr)
        self.assertEqual(from_json.returncode, 0, from_json.stderr)
        self.assertEqual(from_text.stdout, from_json.stdout)


__all__ = ["NisProgramTests", "NisInputTests"]
