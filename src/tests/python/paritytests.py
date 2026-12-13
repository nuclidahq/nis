"""
The same case in python (pynis) and in the nis program gives the same model and the same results, so a case
made in one can be moved to the other and checked there. The input files (text .inp or JSON) are read and
written with the same code in both. Uses the small nuclear data of src/tests/resources/mini (no downloads).
"""

import math
import subprocess
import tempfile
import unittest
from pathlib import Path

import pynis as nis

from .minidatatests import MINI_DECAY, MINI_REACTIONS
from .testdata import NIS_BIN, ROOT

core = nis.core

CASES = [ROOT / "examples" / "activate.inp",
         ROOT / "benchmarks" / "fns" / "Co" / "2000exp_5min.inp",
         ROOT / "benchmarks" / "fns" / "Nb" / "1996exp_7hour.inp"]

# the nis program prints 6 digits
REL_TOL = 1e-5


def same_model(test: unittest.TestCase, a, b) -> None:
    test.assertEqual(a.nuclides, b.nuclides)
    test.assertEqual(a.dt, b.dt)
    test.assertEqual([(s.dt, s.flux) for s in a.steps], [(s.dt, s.flux) for s in b.steps])
    test.assertEqual(a.spectrum is None, b.spectrum is None)
    if a.spectrum is not None:
        test.assertEqual(list(a.spectrum.x), list(b.spectrum.x))
        test.assertEqual(list(a.spectrum.y), list(b.spectrum.y))


def run_python(path: Path, threshold: float = 1e10) -> list:
    """The nuclides (above the threshold) and the total activity of each step, as the nis program gives them."""
    model, file_threshold = core.read_input_file(str(path))
    if file_threshold is not None:
        threshold = file_threshold
    decay_mat = core.decay_mat(core.decay_data_from_file(str(MINI_DECAY)))
    energy = core.decay_energy_data_from_file(str(MINI_DECAY))
    reaction_mat = None
    if model.spectrum is not None:
        reaction_mat = core.reaction_mat(core.reaction_data_from_file(str(MINI_REACTIONS)), model.spectrum)
    steps = []
    for result in core.compute_steps(model, decay_mat, reaction_mat):
        activity = core.compute_activity(energy, core.vector_from_inventory(result.nuclides))
        steps.append((core.filter_nuclides(result, threshold).nuclides, activity))
    return steps


def run_program(path: Path) -> list:
    """The nuclides and the total activity of each step, from the output of the nis program."""
    result = subprocess.run([str(NIS_BIN), "-d", MINI_DECAY, "-r", MINI_REACTIONS, "-i", path],
                            capture_output=True, text=True, check=True)
    steps, nuclides, section = [], {}, None
    for line in result.stdout.splitlines():
        text = line.strip()
        if text == "nuclides":
            nuclides, section = {}, "nuclides"
        elif text == "activity":
            section = "activity"
        elif section == "nuclides" and text:
            name, value = text.split()
            nuclides[name] = float(value)
        elif section == "activity" and text.startswith("total"):
            steps.append((nuclides, float(text.split()[1])))
            section = None
    return steps


class InputFormatTests(unittest.TestCase):
    """The input formats in python: the same code as the nis program."""

    def test_text_and_json_give_the_same_model(self) -> None:
        for path in CASES:
            with self.subTest(case=path.name), tempfile.TemporaryDirectory() as directory:
                model, threshold = core.read_input_file(str(path))
                self.assertIsNone(threshold)
                self.assertTrue(model.steps)
                # text -> JSON -> text, as files and as strings
                json_file, text_file = Path(directory) / "case.json", Path(directory) / "case.inp"
                core.write_input_file(model, str(json_file), 1e5)
                from_json, json_threshold = core.read_input_file(str(json_file))
                self.assertEqual(json_threshold, 1e5)
                same_model(self, model, from_json)
                core.write_input_file(from_json, str(text_file))
                same_model(self, model, core.read_input_file(str(text_file))[0])
                same_model(self, model, core.model_from_json(core.model_to_json(model))[0])
                same_model(self, model, core.model_from_text(core.model_to_text(model)))

    def test_model_made_in_python(self) -> None:
        model = core.BasicModel()
        model.nuclides = {"Co59": 1e22}
        model.steps = [core.TimeStep(3600.0, 1e14), core.TimeStep(15.599999999999994, 0.0), core.TimeStep(60.0)]
        model.dt = 3600.0
        model.spectrum = core.Spectrum([1e-5, 1.0, 2e7], [0.5, 2.5])
        same_model(self, model, core.model_from_text(core.model_to_text(model)))
        same_model(self, model, core.model_from_json(core.model_to_json(model))[0])
        self.assertEqual(core.check_input(model), [])


@unittest.skipUnless(NIS_BIN.exists(), f"needs the nis program ({NIS_BIN}), build it with CMake or give NIS_BIN")
class PythonProgramParityTests(unittest.TestCase):
    """A case gives the same results in python and in the nis program, from a text or a JSON input."""

    def check_same(self, path: Path) -> None:
        python, program = run_python(path), run_program(path)
        self.assertEqual(len(python), len(program))
        for step, ((p_nuclides, p_activity), (n_nuclides, n_activity)) in enumerate(zip(python, program), 1):
            self.assertEqual(set(p_nuclides), set(n_nuclides), f"step {step}")
            for name, value in p_nuclides.items():
                self.assertTrue(math.isclose(value, n_nuclides[name], rel_tol=REL_TOL), f"step {step} {name}")
            self.assertTrue(math.isclose(p_activity, n_activity, rel_tol=REL_TOL), f"step {step} activity")

    def test_text_input(self) -> None:
        for path in CASES:
            with self.subTest(case=path.name):
                self.check_same(path)

    def test_json_input_made_in_python(self) -> None:
        for path in CASES:
            with self.subTest(case=path.name), tempfile.TemporaryDirectory() as directory:
                json_file = Path(directory) / "case.json"
                core.write_input_file(core.read_input_file(str(path))[0], str(json_file), 1e5)
                self.check_same(json_file)


__all__ = ["InputFormatTests", "PythonProgramParityTests"]
