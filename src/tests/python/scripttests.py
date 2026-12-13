"""
Fast tests of the benchmark tools (scripts/nisbench and scripts/bench.py). They need no nuclear data and
no pynis.
"""

import copy
import json
import math
import os
import stat
import struct
import subprocess
import sys
import tempfile
import textwrap
import time
import unittest
from pathlib import Path

from .testdata import BENCHMARKS_DIR, FNS_DIR, FNS_REFERENCE, SCRIPTS_DIR

from nisbench import FormatError, format, load_benchmark, load_benchmarks, load_case
from nisbench import engines, results, stats
from nisbench.convert.fns import interpolate_log
from nisbench.deck import deck_is_current, deck_text


def _small_case() -> dict:
    """A case with all the parts of the format: 2 groups, irradiation, then 2 cooling steps."""
    return {
        "format": "nis-benchmark-case", "version": 1, "benchmark": "test", "name": "a/one", "title": "a test",
        "sample": {"mass_kg": 0.002, "atoms": {"Co59": 1e22, "Ag110m": 1e3}},
        "steps": {"dt_s": [100.0, 10.0, 20.0], "flux_n_m2_s": [1e14, 0.0, 0.0]},
        "spectrum": {"energy_bounds_ev": [1.0, 10.0, 100.0], "values": [0.25, 0.75]},
        "measurements": [{"quantity": "decay_heat", "unit": "uW/g", "steps": [1, 2], "values": [3.0, 2.0],
                          "uncertainties": [0.3, 0.2], "calculations": {"Other code": [3.3, None]}}],
    }


class FormatTests(unittest.TestCase):
    def test_parse(self) -> None:
        case = format.parse_case(_small_case())
        self.assertEqual(case.steps, [(100.0, 1e14), (10.0, 0.0), (20.0, 0.0)])
        self.assertEqual(case.spectrum, ([1.0, 10.0, 100.0], [0.25, 0.75]))
        self.assertEqual(case.end_times(), [100.0, 110.0, 130.0])
        # the cooling time is after the end of the last step with a flux
        self.assertEqual(case.cooling_times([1, 2]), [10.0, 30.0])
        self.assertEqual(case.measurements[0].calculations, {"Other code": [3.3, None]})

    def test_round_trip(self) -> None:
        case = format.parse_case(_small_case())
        self.assertEqual(format.case_to_json(format.parse_case(format.case_to_json(case))), format.case_to_json(case))

    def test_write_and_load(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "a" / "one.json"
            format.write_case(format.parse_case(_small_case()), path)
            case = load_case(path)
            self.assertEqual(case.path, path)
            self.assertEqual(case.deck_path, path.with_suffix(".inp"))
            # the lists of numbers are on one line
            self.assertIn('"dt_s": [100.0, 10.0, 20.0]', path.read_text())

    def test_no_irradiation(self) -> None:
        data = _small_case()
        data["steps"]["flux_n_m2_s"] = [0.0, 0.0, 0.0]
        data["spectrum"] = None
        case = format.parse_case(data)
        self.assertEqual(case.cooling_times([1, 2]), [110.0, 130.0])

    def test_group_structure(self) -> None:
        bounds = format.read_group_structure("CCFE-709")
        self.assertEqual(len(bounds), 710)
        data = _small_case()
        data["spectrum"] = {"group_structure": "CCFE-709", "values": [1.0] * 709}
        self.assertEqual(format.parse_case(data).spectrum[0], bounds)

    def errors(self, change) -> str:
        data = copy.deepcopy(_small_case())
        change(data)
        with self.assertRaises(FormatError) as e:
            format.parse_case(data)
        return str(e.exception)

    def test_bad_cases(self) -> None:
        def set_(path, value):
            def change(data):
                target = data
                for key in path[:-1]:
                    target = target[key]
                target[path[-1]] = value
            return change

        checks = [
            (set_(["version"], 2), '"version" must be 1'),
            (set_(["format"], "x"), '"format" must be'),
            (set_(["sample", "atoms"], {"Cobalt": 1.0}), "not a nuclide name"),
            (set_(["sample", "atoms"], {}), "not empty"),
            (set_(["steps", "dt_s"], [100.0, -1.0, 20.0]), "dt_s must be more than 0"),
            (set_(["steps", "flux_n_m2_s"], [1e14, 0.0]), "one flux for each step"),
            (set_(["spectrum"], None), "needs a spectrum"),
            (set_(["spectrum", "energy_bounds_ev"], [1.0, 10.0]), "needs 3 energy bounds"),
            (set_(["spectrum", "energy_bounds_ev"], [1.0, 100.0, 10.0]), "must go up"),
            (set_(["measurements", 0, "quantity"], "heat"), "unknown quantity"),
            (set_(["measurements", 0, "unit"], "W/cm3"), "unknown unit"),
            (set_(["measurements", 0, "steps"], [1, 3]), "step index from 0 to 2"),
            (set_(["measurements", 0, "steps"], [2, 1]), "must go up"),
            (set_(["measurements", 0, "values"], [1.0]), '"values" has 1 items'),
            (set_(["measurements", 0, "calculations"], {"x": [1.0]}), "one value (or null) for each step"),
            (set_(["measurements", 0, "unit"], "MeV/fission"), 'needs "fissions"'),
            (set_(["sample", "mass_kg"], None), "needs sample.mass_kg"),
            (set_(["measurements", 0, "values"], [1.0, float("inf")]), "must be a number"),
        ]
        for change, message in checks:
            with self.subTest(message=message):
                self.assertIn(message, self.errors(change))


def _source_case() -> dict:
    """A case with a fission source: 1 fission/s for 100 s, then 2 cooling steps."""
    return {
        "format": "nis-benchmark-case", "version": 1, "benchmark": "test", "name": "a/source", "sample": {"atoms": {}},
        "steps": {"dt_s": [100.0, 10.0, 20.0], "flux_n_m2_s": [0.0, 0.0, 0.0], "fission_rate_per_s": [1.0, 0.0, 0.0]},
        "spectrum": None, "fission_source": {"nuclide": "U235", "neutron_energy_ev": 0.0253},
        "measurements": [{"quantity": "beta_heat", "unit": "MeV/(fission/s)", "steps": [1, 2], "values": [3.0, 2.0],
                          "uncertainties": [0.3, 0.2]}],
    }


class FissionSourceFormatTests(unittest.TestCase):
    def errors(self, change) -> str:
        data = _source_case()
        change(data)
        with self.assertRaises(FormatError) as context:
            format.parse_case(data)
        return str(context.exception)

    def test_source_case(self) -> None:
        case = format.parse_case(_source_case())
        self.assertFalse(case.has_deck)
        self.assertEqual(case.fissions, 100.0)
        self.assertEqual(case.last_fission_rate, 1.0)
        # the cooling time is from the end of the step with the fission rate
        self.assertEqual(case.cooling_times([1, 2]), [10.0, 30.0])
        # write and read again
        self.assertEqual(format.parse_case(json.loads(json.dumps(format.case_to_json(case)))), case)

    def test_pulse(self) -> None:
        data = _source_case()
        del data["steps"]["fission_rate_per_s"]
        data["fission_source"]["fissions_at_start"] = 1.0
        data["measurements"][0]["unit"] = "MeV/fission"
        case = format.parse_case(data)
        self.assertEqual(case.fissions, 1.0)
        self.assertEqual(case.cooling_times([1, 2]), [110.0, 130.0])

    def test_units(self) -> None:
        case = format.parse_case(_source_case())
        mev = 1.602176634e-13
        # heat over the fission rate (1/s): 2 MeV/s at 1 fission/s is 2 MeV/(fission/s)
        self.assertAlmostEqual(results.nis_value(case, "beta_heat", "MeV/(fission/s)", {"beta_heat": 2 * mev}, 10.0), 2.0)
        # t * P per fission: 100 fissions
        self.assertAlmostEqual(results.nis_value(case, "beta_heat", "MeV/fission", {"beta_heat": 2 * mev}, 10.0), 0.2)

    def test_bad_source_cases(self) -> None:
        checks = [
            (lambda d: d.pop("fission_source"), "it can be empty with a"),
            (lambda d: (d.pop("fission_source"), d["sample"].update(atoms={"U235": 1.0})), 'needs a "fission_source"'),
            (lambda d: d["fission_source"].update(nuclide="Uranium"), "must be a nuclide name"),
            (lambda d: d["fission_source"].pop("neutron_energy_ev"), "neutron_energy_ev must be a number"),
            (lambda d: d["steps"].update(fission_rate_per_s=[1.0]), "one rate for each step"),
            (lambda d: d["steps"].update(fission_rate_per_s=[0.0, 0.0, 0.0]), "needs \"fissions_at_start\" or a step"),
            (lambda d: d.update(fissions=5.0), '"fissions" is the fissions of the source'),
        ]
        for change_data, message in checks:
            with self.subTest(message=message):
                self.assertIn(message, self.errors(change_data))
        # a unit per fission rate needs a step with a fission rate
        data = _source_case()
        del data["steps"]["fission_rate_per_s"]
        data["fission_source"]["fissions_at_start"] = 1.0
        with self.assertRaises(FormatError) as context:
            format.parse_case(data)
        self.assertIn("needs a step with a fission rate", str(context.exception))

    def test_no_deck_for_the_nis_program(self) -> None:
        case = format.parse_case(_source_case())
        with self.assertRaises(RuntimeError):
            engines._run_program(case, Path("nis"), engines.NuclearData(decay=Path("x")))


class FnsBenchmarkTests(unittest.TestCase):
    def test_all_cases_load(self) -> None:
        benchmark = load_benchmark(FNS_DIR)
        self.assertEqual(benchmark.category, "fusion")
        self.assertEqual(len(benchmark.cases), 132)
        for case in benchmark.cases:
            self.assertEqual(len(case.spectrum[1]), 709)
            self.assertGreater(case.steps[0][1], 0.0)
            self.assertTrue(all(flux == 0.0 for _, flux in case.steps[1:]))
            # one cooling step to each measured time
            self.assertEqual(case.measurements[0].steps, list(range(1, len(case.steps))))

    def test_decks_are_made_from_the_cases(self) -> None:
        for case in load_benchmark(FNS_DIR).cases:
            self.assertTrue(deck_is_current(case), f"{case.deck_path} is not made from {case.path}")

    def test_select_cases(self) -> None:
        names = [c.name for c in load_benchmark(FNS_DIR, ["Co", "Fe/1996exp_7hour"]).cases]
        self.assertEqual(names, ["Co/1996exp_5min", "Co/1996exp_7hour", "Co/2000exp_5min", "Fe/1996exp_7hour"])
        # a prefix is a full part of the name: "C" is not "Co"
        self.assertEqual(load_benchmark(FNS_DIR, ["C"]).cases, [])

    def test_all_benchmarks(self) -> None:
        self.assertIn("fns", [b.name for b in load_benchmarks()])
        with self.assertRaises(FormatError):
            load_benchmarks(["no_such_benchmark"])

    def test_reference_has_all_cases(self) -> None:
        rows, calculations = results.read_results([FNS_REFERENCE])
        self.assertEqual(calculations, ["FISPACT-II (TENDL-2017)"])
        cases = load_benchmark(FNS_DIR).cases
        self.assertEqual({r["case"] for r in rows}, {c.name for c in cases})
        self.assertEqual(len(rows), sum(len(c.measurements[0].values) for c in cases))


class DeckTests(unittest.TestCase):
    def test_deck_text(self) -> None:
        case = format.parse_case(_small_case())
        text = deck_text(case)
        lines = [line for line in text.splitlines() if line and not line.startswith("#")]
        self.assertEqual(lines[:3], ["dt 1.000000000e+02 1.000000000e+14", "dt 1.000000000e+01 0",
                                     "dt 2.000000000e+01 0"])
        self.assertIn("    Ag110m 1.000000000e+03", lines)
        self.assertEqual(lines[-3:], ["spectrum", "    1.000000000e+00 1.000000000e+01 1.000000000e+02",
                                      "    2.500000000e-01 7.500000000e-01"])

    def test_no_spectrum(self) -> None:
        data = _small_case()
        data["steps"]["flux_n_m2_s"] = [0.0, 0.0, 0.0]
        data["spectrum"] = None
        lines = [line for line in deck_text(format.parse_case(data)).splitlines() if not line.startswith("#")]
        self.assertNotIn("spectrum", lines)


class ResultsTests(unittest.TestCase):
    def test_units(self) -> None:
        case = format.parse_case(_small_case())
        step = {"decay_heat": 2.0, "beta_heat": 1.0, "gamma_heat": 1.0, "alpha_heat": 0.0, "activity": 1e6}
        # 2 W in 2 g is 1 W/g = 1e6 uW/g
        self.assertAlmostEqual(results.nis_value(case, "decay_heat", "uW/g", step, 10.0), 1e6)
        self.assertAlmostEqual(results.nis_value(case, "decay_heat", "W", step, 10.0), 2.0)
        self.assertAlmostEqual(results.nis_value(case, "activity", "Bq/g", step, 10.0), 5e5)
        case.fissions = 1e10
        mev = 1.602176634e-13
        self.assertAlmostEqual(results.nis_value(case, "beta_heat", "MeV/s/fission", step, 10.0), 1.0 / mev / 1e10)
        # t * P(t)
        self.assertAlmostEqual(results.nis_value(case, "beta_heat", "MeV/fission", step, 10.0), 10.0 / mev / 1e10)

    def test_rows_and_file(self) -> None:
        case = format.parse_case(_small_case())
        steps = [{"decay_heat": h, "beta_heat": 0, "gamma_heat": 0, "alpha_heat": 0, "activity": 0}
                 for h in (9e-6, 6e-6, 4e-6)]
        rows = results.case_rows(case, steps)
        self.assertEqual([r["time_s"] for r in rows], ["10", "30"])
        self.assertEqual([float(r["nis"]) for r in rows], [3.0, 2.0])
        self.assertEqual([r["Other code"] for r in rows], ["3.300000e+00", ""])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "r.csv"
            results.write_results(path, rows, results.calculation_names([case]))
            read, calculations = results.read_results([path])
        self.assertEqual(calculations, ["Other code"])
        self.assertEqual(read[0]["nis"], 3.0)
        self.assertTrue(math.isnan(read[1]["Other code"]))

    def _write_run(self, directory: str, name: str, heats: tuple, label: str = None) -> Path:
        case = format.parse_case(_small_case())
        steps = [{"decay_heat": h, "beta_heat": 0, "gamma_heat": 0, "alpha_heat": 0, "activity": 0} for h in heats]
        column = results.nis_column(label)
        path = Path(directory) / name
        results.write_results(path, results.case_rows(case, steps, column), results.calculation_names([case]), column)
        return path

    def test_labelled_runs_are_next_to_each_other(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            jeff = self._write_run(directory, "jeff.csv", (9e-6, 6e-6, 4e-6), "JEFF-4.0")
            tendl = self._write_run(directory, "tendl.csv", (9e-6, 3e-6, 1e-6), "TENDL-2025")
            with open(tendl) as f:
                self.assertIn("nis (TENDL-2025)", f.readline())
            rows, calculations, nis_name = results.read_runs([jeff, tendl])
        self.assertEqual(nis_name, "NIS (JEFF-4.0)")
        self.assertEqual(calculations, ["NIS (TENDL-2025)", "Other code"])
        self.assertEqual([r["nis"] for r in rows], [3.0, 2.0])
        self.assertEqual([r["NIS (TENDL-2025)"] for r in rows], [1.5, 0.5])
        self.assertEqual(rows[0]["Other code"], 3.3)

        text = stats.report(rows, calculations, worst=3, nis_name=nis_name)
        self.assertIn("│ A │ NIS-JEFF-4.0 ", text)
        self.assertIn("│ B │ NIS-TENDL-2025 ", text)
        self.assertIn("│ A / B │ NIS-JEFF-4.0 / NIS-TENDL-2025 │", text)
        self.assertIn("A (NIS-JEFF-4.0) and B (NIS-TENDL-2025) differ most", text)

    def test_files_of_the_same_run_are_joined(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            first = self._write_run(directory, "a.csv", (9e-6, 6e-6, 4e-6))
            again = self._write_run(directory, "b.csv", (9e-6, 3e-6, 1e-6))
            rows, calculations, nis_name = results.read_runs([first, again])
            # no label and a label are two runs
            labelled = self._write_run(directory, "c.csv", (9e-6, 3e-6, 1e-6), "X")
            _, with_label, _ = results.read_runs([first, labelled])
        # the later file replaces the values of the same run
        self.assertEqual(nis_name, "NIS")
        self.assertEqual(calculations, ["Other code"])
        self.assertEqual([r["nis"] for r in rows], [1.5, 0.5])
        self.assertEqual(with_label, ["NIS (X)", "Other code"])

    def test_uncertainty_column(self) -> None:
        """the standard deviation of NIS is a column of its own, in the unit of the measurement, not a code"""
        case = format.parse_case(_small_case())
        steps = [{"decay_heat": h, "decay_heat_std": 0.1 * h, "beta_heat": 0, "gamma_heat": 0, "alpha_heat": 0,
                  "activity": 0} for h in (9e-6, 6e-6, 4e-6)]
        with tempfile.TemporaryDirectory() as directory:
            paths = []
            for label in (None, "X"):
                column = results.nis_column(label)
                rows = results.case_rows(case, steps, column)
                self.assertEqual([float(r[results.uncertainty_column(column)]) for r in rows], [0.3, 0.2])
                paths.append(Path(directory) / f"{label}.csv")
                results.write_results(paths[-1], rows, results.calculation_names([case]), column)
            with open(paths[1]) as f:
                self.assertIn("nis (X),nis (X) uncertainty,Other code", f.readline())
            rows, calculations, _ = results.read_runs(paths)
        self.assertEqual(calculations, ["NIS (X)", "Other code"])
        self.assertEqual([r["nis uncertainty"] for r in rows], [0.3, 0.2])
        self.assertEqual([r["NIS (X) uncertainty"] for r in rows], [0.3, 0.2])
        # a later file of the same run with no uncertainty: the old uncertainty is not kept with the new value
        with tempfile.TemporaryDirectory() as directory:
            with_std = Path(directory) / "a.csv"
            column = results.nis_column()
            results.write_results(with_std, results.case_rows(case, steps, column), results.calculation_names([case]),
                                  column)
            without = self._write_run(directory, "b.csv", (9e-6, 3e-6, 1e-6))
            rows, _, _ = results.read_runs([with_std, without])
        self.assertEqual([r["nis"] for r in rows], [1.5, 0.5])
        self.assertTrue(all("nis uncertainty" not in r for r in rows))

    def test_label_check(self) -> None:
        self.assertEqual(results.nis_column(), "nis")
        self.assertEqual(results.nis_column("TENDL-2025"), "nis (TENDL-2025)")
        with self.assertRaises(ValueError):
            results.nis_column("a,b")

    def test_nis_output(self) -> None:
        output = textwrap.dedent("""\
            step 1
                time 300
                flux 1e+14

            nuclides
                Co60 1e10

            activity
                total 7.0

            decay_heat
                total 2.5e-03
                light_particle 1e-3
                electromagnetic 1.5e-3
                heavy_particle 0

            step 2
            decay_heat
                total 1.25e-03
            """)
        steps = engines.parse_nis_output(output)
        self.assertEqual(len(steps), 2)
        self.assertEqual(steps[0], {"activity": 7.0, "decay_heat": 2.5e-3, "beta_heat": 1e-3,
                                    "gamma_heat": 1.5e-3, "alpha_heat": 0.0})
        self.assertEqual(steps[1], {"decay_heat": 1.25e-3})

    def test_nis_output_with_uncertainties(self) -> None:
        output = textwrap.dedent("""\
            uncertainty
                method linear
                parameters 36

            step 1
                time 300
                flux 1e+14

            nuclides
                Co60 1e10 1e8

            activity
                total 7.0 0.5

            decay_heat
                total 2.5e-03 1e-4
                light_particle 1e-3 2e-5

            activity_budget
                0.9 Co59 (n,g)
                0.1 neutron flux
            """)
        steps = engines.parse_nis_output(output)
        self.assertEqual(steps, [{"activity": 7.0, "activity_std": 0.5, "decay_heat": 2.5e-3, "decay_heat_std": 1e-4,
                                  "beta_heat": 1e-3, "beta_heat_std": 2e-5}])


class StatsTests(unittest.TestCase):
    def test_uncertainty_agreement(self) -> None:
        rows = [{"benchmark": "b", "case": "c", "quantity": "decay_heat", "experiment": 1.0, "uncertainty": u_exp,
                 "nis": c, "nis uncertainty": u} for c, u, u_exp in
                [(1.025, 0.03, 0.04), (1.15, 0.06, 0.08), (0.7, 0.1, 0.0), (1.0, math.nan, 0.1)]]
        # z = 0.5, 1.5, 3 (the last point has no NIS uncertainty)
        n, median, one, two, chi2 = stats.uncertainty_agreement(rows, "b", "decay_heat")
        self.assertEqual(n, 3)
        self.assertAlmostEqual(one, 1 / 3)
        self.assertAlmostEqual(two, 2 / 3)
        self.assertAlmostEqual(chi2, (0.25 + 2.25 + 9) / 3)
        self.assertAlmostEqual(median, 0.06 / 1.15)
        self.assertIsNone(stats.uncertainty_agreement(rows, "b", "activity"))
        rows = [dict(r, time_s=float(i)) for i, r in enumerate(rows)]
        text = stats.report(rows, [], worst=0)
        self.assertIn("within 1 s", text)
        self.assertIn("│ A: NIS │      3 │", text)

    def test_fraction_within(self) -> None:
        # symmetric in log: 1.25 and 0.8 are both within 25 %
        self.assertEqual(stats.fraction_within([1.25, 0.8, 2.0, 1.0], 0.25), 0.75)

    def test_geometric_mean(self) -> None:
        self.assertAlmostEqual(stats.geometric_mean([0.5, 2.0]), 1.0)

    def test_same_points_for_all_codes(self) -> None:
        nan = math.nan
        rows = [{"benchmark": "b", "case": "c", "quantity": "decay_heat", "experiment": e, "nis": n, "X": x}
                for e, n, x in ((1.0, 2.0, 1.0), (1.0, 4.0, nan), (0.0, 1.0, 1.0))]
        ratios = stats.case_ratios(rows, ["X"])
        # only the first point has the experiment, NIS and X
        self.assertEqual(ratios[("b", "decay_heat")]["c"], {"nis": [2.0], "X": [1.0]})

    def test_report(self) -> None:
        rows, calculations = results.read_results([FNS_REFERENCE])
        text = stats.report(rows, calculations, worst=3)
        self.assertIn("fns · decay heat · 132 cases", text)
        self.assertNotIn("\033", text)
        # all the lines of a table have the same width, also with colours
        for colored in (False, True):
            plain = stats.strip_colors(stats.report(rows, calculations, worst=3, color=colored))
            table = []
            for line in plain.splitlines():
                if line and line[0] in "┌│├└":
                    table.append(len(line))
                elif table:
                    self.assertEqual(len(set(table)), 1)
                    table = []
        self.assertIn("\033[", stats.report(rows, calculations, worst=3, color=True))
        ascii_text = stats.report(rows, calculations, worst=3, unicode=False)
        self.assertTrue(all(ord(ch) < 128 for ch in ascii_text.replace("·", "").replace("±", "")))

    def test_uncertain_cases_are_marked(self) -> None:
        rows = [{"benchmark": "b", "case": c, "quantity": "decay_heat", "experiment": 1.0, "uncertainty": u,
                 "nis": n} for c, u, n in (("good", 0.05, 1.5), ("bad", 2.0, 3.0))]
        self.assertEqual(stats.case_uncertainties(rows), {("b", "decay_heat", "good"): 0.05,
                                                          ("b", "decay_heat", "bad"): 2.0})
        text = stats.report(rows, [], worst=5)
        self.assertIn("bad *", text)
        self.assertNotIn("good *", text)
        self.assertIn("±200%", text)


class InterpolationTests(unittest.TestCase):
    def test_interpolate_log_at_the_points(self) -> None:
        times = [1.0, 2.0, 4.0]
        values = [100.0, 10.0, 1.0]
        for t, v in zip(times, values):
            self.assertAlmostEqual(interpolate_log(times, values, t), v)

    def test_interpolate_log_between_the_points(self) -> None:
        # the log is linear in time, so the middle is the geometric mean
        self.assertAlmostEqual(interpolate_log([0.0, 2.0], [100.0, 1.0], 1.0), 10.0)

    def test_interpolate_log_outside(self) -> None:
        self.assertTrue(math.isnan(interpolate_log([1.0, 2.0], [1.0, 2.0], 0.5)))
        self.assertTrue(math.isnan(interpolate_log([1.0, 2.0], [1.0, 2.0], 3.0)))
        # no log of 0
        self.assertTrue(math.isnan(interpolate_log([1.0, 2.0], [0.0, 2.0], 1.5)))


class CommandLineTests(unittest.TestCase):
    def bench(self, *arguments) -> subprocess.CompletedProcess:
        return subprocess.run([sys.executable, str(SCRIPTS_DIR / "bench.py"), *map(str, arguments)],
                              capture_output=True, text=True)

    def test_list_and_check(self) -> None:
        result = self.bench("list")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("fns", result.stdout)
        result = self.bench("check", "fns")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_check_finds_a_changed_deck(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "test").mkdir()
            (root / "test" / "benchmark.json").write_text(json.dumps({
                "format": "nis-benchmark", "version": 1, "name": "test", "title": "Test", "category": "other",
                "description": "a test", "source": "made by the test"}))
            format.write_case(format.parse_case(_small_case() | {"benchmark": "test"}), root / "test" / "a" / "one.json")
            self.assertEqual(self.bench("check", "--root", root).returncode, 1)
            self.assertEqual(self.bench("decks", "--root", root).returncode, 0)
            self.assertEqual(self.bench("check", "--root", root).returncode, 0)
            # a bad case file gives an error, not a traceback
            (root / "test" / "a" / "one.json").write_text("{}")
            result = self.bench("list", "--root", root)
            self.assertEqual(result.returncode, 2)
            self.assertIn("error:", result.stderr)


def _write_cache(path: Path, version: int = engines._CACHE_VERSION) -> None:
    path.write_bytes(engines._CACHE_MAGIC + struct.pack("=I", version) + b"\0" * 8)


class ReactionCacheTests(unittest.TestCase):
    """reaction_cache makes the cache with a fake nis_cache program, which writes only a header."""

    def setUp(self) -> None:
        self._directory = tempfile.TemporaryDirectory()
        self.directory = Path(self._directory.name)
        self.endf = self.directory / "data.reac"
        self.endf.write_text("not really ENDF\n")
        self.cache = self.directory / "data.nisreac"
        self.calls = self.directory / "calls.txt"

        self.nis_cache = self.directory / "nis_cache"
        self.nis_cache.write_text(textwrap.dedent(f"""\
            #!{sys.executable}
            import struct, sys
            output = sys.argv[sys.argv.index("-o") + 1]
            with open(output, "wb") as f:
                f.write({engines._CACHE_MAGIC!r} + struct.pack("=I", {engines._CACHE_VERSION}) + bytes(8))
            with open({str(self.calls)!r}, "a") as f:
                f.write("called\\n")
            """))
        self.nis_cache.chmod(self.nis_cache.stat().st_mode | stat.S_IXUSR)

    def tearDown(self) -> None:
        self._directory.cleanup()

    def made(self) -> int:
        return len(self.calls.read_text().splitlines()) if self.calls.exists() else 0

    def test_cache_version(self) -> None:
        _write_cache(self.cache, 7)
        self.assertEqual(engines._cache_version(self.cache), 7)
        self.assertIsNone(engines._cache_version(self.endf))
        self.assertIsNone(engines._cache_version(self.directory / "missing"))

    def test_a_cache_is_used_as_it_is(self) -> None:
        _write_cache(self.cache)
        self.assertEqual(engines.reaction_cache(self.cache, self.nis_cache), self.cache)
        self.assertEqual(self.made(), 0)

    def test_made_if_missing(self) -> None:
        self.assertEqual(engines.reaction_cache(self.endf, self.nis_cache), self.cache)
        self.assertEqual(self.made(), 1)
        self.assertEqual(engines._cache_version(self.cache), engines._CACHE_VERSION)
        self.assertFalse(self.cache.with_suffix(".nisreac.tmp").exists())

        # it is up to date now, so it is not made again
        engines.reaction_cache(self.endf, self.nis_cache)
        self.assertEqual(self.made(), 1)

    def test_made_if_older_than_the_data(self) -> None:
        _write_cache(self.cache)
        old = time.time() - 3600
        os.utime(self.cache, (old, old))
        engines.reaction_cache(self.endf, self.nis_cache)
        self.assertEqual(self.made(), 1)

    def test_made_if_another_version(self) -> None:
        _write_cache(self.cache, engines._CACHE_VERSION + 1)
        engines.reaction_cache(self.endf, self.nis_cache)
        self.assertEqual(self.made(), 1)
        self.assertEqual(engines._cache_version(self.cache), engines._CACHE_VERSION)


__all__ = ["FormatTests", "FnsBenchmarkTests", "DeckTests", "ResultsTests", "StatsTests",
           "InterpolationTests", "CommandLineTests", "ReactionCacheTests"]
