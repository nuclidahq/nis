"""
Tests of the terminal output (processing/nisdata/ui.py, the live view of a run) and of workflow.py (the steps of
the commands, and when a benchmark run is up to date). They need nothing.
"""

import io
import os
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path

from .testdata import ROOT

from nisdata import ui
from nisdata.pipeline import Result
from nisdata.runner import RunView

sys.path.insert(0, str(ROOT))
import workflow  # noqa: E402


class UiTests(unittest.TestCase):
    def test_duration(self) -> None:
        self.assertEqual(ui.duration(4.21), "4.2s")
        self.assertEqual(ui.duration(102), "1m42s")
        self.assertEqual(ui.duration(3780), "1h03m")

    def test_bar(self) -> None:
        plain = ui.Style(False)
        self.assertEqual(ui.bar(0.5, 10, plain), "#####-----")
        self.assertEqual(ui.bar(2.0, 4, plain), "####")
        coloured = ui.Style(True)
        self.assertEqual(ui.visible_length(ui.bar(0.33, 10, coloured)), 10)

    def test_fit(self) -> None:
        s = ui.Style(True)
        text = s("a long red text", "red") + " and more"
        cut = ui.fit(text, 8)
        self.assertEqual(ui.visible_length(cut), 8)
        self.assertTrue(cut.endswith("\033[0m"))
        self.assertEqual(ui.fit("short", 8), "short")

    def test_no_colour(self) -> None:
        self.assertEqual(ui.Style(False)("text", "red", "bold"), "text")
        os.environ["NO_COLOR"] = "1"
        try:
            self.assertFalse(ui.Style.for_stream(io.StringIO(), "tty").enabled)
        finally:
            del os.environ["NO_COLOR"]

    def test_live_view_not_in_a_terminal(self) -> None:
        stream = io.StringIO()
        self.assertFalse(ui.use_live(stream))
        with ui.Live(lambda: ["a line that changes"], stream, enabled=ui.use_live(stream)) as live:
            live.print("stays")
        self.assertEqual(stream.getvalue(), "stays\n")

    def test_live_view(self) -> None:
        stream = io.StringIO()
        with ui.Live(lambda: ["one", "two"], stream, enabled=True, rate=100) as live:
            time.sleep(0.05)
            live.print("stays")
        text = stream.getvalue()
        self.assertIn("stays\n", text)
        # the block is drawn, cleared (2 lines up), and the cursor is shown again at the end
        self.assertIn("\033[2F\033[J", text)
        self.assertTrue(text.endswith("\033[?25h"))

    def test_run_view_plain(self) -> None:
        stream = io.StringIO()
        with RunView("JEFF-4.0", 2, 2, "plain", stream=stream) as view:
            view.step("Fe56", "sigma1", True)
            self.assertIn("Fe56", "\n".join(view.render()))
            view.finished(Result(source=Path("a"), name="Fe56", ok=True, seconds=1.5, steps={"njoy": 1.0}))
            view.finished(Result(source=Path("b"), name="Co59", error="linear failed"))
        view.summary([], 2.0)
        lines = stream.getvalue().splitlines()
        self.assertEqual(lines[0], "[1/2] Fe56         1.5 s  ok")
        self.assertEqual(lines[1], "[2/2] Co59         0.0 s  FAILED: linear failed")
        self.assertIn("FAILED JEFF-4.0: 0 nuclides", lines[2])
        self.assertIn("1 done · 0 skipped · 1 failed", lines[3])

    def test_steps(self) -> None:
        stream = io.StringIO()
        steps = ui.Steps("test", 3, "plain", stream)
        steps.skip("first", "up to date")
        with self.assertRaises(ui.StepFailed):
            steps.run("second", [sys.executable, "-c", "import sys; sys.exit(3)"])
        steps.end(failed=True)
        text = stream.getvalue()
        self.assertIn("-- [1/3] first", text)
        self.assertIn("FAILED [2/3] second", text)
        self.assertIn("exit 3", text)
        self.assertIn("stopped", text)

    def test_steps_live(self) -> None:
        stream = io.StringIO()
        steps = ui.Steps("test", 1, "tty", stream)
        steps.run("print", [sys.executable, "-c", "print('hello'); print('the last line')"],
                  note=lambda output: output[-1])
        self.assertIn("the last line", stream.getvalue().splitlines()[-1])


class WorkflowTests(unittest.TestCase):
    def _plan(self, *argv) -> list:
        parser_args = ["--results", tempfile.mkdtemp()]
        captured = {}

        def run(plan, title):
            captured["names"] = [name for name, _ in plan.items]
            captured["results"] = plan.results
            return 0
        original = workflow.Plan.run
        workflow.Plan.run = run
        try:
            workflow.main(list(argv) + parser_args)
        finally:
            workflow.Plan.run = original
        return captured

    def test_compare_steps(self) -> None:
        plan = self._plan("compare", "--reactions", "jeff4", "tendl2025", "--decay", "jeff311")
        names = plan["names"]
        self.assertIn("build NIS", names)
        self.assertIn("data/jeff311.dec", names)
        self.assertIn("data/tendl2025.reac", names)
        self.assertLess(names.index("build NIS"), names.index("data/jeff4.reac"))
        self.assertLess(names.index("data/jeff4.reac"), names.index("fns  jeff4+jeff311"))
        self.assertEqual(names[-2:], ["fns  statistics", "fns  plot of decay_heat"])
        self.assertEqual([p.name for p in plan["results"]], ["fns-stats.txt", "fns-summary.png"])

    def test_all_benchmarks(self) -> None:
        names = self._plan("bench", "--benchmark", "all", "--reactions", "jeff4")["names"]
        for benchmark in workflow.BENCHMARKS:
            self.assertIn(f"{benchmark}  jeff4+jeff4", names)
        # the fission benchmark needs the fission yields
        self.assertIn("data/jeff4.nfy", names)

    def test_reprocess(self) -> None:
        def options(*argv):
            parser = workflow.argparse.ArgumentParser()
            workflow._add_options(parser)
            return [str(o) for o in workflow._run_options(parser.parse_args(list(argv)))]
        self.assertNotIn("--force", options())
        self.assertNotIn("--work-dir", options())
        self.assertIn("--force", options("--reprocess"))
        # --force of workflow.py does the benchmark runs again, not the processing
        self.assertNotIn("--force", options("--force"))
        given = options("--work-dir", "scratch")
        self.assertEqual(Path(given[given.index("--work-dir") + 1]), Path("scratch").resolve())

    def test_up_to_date(self) -> None:
        folder = Path(tempfile.mkdtemp())
        data, target = folder / "data.reac", folder / "run.csv"
        self.assertFalse(workflow.up_to_date(target, [data]))
        data.write_text("data")
        target.write_text("result")
        os.utime(data, (1000, 1000))
        self.assertTrue(workflow.up_to_date(target, [data]))
        os.utime(data, None)
        os.utime(target, (1000, 1000))
        self.assertFalse(workflow.up_to_date(target, [data]))

    def test_help(self) -> None:
        run = subprocess.run([sys.executable, str(ROOT / "workflow.py"), "--help"], capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        for command in ("setup", "data", "bench", "compare", "test-data", "test", "clean"):
            self.assertIn(command, run.stdout)


if __name__ == "__main__":
    unittest.main()
