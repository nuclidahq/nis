#!/usr/bin/env python3
"""
NIS: get the data, process it and compare the benchmark results.

Commands:
    setup        get the C++ dependencies, build NIS (CMake) and pynis (uv)
    data         get the decay data, and make the reaction data of each library (NJOY and PREPRO: hours)
    bench        run the benchmark for each reaction library, all with the same decay data
    compare      the C/E statistics of all the runs next to each other, and a summary plot of each benchmark
    all          data, bench and compare
    test-data    the data files that the tests need
    test         the C++ and the Python tests
    clean        delete the results

Choose the data with --reactions (jeff4, tendl<year>) and --decay (jeff311, jeff4, endfbvii1, endfbviii0), and the
benchmark with --benchmark (fns, irdff2, exfor14, fission_decay_heat, or all). For example:

    python3 workflow.py setup
    python3 workflow.py compare --benchmark all
    python3 workflow.py compare --reactions jeff4 tendl2025 --decay jeff4 -j 10

The results are in results/: <benchmark>-<reactions>+<decay>.csv for each run, and <benchmark>-stats.txt and
<benchmark>-summary.png for the comparison (<benchmark>-<quantity>-summary.png for a benchmark with more than one
quantity). A run is done again only when its data changes.

A reaction data file of an older version of the processing is made again (hours). --allow-old uses it as it is.
--reprocess processes all the nuclides again (hours), and --force does the benchmark runs again.
"""

import argparse
import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "processing"))

from nisdata import ui  # noqa: E402

PROCESS = [sys.executable, "processing/process.py"]
PREPRO = ROOT / "processing" / "tools" / "prepro" / "groupie"
NIS_CACHE = ROOT / "build" / "bin" / "nis_cache"
ENDFTK = ROOT / "dependencies" / "ENDFtk"

# the benchmarks of --benchmark all, and the quantities of each (one summary plot for each quantity)
BENCHMARKS = {
    "fns": ("decay_heat",),
    "irdff2": ("cross_section",),
    "exfor14": ("cross_section",),
    "fission_decay_heat": ("decay_heat", "beta_heat", "gamma_heat"),
}


def rel(path) -> Path:
    """The path from the root of the repository if it is in it (the steps run there), else the path."""
    path = Path(path).absolute()
    try:
        return path.relative_to(ROOT)
    except ValueError:
        return path


def _uv() -> list:
    return [os.environ.get("UV", "uv")]


def _bench() -> list:
    return _uv() + ["run", "python", "scripts/bench.py"]


class Plan:
    """The steps of a command: each is (name, function(steps)). Shown as [i/n] name."""

    def __init__(self, args):
        self.args = args
        self.items = []
        self.results = []
        self.names = set()

    def add(self, name: str, function) -> None:
        if name not in self.names:
            self.names.add(name)
            self.items.append((name, function))

    def run(self, title: str) -> int:
        steps = ui.Steps(title, len(self.items), self.args.progress)
        try:
            for name, function in self.items:
                function(steps, name)
        except ui.StepFailed:
            steps.end(failed=True)
            return 1
        except KeyboardInterrupt:
            steps.end(failed=True)
            return 130
        steps.end(results=self.results)
        return 0


# ---- the steps

def _last_line(output: list) -> str:
    return output[-1].strip() if output else ""


def add_build(plan: Plan) -> None:
    jobs = str(plan.args.jobs)
    if not ENDFTK.is_dir():
        plan.add("get the C++ dependencies",
                 lambda steps, name: steps.run(name, ["bash", "docker/setup_local_deps.sh"], cwd=ROOT))
    plan.add("configure NIS (CMake)", lambda steps, name: steps.run(
        name, ["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release"], cwd=ROOT))
    plan.add("build NIS", lambda steps, name: steps.run(
        name, ["cmake", "--build", "build", "-j", jobs], cwd=ROOT))


def add_setup(plan: Plan) -> None:
    add_build(plan)
    plan.add("build pynis (uv sync)", lambda steps, name: steps.run(name, _uv() + ["sync"], cwd=ROOT))


def _process(*arguments) -> list:
    return PROCESS + [str(a) for a in arguments]


def _run_options(args) -> list:
    options = ["-j", args.jobs, "--progress", args.progress]
    options += ["--allow-old"] if args.allow_old else []
    options += ["--force"] if args.reprocess else []
    options += ["--work-dir", Path(args.work_dir).resolve()] if args.work_dir else []
    return options


def add_tools(plan: Plan) -> None:
    if not PREPRO.is_file():
        plan.add("build prustpro (PREPRO)", lambda steps, name: steps.run(
            name, _process("tools", "-j", plan.args.jobs), cwd=ROOT))


def add_decay(plan: Plan, library: str) -> None:
    # process.py does nothing if the file is there, so it is called each time
    plan.add(f"data/{library}.dec", lambda steps, name: steps.run(name, _process("decay", library), cwd=ROOT,
                                                                   note=_last_line))


def add_yields(plan: Plan, library: str) -> None:
    plan.add(f"data/{library}.nfy", lambda steps, name: steps.run(name, _process("yields", library), cwd=ROOT,
                                                                   note=_last_line))


def add_reactions(plan: Plan, library: str) -> None:
    add_tools(plan)
    if library.startswith("tendl"):
        command = _process("tendl", "--year", library[len("tendl"):], *_run_options(plan.args))
    else:
        command = _process("reactions", library, *_run_options(plan.args))
    # live=False: the processing has its own live view
    plan.add(f"data/{library}.reac", lambda steps, name: steps.run(name, command, cwd=ROOT, live=False))


def add_data(plan: Plan) -> None:
    add_decay(plan, plan.args.decay)
    for library in plan.args.reactions:
        add_reactions(plan, library)


def _benchmarks(args) -> list:
    return list(BENCHMARKS) if args.benchmark == "all" else [args.benchmark]


def run_file(args, benchmark: str, reactions: str) -> Path:
    return rel(args.results) / f"{benchmark}-{reactions}+{args.decay}.csv"


def _inputs(args, benchmark: str, reactions: str) -> list:
    inputs = [Path("data") / f"{reactions}.reac", Path("data") / f"{args.decay}.dec"]
    if benchmark == "fission_decay_heat":
        inputs.append(Path("data") / f"{args.yields}.nfy")
    return inputs


def up_to_date(target: Path, inputs: list) -> bool:
    """The target is there and is not older than any of the inputs (as make does it)."""
    target, inputs = ROOT / target, [ROOT / p for p in inputs]
    if not target.is_file():
        return False
    time = target.stat().st_mtime
    return all(p.is_file() and p.stat().st_mtime <= time for p in inputs)


def add_runs(plan: Plan) -> None:
    args = plan.args
    # NIS first (fast if it is up to date), so that nis_cache writes the reaction cache version that the code reads
    add_build(plan)
    add_data(plan)
    if "fission_decay_heat" in _benchmarks(args):
        add_yields(plan, args.yields)
    for benchmark in _benchmarks(args):
        for reactions in args.reactions:
            add_run(plan, benchmark, reactions)


def add_run(plan: Plan, benchmark: str, reactions: str) -> None:
    args = plan.args
    output = run_file(args, benchmark, reactions)
    label = f"{reactions}+{args.decay}"

    def step(steps: ui.Steps, name: str) -> None:
        # the data steps before this one can change the inputs, so the check is made now
        if not args.force and up_to_date(output, _inputs(args, benchmark, reactions)):
            steps.skip(name, f"up to date: {output}")
            return
        (ROOT / output).parent.mkdir(parents=True, exist_ok=True)
        # the reaction cache (data/<reactions>.nisreac) is made again with nis_cache if it is older than the .reac
        # file or of another cache version
        command = _bench() + ["run", benchmark, "--label", label, "--decay-data", f"data/{args.decay}.dec",
                              "--reaction-data", f"data/{reactions}.reac", "--nis-cache", rel(NIS_CACHE),
                              "--jobs", args.jobs, "--output", output]
        if benchmark == "fission_decay_heat":
            command += ["--fission-yields", f"data/{args.yields}.nfy"]
        steps.run(name, command, cwd=ROOT, note=_last_line)

    plan.add(f"{benchmark}  {label}", step)
    plan.results.append(output)


def summary_file(args, benchmark: str, quantity: str) -> Path:
    suffix = f"-{quantity}" if len(BENCHMARKS[benchmark]) > 1 else ""
    return rel(args.results) / f"{benchmark}{suffix}-summary.png"


def add_compare(plan: Plan) -> None:
    args = plan.args
    add_runs(plan)
    plan.results = []
    for benchmark in _benchmarks(args):
        runs = [run_file(args, benchmark, r) for r in args.reactions]
        stats = rel(args.results) / f"{benchmark}-stats.txt"
        plan.add(f"{benchmark}  statistics", lambda steps, name, runs=runs, stats=stats: steps.run(
            name, _bench() + ["stats"] + runs + ["--output", stats], cwd=ROOT, live=False))
        plan.results.append(stats)
        for quantity in BENCHMARKS[benchmark]:
            png = summary_file(args, benchmark, quantity)
            plan.add(f"{benchmark}  plot of {quantity}", lambda steps, name, b=benchmark, q=quantity, runs=runs,
                     png=png: steps.run(name, _bench() + ["plot"] + runs + ["--benchmark", b, "--quantity", q,
                                                                           "--summary", png], cwd=ROOT))
            plan.results.append(png)


def add_test_data(plan: Plan) -> None:
    add_tools(plan)
    plan.add("the test data (process.py bootstrap)", lambda steps, name: steps.run(
        name, _process("bootstrap", *_run_options(plan.args)), cwd=ROOT, live=False))


def add_tests(plan: Plan) -> None:
    add_setup(plan)
    plan.add("C++ tests", lambda steps, name: steps.run(name, ["build/bin/nistests"], cwd=ROOT,
                                                         note=_last_line))
    plan.add("Python tests", lambda steps, name: steps.run(
        name, _uv() + ["run", "pytest", "src/tests/python/testsuite.py"], cwd=ROOT, live=False))


# ---- the commands

def cmd_clean(args) -> int:
    results = Path(args.results).absolute()
    if results.is_dir():
        shutil.rmtree(results)
        print(f"{results} deleted", file=sys.stderr)
    else:
        print(f"no {results}", file=sys.stderr)
    return 0


COMMANDS = {
    "setup": (add_setup, "get the C++ dependencies, build NIS (CMake) and pynis (uv)"),
    "data": (add_data, "get the decay data, and make the reaction data of each library (hours the first time)"),
    "bench": (add_runs, "run the benchmark for each reaction library (a run is done again only if its data changes)"),
    "compare": (add_compare, "the statistics and the summary plots of the runs (runs bench first)"),
    "all": (add_compare, "data, bench and compare"),
    "test-data": (add_test_data, "the data files that the tests need"),
    "test": (add_tests, "build, then the C++ and the Python tests"),
}


def _add_options(p) -> None:
    p.add_argument("--reactions", nargs="+", default=["jeff4", "tendl2025"], metavar="LIBRARY",
                   help="the reaction libraries: jeff4, tendl<year> (default: jeff4 tendl2025)")
    p.add_argument("--decay", default="jeff4", help="the decay data library (default jeff4)")
    p.add_argument("--benchmark", default="fns", choices=list(BENCHMARKS) + ["all"],
                   help="the benchmark (default fns), or all of them")
    p.add_argument("--yields", default=None, help="the fission yields of fission_decay_heat (default: --decay)")
    p.add_argument("--results", type=Path, default=ROOT / "results", help="the folder of the results")
    p.add_argument("--allow-old", action="store_true",
                   help="use a reaction data file of an older version of the processing as it is")
    p.add_argument("--force", action="store_true", help="do the benchmark runs again, also if they are up to date")
    p.add_argument("--reprocess", action="store_true",
                   help="process all the nuclides of the reaction libraries (--reactions) again (NJOY and PREPRO: "
                        "hours), also if the reaction data files are up to date")
    p.add_argument("--work-dir", type=Path, default=None,
                   help="the folder for the temporary files of the processing (default /dev/shm if there is one)")
    p.add_argument("-j", "--jobs", type=int, default=os.cpu_count() or 1,
                   help="cores (default: the number of cores)")
    p.add_argument("--progress", choices=ui.PROGRESS_MODES, default="auto",
                   help="auto: a live view in a terminal; tty: always; plain: all the output, line by line")


def main(argv: list = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    for name, (_, text) in COMMANDS.items():
        p = commands.add_parser(name, help=text, description=text)
        _add_options(p)
    p = commands.add_parser("clean", help="delete the results (--results)")
    p.add_argument("--results", type=Path, default=ROOT / "results")
    args = parser.parse_args(argv)
    if args.command == "clean":
        return cmd_clean(args)
    args.yields = args.yields or args.decay
    plan = Plan(args)
    COMMANDS[args.command][0](plan)
    title = {"bench": f"bench  {', '.join(_benchmarks(args))}: {' '.join(args.reactions)} + {args.decay}",
             "compare": f"compare  {', '.join(_benchmarks(args))}: {' '.join(args.reactions)} + {args.decay}",
             "all": f"all  {', '.join(_benchmarks(args))}: {' '.join(args.reactions)} + {args.decay}",
             "data": f"data  {' '.join(args.reactions)} + {args.decay}"}.get(args.command, args.command)
    return plan.run(title)


if __name__ == "__main__":
    sys.exit(main())
