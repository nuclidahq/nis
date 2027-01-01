"""Process many ENDF files at the same time, one nuclide for each worker."""

import collections
import json
import os
import shutil
import sys
import tarfile
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict
from pathlib import Path

from . import ui
from .endf import NEUTRON_SUBLIBRARY, read_material
from .pipeline import STEPS, Result, check_rustjoy, default_work_root, process_file, recipe_threads


class RunView:
    """
    What a run shows on stderr. In a terminal: a live view with a bar for all the nuclides and a line for each
    nuclide that runs (its step and its time), and the failures above it. Else (--progress plain, a file, CI): a
    line for each nuclide that ends. At the end: a summary (the time of the steps, the longest nuclides).
    total: the number of files, or None if it is not known (an archive: then fraction() gives how much is read).
    """

    def __init__(self, title: str, total: int = None, jobs: int = 1, progress: str = "auto", quiet: bool = False,
                 stream=sys.stderr, fraction=None):
        self.title, self.total, self.jobs, self.quiet, self.stream = title, total, jobs, quiet, stream
        self.fraction = fraction
        self.style = ui.Style.for_stream(stream, progress)
        self.live = ui.Live(self.render, stream, enabled=not quiet and ui.use_live(stream, progress))
        self.lock = threading.Lock()
        # name -> [start, step, njoy running]
        self.active = {}
        self.recent = collections.deque(maxlen=3)
        self.done = self.ok = self.skipped = self.failed = 0
        self.clock = ui.Stopwatch()

    def __enter__(self) -> "RunView":
        self.clock = ui.Stopwatch()
        self.live.__enter__()
        return self

    def __exit__(self, *exc) -> None:
        self.live.__exit__(*exc)

    # ---- from the workers

    def step(self, name: str, step: str, njoy: bool) -> None:
        with self.lock:
            job = self.active.setdefault(name, [time.monotonic(), step, njoy])
            job[1], job[2] = step, njoy

    def finished(self, r: Result) -> None:
        with self.lock:
            self.active.pop(r.name, None)
            self.done += 1
            self.skipped += r.skipped
            self.ok += r.ok and not r.skipped
            self.failed += not r.ok
            if not r.skipped:
                self.recent.appendleft(r)
            count = f"[{self.done}/{self.total}]" if self.total else f"[{self.done}]"
        if self.quiet:
            return
        name = r.name or r.source.name
        if not self.live.enabled:
            state = "skip (done)" if r.skipped else ("ok" if r.ok else f"FAILED: {r.error}")
            self.live.print(f"{count} {name:8s} {r.seconds:7.1f} s  {state}")
        elif not r.ok:
            s = self.style
            self.live.print(f" {s.failed()} {s(f'{name:8s}', 'red', 'bold')} {ui.duration(r.seconds):>7s}  "
                            f"{s(r.error, 'red')}")

    # ---- the live view

    def _header(self, s: ui.Style) -> str:
        elapsed = self.clock()
        counts = [s(f"✔ {self.ok}", "green")]
        if self.skipped:
            counts.append(s(f"↷ {self.skipped}", "grey"))
        if self.failed:
            counts.append(s(f"✘ {self.failed}", "red", "bold"))
        if self.total:
            fraction = self.done / self.total
            processed = self.done - self.skipped
            left = self.total - self.done
            eta = ""
            if processed and left:
                eta = s(f"  ~{ui.duration(elapsed / processed * left)} left", "grey")
            where = f"{self.done}/{self.total} {fraction:4.0%}"
        else:
            fraction = self.fraction() if self.fraction else 0.0
            where, eta = f"{self.done} done, {fraction:4.0%} of the archive read", ""
        return (f"{s('[+]', 'blue', 'bold')} {s(self.title, 'bold')}  {ui.bar(fraction, 30, s)}  {where}  "
                f"{'  '.join(counts)}  {s(ui.duration(elapsed), 'cyan')}{eta}")

    def _job(self, s: ui.Style, name: str, start: float, step: str, njoy: bool, frame: str) -> str:
        index = STEPS.index(step) if step in STEPS else 0
        what = step if step == "njoy" or not njoy else f"{step} {s('+ njoy', 'grey')}"
        return (f" {s(frame, 'cyan')} {s(f'{name:9s}', 'bold')} {ui.bar(index / len(STEPS), 12, s, 'blue')}  "
                f"{ui.pad(what, 18)} {ui.duration(time.monotonic() - start):>7s}")

    def render(self) -> list:
        s = self.style
        frame = ui.SPINNER[int(time.monotonic() * 10) % len(ui.SPINNER)]
        with self.lock:
            lines = [self._header(s)]
            jobs = sorted(self.active.items(), key=lambda item: item[1][0])
            room = max(1, shutil.get_terminal_size((100, 30)).lines - 4)
            for name, (start, step, njoy) in jobs[:room]:
                lines.append(self._job(s, name, start, step, njoy, frame))
            if len(jobs) > room:
                lines.append(s(f"   ... and {len(jobs) - room} more", "grey"))
            if self.recent:
                last = " · ".join(f"{r.name} {ui.duration(r.seconds)}" for r in self.recent)
                lines.append(s(f"   last: {last}", "grey"))
        return lines

    # ---- the end

    def summary(self, results: list, elapsed: float) -> None:
        if self.quiet:
            return
        s = self.style
        mark = s.failed() if self.failed else s.ok()
        lines = [f"{mark} {s(self.title, 'bold')}: {len(results)} nuclides in {ui.duration(elapsed)}, "
                 f"{self.jobs} at the same time",
                 summary_line(s, "nuclides", f"{s(f'{self.ok} done', 'green')} · {self.skipped} skipped · "
                                             f"{s(f'{self.failed} failed', 'red') if self.failed else '0 failed'}")]
        steps = collections.Counter()
        for r in results:
            for step, seconds in r.steps.items():
                steps[step.split(" ")[0]] += seconds
        total = sum(steps.values())
        if total:
            lines.append(summary_line(s, "steps", " · ".join(f"{step} {ui.duration(t)} {t / total:.0%}"
                                                             for step, t in steps.most_common(4))))
        longest = sorted((r for r in results if not r.skipped and r.steps), key=lambda r: -r.seconds)[:4]
        if longest:
            lines.append(summary_line(s, "longest", " · ".join(
                f"{r.name} {ui.duration(r.seconds)} ({max(r.steps, key=r.steps.get)})" for r in longest)))
        print("\n".join(lines), file=self.stream, flush=True)


def summary_line(style: ui.Style, label: str, text: str) -> str:
    """A line of the summary at the end of a run: a grey label, then the text."""
    return f"    {style(f'{label:9s}', 'grey')} {text}"


def process_all(files: list, output_dir: Path, jobs: int = None, temperature: float = 293.6,
                work_root: Path = None, keep: bool = False, force: bool = False, quiet: bool = False,
                progress: str = "auto", title: str = None) -> list:
    """
    Process the files with `jobs` workers (default: the number of cores). Each worker runs the steps of one
    nuclide, and almost all the work is in rustjoy (NJOY and PREPRO, which run without the GIL), so threads are
    enough here. The largest files start first, so that no long nuclide is left at the end to run alone.
    progress: auto (a live view in a terminal), tty (always) or plain (a line for each nuclide), see RunView.
    """
    check_unique(files)
    check_rustjoy()
    recipe_threads()  # a bad NISDATA_THREADS stops here, not in each nuclide
    jobs = jobs or os.cpu_count() or 1
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    ordered = sorted(files, key=lambda p: Path(p).stat().st_size, reverse=True)

    results = []
    start = time.perf_counter()
    view = RunView(title or f"Processing {output_dir.name}", len(ordered), jobs, progress, quiet)
    with view, ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(process_file, f, output_dir, temperature, work_root, keep, force, view.step)
                   for f in ordered]
        for future in as_completed(futures):
            r = future.result()
            results.append(r)
            view.finished(r)
    elapsed = time.perf_counter() - start

    write_summary(output_dir / "summary.json", results, elapsed, jobs)
    view.summary(results, elapsed)
    return results


def is_archive(path: Path) -> bool:
    return Path(path).is_file() and tarfile.is_tarfile(path)


# the size of a large ENDF neutron file (bytes)
LARGE_FILE = 50 << 20


def process_archive(archive: Path, output_dir: Path, jobs: int = None, temperature: float = 293.6,
                    work_root: Path = None, keep: bool = False, force: bool = False, quiet: bool = False,
                    only: tuple = (), progress: str = "auto", title: str = None) -> list:
    """
    Process the ENDF neutron files in a tar archive (e.g. TENDL-n.tgz) without unpacking all of it: the archive
    is read one time from start to end, each file is written to a staging folder just before it is processed
    and deleted after. Only a few files (2 for each worker) are out of the archive at one time, so a library
    of 14 GB needs no more disk than its archive and the outputs. `only`: nuclide names, all if empty.
    """
    check_rustjoy()
    recipe_threads()  # a bad NISDATA_THREADS stops here, not in each nuclide
    jobs = jobs or os.cpu_count() or 1
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    work_root = work_root or default_work_root(2 * jobs * LARGE_FILE)
    staging = Path(tempfile.mkdtemp(prefix="nisdata_archive_", dir=work_root))
    slots = threading.BoundedSemaphore(2 * jobs)
    lock = threading.Lock()
    results, seen = [], {}
    size = max(1, Path(archive).stat().st_size)
    read = [0]
    view = RunView(title or f"Processing {Path(archive).name}", None, jobs, progress, quiet,
                   fraction=lambda: read[0] / size)

    def report(r: Result) -> None:
        with lock:
            results.append(r)
        view.finished(r)

    def work(staged: Path, member: str) -> None:
        try:
            r = process_file(staged, output_dir, temperature, work_root, keep, force, view.step)
            r.source = Path(f"{archive}:{member}")
            report(r)
        finally:
            staged.unlink(missing_ok=True)
            slots.release()

    start = time.perf_counter()
    try:
        with view, ThreadPoolExecutor(max_workers=jobs) as pool, open(archive, "rb") as raw, \
                tarfile.open(fileobj=raw, mode="r|*") as tar:
            futures = []
            for member in tar:
                read[0] = raw.tell()
                if not member.isfile():
                    continue
                slots.acquire()
                staged = staging / f"{len(futures)}_{Path(member.name).name}"
                with tar.extractfile(member) as source, open(staged, "wb") as target:
                    shutil.copyfileobj(source, target, length=1 << 20)
                try:
                    material = read_material(staged)
                except (ValueError, OSError):
                    material = None
                if material is None or material.nsub != NEUTRON_SUBLIBRARY or (only and material.name not in only):
                    staged.unlink()
                    slots.release()
                    continue
                if material.name in seen:
                    staged.unlink()
                    slots.release()
                    report(Result(source=Path(f"{archive}:{member.name}"), name=material.name,
                                  error=f"the same nuclide as {seen[material.name]}, not processed"))
                    continue
                seen[material.name] = member.name
                futures.append(pool.submit(work, staged, member.name))
            read[0] = size
            for future in futures:
                future.result()
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    elapsed = time.perf_counter() - start

    write_summary(output_dir / "summary.json", results, elapsed, jobs)
    view.summary(results, elapsed)
    return results


def check_unique(files: list) -> None:
    """Each nuclide only one time: the output file is named after the nuclide."""
    by_name = {}
    for f in files:
        try:
            by_name.setdefault(read_material(f).name, []).append(str(f))
        except (ValueError, OSError):
            # process_file reports it
            pass
    duplicates = {name: paths for name, paths in by_name.items() if len(paths) > 1}
    if duplicates:
        text = "\n".join(f"    {name}: {', '.join(paths)}" for name, paths in sorted(duplicates.items()))
        raise ValueError(f"more than one file for the same nuclide, give only one:\n{text}")


def write_summary(path: Path, results: list, elapsed: float, jobs: int) -> None:
    def entry(r: Result) -> dict:
        d = asdict(r)
        d["source"] = str(r.source)
        d["output"] = str(r.output) if r.output else None
        return d
    failed = [r for r in results if not r.ok]
    summary = {"files": len(results), "processed": sum(r.ok and not r.skipped for r in results),
               "skipped": sum(r.skipped for r in results), "failed": len(failed),
               "jobs": jobs, "seconds": round(elapsed, 1),
               "results": sorted((entry(r) for r in results), key=lambda d: d["name"] or d["source"])}
    Path(path).write_text(json.dumps(summary, indent=1) + "\n")
