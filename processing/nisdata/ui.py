"""
Terminal output: colours, progress bars, and a live view that changes in place (as docker does).

Only the standard library. In a terminal, the live view draws a block of lines at the bottom and draws it again
10 times a second; the lines that must stay (for example a failure) are written above the block. When the output
is not a terminal (a file, a pipe, CI), there is no live view and no colour: the lines are written one after the
other. NO_COLOR (https://no-color.org) stops the colours, and --progress plain stops the live view.
"""

import collections
import os
import re
import shutil
import subprocess
import sys
import threading
import time

PROGRESS_MODES = ("auto", "tty", "plain")
SPINNER = "⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"
_ANSI = re.compile(r"\033\[[0-9;?]*[A-Za-z]")


def is_terminal(stream) -> bool:
    return hasattr(stream, "isatty") and stream.isatty() and os.environ.get("TERM") != "dumb"


def use_live(stream=sys.stderr, mode: str = "auto") -> bool:
    """auto: a live view in a terminal only. tty: always. plain: never."""
    if mode == "plain":
        return False
    return mode == "tty" or is_terminal(stream)


class Style:
    """ANSI colours, or the text as it is if colours are off."""

    CODES = {"bold": "1", "dim": "2", "red": "31", "green": "32", "yellow": "33", "blue": "34", "magenta": "35",
             "cyan": "36", "grey": "90"}

    def __init__(self, enabled: bool):
        self.enabled = enabled

    @classmethod
    def for_stream(cls, stream=sys.stderr, mode: str = "auto") -> "Style":
        if os.environ.get("NO_COLOR"):
            return cls(False)
        return cls(bool(os.environ.get("FORCE_COLOR")) or (mode != "plain" and is_terminal(stream))
                   or mode == "tty")

    def __call__(self, text: str, *names: str) -> str:
        if not self.enabled or not names:
            return text
        return f"\033[{';'.join(self.CODES[n] for n in names)}m{text}\033[0m"

    # the marks of a state
    def ok(self) -> str:
        return self("✔", "green") if self.enabled else "ok"

    def failed(self) -> str:
        return self("✘", "red") if self.enabled else "FAILED"

    def skipped(self) -> str:
        return self("↷", "grey") if self.enabled else "skip"


def visible_length(text: str) -> int:
    return len(_ANSI.sub("", text))


def fit(text: str, width: int) -> str:
    """Cut the text to `width` visible characters (the colour codes are kept and closed)."""
    if visible_length(text) <= width:
        return text
    out, shown, i = [], 0, 0
    while i < len(text) and shown < max(0, width - 1):
        match = _ANSI.match(text, i)
        if match:
            out.append(match.group())
            i = match.end()
            continue
        out.append(text[i])
        shown += 1
        i += 1
    return "".join(out) + "…" + ("\033[0m" if "\033[" in text else "")


def pad(text: str, width: int) -> str:
    return text + " " * max(0, width - visible_length(text))


def duration(seconds: float) -> str:
    """4.2s, 1m42s, 1h03m."""
    if seconds < 60:
        return f"{seconds:.1f}s"
    seconds = int(seconds)
    if seconds < 3600:
        return f"{seconds // 60}m{seconds % 60:02d}s"
    return f"{seconds // 3600}h{seconds % 3600 // 60:02d}m"


def bar(fraction: float, width: int, style: Style, colour: str = "cyan") -> str:
    """A progress bar: ━━━━━━╸━━━━ in a terminal, ######---- else."""
    fraction = min(1.0, max(0.0, fraction))
    if not style.enabled:
        done = int(width * fraction)
        return "#" * done + "-" * (width - done)
    halves = int(round(2 * width * fraction))
    full, half = divmod(halves, 2)
    done = "━" * full + ("╸" if half else "")
    rest = "━" * (width - full - half)
    return style(done, colour) + style(rest, "grey")


class Live:
    """
    A block of lines at the bottom of the terminal, drawn again `rate` times a second from render() (a list of
    lines). print() writes a line above the block, and it stays. Without a terminal, print() only writes the line.
    Use it with `with`. At the end the block is removed, so that the caller can write a summary.
    """

    def __init__(self, render, stream=sys.stderr, enabled: bool = True, rate: float = 10.0):
        self.render, self.stream, self.enabled = render, stream, enabled
        self.interval = 1.0 / rate
        self.height = 0
        self.lock = threading.RLock()
        self.stop_event = threading.Event()
        self.thread = None

    def __enter__(self) -> "Live":
        if self.enabled:
            self.stream.write("\033[?25l")  # no cursor
            self.draw()
            self.thread = threading.Thread(target=self._loop, daemon=True)
            self.thread.start()
        return self

    def __exit__(self, *exc) -> None:
        if self.thread is not None:
            self.stop_event.set()
            self.thread.join()
        if self.enabled:
            with self.lock:
                self._clear()
                self.stream.write("\033[?25h")
                self.stream.flush()

    def _loop(self) -> None:
        while not self.stop_event.wait(self.interval):
            self.draw()

    def _clear(self) -> None:
        if self.height:
            # to the first line of the block, and clear to the end of the screen
            self.stream.write(f"\033[{self.height}F\033[J")
            self.height = 0

    def draw(self) -> None:
        if not self.enabled:
            return
        size = shutil.get_terminal_size((100, 30))
        width = max(20, size.columns - 1)
        try:
            lines = self.render()
        except Exception as e:  # the view must not stop the work
            lines = [f"(display error: {e})"]
        lines = lines[:max(1, size.lines - 1)]
        with self.lock:
            self._clear()
            for line in lines:
                self.stream.write(fit(line, width) + "\033[K\n")
            self.height = len(lines)
            self.stream.flush()

    def print(self, text: str) -> None:
        with self.lock:
            if self.enabled:
                self._clear()
            self.stream.write(text + "\n")
            self.stream.flush()
        if self.enabled:
            self.draw()


class Stopwatch:
    def __init__(self):
        self.start = time.monotonic()

    def __call__(self) -> float:
        return time.monotonic() - self.start


class StepFailed(RuntimeError):
    pass


class Steps:
    """
    Run a list of steps (commands) one after the other, as docker build shows them:

        [+] bench  fns: jeff4+jeff4, tendl2025+jeff4
         ✔ [1/4] build NIS                         3.2s
         ⠹ [2/4] fns  jeff4+jeff4                  1.4s
           │ the last lines of the output of the step
    run(..., live=True): the output of the step is shown in the live view (its last lines), and all of it if the
    step fails. live=False: the step writes to the terminal itself (for a step with its own live view, or its own
    table). Without a terminal, all the output of all the steps is written as it comes.
    """

    TAIL = 6

    def __init__(self, title: str, total: int, progress: str = "auto", stream=sys.stderr):
        self.title, self.total, self.progress, self.stream = title, total, progress, stream
        self.style = Style.for_stream(stream, progress)
        self.terminal = use_live(stream, progress)
        self.index = 0
        self.clock = Stopwatch()
        self.ran = self.skipped = 0
        self.stream.write(f"{self.style('[+]', 'blue', 'bold')} {self.style(title, 'bold')}\n")
        self.stream.flush()

    def _label(self, name: str) -> str:
        width = len(str(self.total))
        return f"[{self.index:{width}d}/{self.total}] {name}"

    def _line(self, mark: str, name: str, seconds: float = None, note: str = "", colour: str = None) -> str:
        s = self.style
        label = pad(s(self._label(name), colour) if colour else self._label(name), 44)
        time_text = f"{duration(seconds):>7s}" if seconds is not None else " " * 7
        line = f" {mark} {label} {s(time_text, 'cyan')}{'  ' + s(note, 'grey') if note else ''}"
        return fit(line, shutil.get_terminal_size((100, 30)).columns - 1) if self.terminal else line

    def note(self, text: str) -> None:
        """A line between the steps."""
        self.stream.write(f"   {self.style(text, 'grey')}\n")
        self.stream.flush()

    def skip(self, name: str, why: str) -> None:
        self.index += 1
        self.skipped += 1
        self.stream.write(self._line(self.style.skipped() if self.style.enabled else "--", name, note=why) + "\n")
        self.stream.flush()

    def run(self, name: str, command: list, cwd=None, live: bool = True, env: dict = None, note=None) -> None:
        """Run the command. note(output): a short text for the line of the step when it ends. StepFailed if it fails."""
        self.index += 1
        self.ran += 1
        s = self.style
        clock = Stopwatch()
        environment = dict(os.environ, **(env or {}))
        if not (live and self.terminal):
            shown = " ".join("python3" if c == sys.executable else str(c) for c in command)
            self.stream.write(f" {s('=>', 'blue', 'bold')} {s(self._label(name), 'bold')}\n"
                              f"    {s('$ ' + shown, 'grey')}\n")
            self.stream.flush()
            code = subprocess.call([str(c) for c in command], cwd=cwd, env=environment)
            self._end(name, code, clock(), [], note)
            return
        tail = collections.deque(maxlen=self.TAIL)
        everything = []

        def render() -> list:
            frame = SPINNER[int(time.monotonic() * 10) % len(SPINNER)]
            lines = [self._line(s(frame, "cyan"), name, clock(), colour="bold")]
            lines += [s(f"   │ {line}", "grey") for line in list(tail)]
            return lines

        with Live(render, self.stream, enabled=True) as view:
            process = subprocess.Popen([str(c) for c in command], cwd=cwd, env=environment,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
            try:
                for raw in process.stdout:
                    for line in _ANSI.sub("", raw.decode(errors="replace")).replace("\r", "\n").split("\n"):
                        if line.strip():
                            tail.append(line.rstrip())
                            everything.append(line.rstrip())
                code = process.wait()
            except BaseException:
                process.kill()
                process.wait()
                raise
        self._end(name, code, clock(), everything, note)

    def _end(self, name: str, code: int, seconds: float, output: list, note) -> None:
        s = self.style
        if code == 0:
            text = note(output) if note else ""
            self.stream.write(self._line(s.ok(), name, seconds, text) + "\n")
            self.stream.flush()
            return
        self.stream.write(self._line(s.failed(), name, seconds, f"exit {code}", colour="red") + "\n")
        for line in output[-40:]:
            self.stream.write(s(f"   │ {line}", "grey") + "\n")
        self.stream.flush()
        raise StepFailed(f"{name} failed (exit {code})")

    def end(self, failed: bool = False, results: list = ()) -> None:
        s = self.style
        mark = s.failed() if failed else s.ok()
        done = f"{self.ran} steps run, {self.skipped} up to date" if self.skipped else f"{self.ran} steps"
        self.stream.write(f"{mark} {s(self.title, 'bold')}: {'stopped' if failed else 'done'} in "
                          f"{duration(self.clock())} ({done})\n")
        for path in results:
            self.stream.write(f"    {s('results  ', 'grey')} {s(str(path), 'cyan')}\n")
        self.stream.flush()
