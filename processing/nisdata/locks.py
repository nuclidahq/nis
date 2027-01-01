"""
A lock on a file, so that two processes (or threads) do not write the same files at the same time. The system removes
the lock if the process ends, also after a crash. The file stays: to delete it is not safe, and it is empty.
"""

import errno
import os
import sys
import time
from contextlib import contextmanager
from pathlib import Path


def try_lock(file) -> bool:
    """Lock an open file, until it is closed or the process ends. False if another one has the lock."""
    try:
        if os.name == "nt":
            import msvcrt
            msvcrt.locking(file.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(file, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError as e:
        if e.errno in (errno.EACCES, errno.EAGAIN, errno.EDEADLK):
            return False
        # some network file systems have no locks: continue without it
        print(f"cannot lock {file.name} ({e}): do not use its folder in two processes at the same time",
              file=sys.stderr)
    return True


@contextmanager
def wait_for(path: Path, message: str, pause: float = 0.5):
    """Lock a file, and first wait if another one has the lock. Gives True if it waited (message is then printed)."""
    with open(path, "ab") as file:
        waited = False
        while not try_lock(file):
            if not waited:
                print(message, file=sys.stderr, flush=True)
            waited = True
            time.sleep(pause)
        yield waited
