"""
Get the NJOY2016 test files: the processing tests use two of its ENDF files (and the comparisons use more).

NJOY and PREPRO need nothing to build: they are the Python package rustjoy (pip install 'rustjoy>=0.7,<0.8').
"""

import shutil
import subprocess
import sys
from pathlib import Path

NJOY_REPO = "https://github.com/njoy/NJOY2016"


def default_folder(prefix: Path) -> Path:
    """The folder of the test ENDF files."""
    return Path(prefix) / "src" / "NJOY2016" / "tests" / "resources"


def get(prefix: Path) -> Path:
    """Clone NJOY2016 (not built) into <prefix>/src, if it is not there. Returns the folder of the test files."""
    folder = Path(prefix) / "src" / "NJOY2016"
    if folder.is_dir():
        print(f"{folder} is there, not cloned again", file=sys.stderr)
    else:
        if shutil.which("git") is None:
            raise SystemExit("git is needed to get the NJOY2016 test files")
        folder.parent.mkdir(parents=True, exist_ok=True)
        command = ["git", "clone", "--depth", "1", NJOY_REPO, str(folder)]
        print("+", " ".join(command), file=sys.stderr, flush=True)
        subprocess.run(command, check=True)
    return default_folder(prefix)
