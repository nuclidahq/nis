"""
Fast tests of docker/build_image.py (with --dry-run): the image tags and library.json. They need no docker,
no nuclear data and no pynis.
"""

import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
BUILD_IMAGE = ROOT / "docker" / "build_image.py"
MINI = ROOT / "src" / "tests" / "resources" / "mini"

# the tag format of Docker: a name of lowercase parts, and a tag of letters, digits, _ . - (not first), no +
DOCKER_TAG = re.compile(r"[a-z0-9]+(?:(?:[._]|__|-+)[a-z0-9]+)*(?:/[a-z0-9]+(?:(?:[._]|__|-+)[a-z0-9]+)*)*"
                        r":[A-Za-z0-9_][A-Za-z0-9_.-]{0,127}")


class BuildImageTest(unittest.TestCase):

    def dry_run(self, *args):
        """The tag, the library.json and the platform of a dry run (or the error of the script)."""
        with tempfile.TemporaryDirectory() as tmp:
            p = subprocess.run([sys.executable, str(BUILD_IMAGE), "--dry-run", "--data-dir", tmp,
                                "--decay-file", str(MINI / "decay.dec"), *args],
                               capture_output=True, text=True, timeout=60)
        if p.returncode != 0:
            return None, None, p.stderr
        library = json.loads(p.stdout.split("library.json: ", 1)[1].splitlines()[0])
        cmd = p.stdout.strip().splitlines()[-1].split()
        platform = cmd[cmd.index("--platform") + 1] if "--platform" in cmd else None
        return cmd[cmd.index("-t") + 1], library, platform

    def test_default_tags(self):
        reactions = ["--reactions-file", str(MINI / "reactions.reac")]
        for args, tag, label in (
                (["--reactions", "jeff4", "--decay", "jeff4", *reactions], "nis:jeff4-jeff4", "jeff4+jeff4"),
                (["--reactions", "tendl2025", "--decay", "jeff311", *reactions], "nis:tendl2025-jeff311",
                 "tendl2025+jeff311"),
                (["--decay", "jeff311"], "nis:decay-jeff311", "decay-jeff311")):
            got, library, _ = self.dry_run(*args)
            self.assertEqual(got, tag)
            self.assertRegex(got, DOCKER_TAG)
            self.assertNotIn("+", got)
            # the label is not a tag: the same as the labels of the benchmark results
            self.assertEqual(library["label"], label)

    def test_tag_option(self):
        for tag in ("nis:test", "ghcr.io/me/nis:jeff4-jeff4", "localhost:5000/nis:1.0"):
            got, _, _ = self.dry_run("--decay", "jeff311", "--tag", tag)
            self.assertEqual(got, tag)
        for tag in ("nis:jeff4+jeff4", "NIS:x", "nis:", "nis:-x", "nis:a b"):
            got, _, error = self.dry_run("--decay", "jeff311", "--tag", tag)
            self.assertIsNone(got, tag)
            self.assertIn("is not a valid Docker image tag", error)

    def test_bad_library_name(self):
        """A name that makes a bad tag stops before docker build."""
        _, _, error = self.dry_run("--decay", "JEFF+4")
        self.assertIn("is not a valid Docker image tag", error)

    def test_platform(self):
        _, _, platform = self.dry_run("--decay", "jeff311", "--platform", "linux/amd64")
        self.assertEqual(platform, "linux/amd64")


if __name__ == "__main__":
    unittest.main()
