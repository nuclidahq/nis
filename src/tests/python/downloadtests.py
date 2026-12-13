"""
Tests of nispy.data.download, without the network: a local web server gives the files.
"""

import hashlib
import os
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import nispy as nis
from nispy._nisdata import libraries

from .processingtests import _fake_endf, _serve


class DownloadDataTests(unittest.TestCase):

    def setUp(self) -> None:
        archive = Path(tempfile.mkdtemp()) / "d.zip"
        with zipfile.ZipFile(archive, "w") as z:
            z.writestr("dec-001_H_003.endf", _fake_endf(1003, 3, nsub=4))
            z.writestr("dec-027_Co_060.endf", _fake_endf(27060, 2725, nsub=4))
        content = archive.read_bytes()
        address, stop = _serve(content)
        self.addCleanup(stop)
        source = libraries.Source(f"{address}/d.zip", "d.zip", hashlib.md5(content).hexdigest())
        self.lib = libraries.Library("test", "Test-1.0", "none", decay=source)
        patch = mock.patch.dict(libraries.LIBRARIES, {"test": self.lib})
        patch.start()
        self.addCleanup(patch.stop)
        self.folder = Path(tempfile.mkdtemp())

    def test_download(self) -> None:
        files = nis.data.download("test", parts=["decay"], folder=self.folder)
        self.assertEqual(files, {"decay": str(self.folder / "test.dec")})
        text = Path(files["decay"]).read_text()
        self.assertTrue(text.startswith("Test-1.0 Radioactive Decay Data"))
        self.assertIn("2725 1451", text)
        # the raw download is removed, only the NIS file stays
        self.assertEqual(sorted(p.name for p in self.folder.iterdir()), ["test.dec"])

    def test_a_file_that_is_there_is_not_made_again(self) -> None:
        path = Path(nis.data.download("test", parts=["decay"], folder=self.folder)["decay"])
        path.write_text("changed")
        nis.data.download("test", parts=["decay"], folder=self.folder)
        self.assertEqual(path.read_text(), "changed")
        nis.data.download("test", parts=["decay"], folder=self.folder, force=True)
        self.assertNotEqual(path.read_text(), "changed")

    def test_the_folder(self) -> None:
        with mock.patch.dict(os.environ, {"NIS_DATA": str(self.folder)}):
            self.assertEqual(nis.data.data_folder(), self.folder)
            files = nis.data.download("test", parts=["decay"])
        self.assertEqual(files["decay"], str(self.folder / "test.dec"))
        with mock.patch.dict(os.environ, {"NIS_DATA": "", "XDG_CACHE_HOME": str(self.folder)}):
            self.assertEqual(nis.data.data_folder(), self.folder / "nis")

    def test_errors(self) -> None:
        with self.assertRaises(ValueError):
            nis.data.download("jeff5", folder=self.folder)
        with self.assertRaises(ValueError):
            nis.data.download("test", parts=["nfy"], folder=self.folder)      # the library has no yields
        with self.assertRaises(ValueError):
            nis.data.download("test", parts=["reactions"], folder=self.folder)

    def test_the_libraries(self) -> None:
        self.assertEqual(nis.data.LIBRARIES["jeff4"], ["decay", "nfy", "sfy"])
        self.assertEqual(nis.data.LIBRARIES["endfbvii1"], ["decay"])

    def test_the_package(self) -> None:
        # the compiled module is in the package, and its parts are where they were
        self.assertTrue(callable(nis.core.decay_mat))
        self.assertEqual(nis.zai.get_from_name("Co60"), 270600)
        self.assertGreater(len(nis.data.ALL_ZAIS()), 1000)

    def test_the_version(self) -> None:
        # the version of the package is the version in .VERSION
        version = (Path(__file__).parents[3] / ".VERSION").read_text().strip()
        self.assertEqual(nis.__version__, version)
