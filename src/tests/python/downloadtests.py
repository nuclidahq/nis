"""
Tests of nispy.data.download, without the network: a local web server gives the files.
"""

import hashlib
import lzma
import os
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import nispy as nis
from nispy._nisdata import libraries

from .processingtests import _fake_endf, _serve


def _serve_files(files: dict):
    """A local web server that gives {name: bytes} at /<name> (404 for other names). Returns its address and a
    function to stop it."""
    import http.server
    import threading

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            content = files.get(self.path.rpartition("/")[2])
            if content is None:
                self.send_error(404)
                return
            self.send_response(200)
            self.send_header("Content-Length", str(len(content)))
            self.end_headers()
            self.wfile.write(content)

        def log_message(self, *args):
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return f"http://127.0.0.1:{server.server_port}", server.shutdown


class DownloadDataTests(unittest.TestCase):
    """source="original": the raw files of the publisher, made into NIS data files."""

    def setUp(self) -> None:
        archive = Path(tempfile.mkdtemp()) / "d.zip"
        with zipfile.ZipFile(archive, "w") as z:
            z.writestr("dec-001_H_003.endf", _fake_endf(1003, 3, nsub=4))
            z.writestr("dec-027_Co_060.endf", _fake_endf(27060, 2725, nsub=4))
        content = archive.read_bytes()
        address, stop = _serve(content)
        self.addCleanup(stop)
        source = libraries.Source(f"{address}/d.zip", "d.zip", hashlib.md5(content).hexdigest())
        self.lib = libraries.Library("test", "Test-1.0", "none", decay=source,
                                     neutron=libraries.Source(f"{address}/n.zip", "n.zip", "0"))
        patch = mock.patch.dict(libraries.LIBRARIES, {"test": self.lib})
        patch.start()
        self.addCleanup(patch.stop)
        self.folder = Path(tempfile.mkdtemp())

    def test_download(self) -> None:
        files = nis.data.download("test", parts=["decay"], folder=self.folder, source="original")
        self.assertEqual(files, {"decay": str(self.folder / "test.dec")})
        text = Path(files["decay"]).read_text()
        self.assertTrue(text.startswith("Test-1.0 Radioactive Decay Data"))
        self.assertIn("2725 1451", text)
        # the raw download is removed, only the NIS file stays
        self.assertEqual(sorted(p.name for p in self.folder.iterdir()), ["test.dec"])

    def test_a_file_that_is_there_is_not_made_again(self) -> None:
        path = Path(nis.data.download("test", parts=["decay"], folder=self.folder, source="original")["decay"])
        path.write_text("changed")
        nis.data.download("test", parts=["decay"], folder=self.folder, source="original")
        self.assertEqual(path.read_text(), "changed")
        nis.data.download("test", parts=["decay"], folder=self.folder, force=True, source="original")
        self.assertNotEqual(path.read_text(), "changed")

    def test_the_folder(self) -> None:
        with mock.patch.dict(os.environ, {"NIS_DATA": str(self.folder)}):
            self.assertEqual(nis.data.data_folder(), self.folder)
            files = nis.data.download("test", parts=["decay"], source="original")
        self.assertEqual(files["decay"], str(self.folder / "test.dec"))
        with mock.patch.dict(os.environ, {"NIS_DATA": "", "XDG_CACHE_HOME": str(self.folder)}):
            self.assertEqual(nis.data.data_folder(), self.folder / "nis")

    def test_errors(self) -> None:
        with self.assertRaises(ValueError):
            nis.data.download("jeff5", folder=self.folder, source="original")
        with self.assertRaises(ValueError):
            nis.data.download("test", parts=["nfy"], folder=self.folder, source="original")  # no yields
        with self.assertRaises(ValueError):
            nis.data.download("test", parts=["reactions"], folder=self.folder, source="original")

    def test_the_libraries(self) -> None:
        self.assertEqual(nis.data.LIBRARIES["jeff4"], ["decay", "nfy", "sfy", "reactions"])
        self.assertEqual(nis.data.LIBRARIES["jeff311"], ["decay", "nfy", "sfy"])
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


class ReleaseDownloadTests(unittest.TestCase):
    """source="release": the NIS data files of the data release (xz files and their SHA-256)."""

    def setUp(self) -> None:
        self.dec, self.reac = b"Test-1.0 Radioactive Decay Data\n", b"Test-1.0 Incident Neutron File\n"
        self.files = {"test.dec.xz": lzma.compress(self.dec), "test.reac.xz": lzma.compress(self.reac)}
        self.files["SHA256SUMS"] = "".join(f"{hashlib.sha256(v).hexdigest()}  {k}\n"
                                           for k, v in self.files.items()).encode()
        address, stop = _serve_files(self.files)
        self.addCleanup(stop)
        lib = libraries.Library("test", "Test-1.0", "none", decay=libraries.Source("", "d.zip", "0"),
                                neutron=libraries.Source("", "n.zip", "0"))
        for patch in (mock.patch.dict(libraries.LIBRARIES, {"test": lib}),
                      mock.patch("nispy._data.RELEASE_URL", address + "/{tag}/{name}")):
            patch.start()
            self.addCleanup(patch.stop)
        self.folder = Path(tempfile.mkdtemp())

    def test_download(self) -> None:
        files = nis.data.download("test", parts=["decay", "reactions"], folder=self.folder)
        self.assertEqual(files, {"decay": str(self.folder / "test.dec"), "reactions": str(self.folder / "test.reac")})
        self.assertEqual(Path(files["decay"]).read_bytes(), self.dec)
        self.assertEqual(Path(files["reactions"]).read_bytes(), self.reac)
        # the xz downloads are removed, only the NIS files stay
        self.assertEqual(sorted(p.name for p in self.folder.iterdir()), ["test.dec", "test.reac"])

    def test_the_default_parts(self) -> None:
        # all the files of the library, the cross sections too
        self.assertEqual(list(nis.data.download("test", folder=self.folder)), ["decay", "reactions"])

    def test_the_default_parts_of_the_original_files(self) -> None:
        # the cross sections need rustjoy, so they are not in the default of source="original"
        with mock.patch("nispy._data._from_original", side_effect=lambda lib, part, target: target) as made:
            files = nis.data.download("test", folder=self.folder, source="original")
        self.assertEqual(list(files), ["decay"])
        self.assertEqual(made.call_count, 1)

    def test_a_bad_download(self) -> None:
        self.files["test.dec.xz"] = lzma.compress(b"changed")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            nis.data.download("test", folder=self.folder)
        self.assertFalse((self.folder / "test.dec").exists())
        self.assertFalse((self.folder / "raw" / "test.dec.xz").exists())

    def test_a_file_that_is_not_in_the_release(self) -> None:
        del self.files["test.reac.xz"]
        self.files["SHA256SUMS"] = b"".join(l for l in self.files["SHA256SUMS"].splitlines(True) if b"reac" not in l)
        with self.assertRaisesRegex(ValueError, "no test.reac.xz"):
            nis.data.download("test", parts=["reactions"], folder=self.folder)

    def test_errors(self) -> None:
        with self.assertRaises(ValueError):
            nis.data.download("test", parts=["reactions"], folder=self.folder, source="original")
        with self.assertRaises(ValueError):
            nis.data.download("test", folder=self.folder, source="web")
