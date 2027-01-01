"""
Tests of nispy.data.download, without the network: a local web server gives the files.
"""

import functools
import gzip
import hashlib
import lzma
import os
import tempfile
import time
import unittest
import urllib.error
import warnings
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

import nispy as nis
from nispy import _data
from nispy._nisdata import libraries, pipeline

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
        self.assertEqual(sorted(p.name for p in self.folder.iterdir()), ["download.lock", "test.dec"])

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
        self.assertEqual(nis.data.LIBRARIES["endfbviii1"], ["reactions"])

    def test_a_library_with_only_cross_sections(self) -> None:
        with self.assertRaisesRegex(ValueError, r"Library\('jeff4', reactions='endfbviii1'\)"):
            nis.Library("endfbviii1")
        self.assertEqual(nis.Library("jeff4", reactions="endfbviii1").title,
                         "decay JEFF-4.0, reactions ENDF/B-VIII.1, yields JEFF-4.0, sf_yields JEFF-4.0")
        with self.assertRaisesRegex(ValueError, "NJOY and PREPRO"):
            nis.data.download("endfbviii1", folder=self.folder, source="original")

    def test_the_package(self) -> None:
        # the compiled module is in the package, and its parts are where they were
        self.assertTrue(callable(nis.core.decay_mat))
        self.assertEqual(nis.zai.get_from_name("Co60"), 270600)
        self.assertGreater(len(nis.data.ALL_ZAIS()), 1000)

    def test_the_version(self) -> None:
        # the version of the package is the version in .VERSION
        version = (Path(__file__).parents[3] / ".VERSION").read_text().strip()
        self.assertEqual(nis.__version__, version)


# the cross sections of the NIS data release data-v1, which have errors
OLD = f"{'JEFF-4.0 Incident Neutron File (1102 groups, nisdata 4)':66s}   1 0  0    0"


class ReleaseDownloadTests(unittest.TestCase):
    """
    source="release": the files of the NIS data release (xz files and their SHA-256), here the decay data, and those of
    nuclidahq/datasets (gz files), here the cross sections.
    """

    def setUp(self) -> None:
        self.dec, self.reac = b"Test-1.0 Radioactive Decay Data\n", b"Test-1.0, 1102 groups, test10-groupwise-v2\n"
        self.files = {"test.dec.xz": lzma.compress(self.dec), "test10-v2.reac.gz": gzip.compress(self.reac)}
        release = _data.Dataset("test10-groupwise-v2", "test10-v2.reac.gz",
                                hashlib.sha256(self.files["test10-v2.reac.gz"]).hexdigest())
        self.files["SHA256SUMS"] = "".join(f"{hashlib.sha256(v).hexdigest()}  {k}\n"
                                           for k, v in self.files.items()).encode()
        address, stop = _serve_files(self.files)
        self.addCleanup(stop)
        lib = libraries.Library("test", "Test-1.0", "none", decay=libraries.Source("", "d.zip", "0"),
                                neutron=libraries.Source("", "n.zip", "0"))
        old = (OLD + "\n").encode()
        for patch in (mock.patch.dict(libraries.LIBRARIES, {"test": lib}),
                      mock.patch.dict(_data.WRONG_FILES, {"test.reac": (len(old), hashlib.sha256(old).hexdigest())}),
                      mock.patch.dict(_data.DATASETS, {"test": {"reactions": release}}),
                      mock.patch("nispy._data.DATASETS_URL", address + "/{tag}/{name}"),
                      mock.patch("nispy._data.RELEASE_URL", address + "/{tag}/{name}")):
            patch.start()
            self.addCleanup(patch.stop)
        self.folder = Path(tempfile.mkdtemp())

    def test_download(self) -> None:
        files = nis.data.download("test", parts=["decay", "reactions"], folder=self.folder)
        self.assertEqual(files, {"decay": str(self.folder / "test.dec"), "reactions": str(self.folder / "test.reac")})
        self.assertEqual(Path(files["decay"]).read_bytes(), self.dec)
        self.assertEqual(Path(files["reactions"]).read_bytes(), self.reac)
        # the packed downloads are removed, only the NIS files stay
        self.assertEqual(sorted(p.name for p in self.folder.iterdir()), ["download.lock", "test.dec", "test.reac"])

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
        self.files["SHA256SUMS"] = b""
        with self.assertRaisesRegex(ValueError, "no test.dec.xz"):
            nis.data.download("test", parts=["decay"], folder=self.folder)

    def test_a_bad_download_of_the_cross_sections(self) -> None:
        self.files["test10-v2.reac.gz"] = gzip.compress(b"changed")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            nis.data.download("test", parts=["reactions"], folder=self.folder)
        self.assertFalse((self.folder / "test.reac").exists())

    def _download_over(self, first_line: str) -> str:
        """the first line of the cross section file after download(), with a file that was there before"""
        path = self.folder / "test.reac"
        path.write_bytes((first_line + "\n").encode())
        self.assertEqual(nis.data.download("test", parts=["reactions"], folder=self.folder), {"reactions": str(path)})
        return path.read_text().splitlines()[0]

    def test_an_old_cross_section_file_is_replaced(self) -> None:
        new = self.reac.decode().strip()
        for old in (OLD, "Test-1.0, 1102 groups, test10-groupwise-v1"):
            with self.subTest(old):
                self.assertEqual(self._download_over(old), new)
        # these files stay: this release, this version of the processing, and a file that is not from NIS
        for current in (new, f"Test-1.0 (1102 groups, nisdata {pipeline.VERSION})", "my own cross sections"):
            with self.subTest(current):
                self.assertEqual(self._download_over(current), current)

    def test_an_old_file_that_the_user_made_stays(self) -> None:
        mine = "JEFF-4.0 Incident Neutron File (1102 groups, nisdata 4), at 600 K"
        with self.assertWarnsRegex(UserWarning, "older version of the NIS processing.*not replaced"):
            self.assertEqual(self._download_over(mine), mine)
        nis.data.download("test", parts=["reactions"], folder=self.folder, force=True)
        self.assertEqual((self.folder / "test.reac").read_bytes(), self.reac)

    def test_an_old_file_stays_if_there_is_no_connection(self) -> None:
        # it does not wait: there is a file to use
        for error in (urllib.error.URLError("no network"), TimeoutError("timed out"), ConnectionResetError("reset")):
            with self.subTest(error), mock.patch("urllib.request.urlopen", side_effect=error) as opened, \
                    mock.patch("time.sleep") as sleep:
                with self.assertWarnsRegex(UserWarning, "older release, which can have errors"):
                    self.assertEqual(self._download_over(OLD), OLD)
                self.assertEqual(opened.call_count, 1)
                self.assertLessEqual(opened.call_args.kwargs["timeout"], 15)
                sleep.assert_not_called()

    def test_an_old_file_stays_if_the_download_is_bad(self) -> None:
        for content in (b"<html>Log in to the network</html>", None):
            with self.subTest(content):
                self.files["test10-v2.reac.gz"] = content       # None: 404
                with self.assertWarnsRegex(UserWarning, "older release, which can have errors"):
                    self.assertEqual(self._download_over(OLD), OLD)
        self.assertEqual(sorted(p.name for p in self.folder.iterdir()), ["download.lock", "test.reac"])

    def _download_in_threads(self, slow) -> tuple:
        """download the cross sections 3 times at the same time: (the number of downloads, the warnings)"""
        calls = []

        def packed(*args, **options):
            calls.append(args)
            time.sleep(1)           # the others start in this time
            return slow(*args, **options)

        download = functools.partial(nis.data.download, "test", parts=["reactions"], folder=self.folder)
        with mock.patch("nispy._data._download_packed", packed), warnings.catch_warnings(record=True) as caught, \
                ThreadPoolExecutor(3) as pool:
            warnings.simplefilter("always")
            for future in [pool.submit(download) for _ in range(3)]:
                self.assertEqual(future.result(), {"reactions": str(self.folder / "test.reac")})
        return len(calls), [str(w.message) for w in caught if w.category is UserWarning]

    def test_downloads_at_the_same_time(self) -> None:
        # one downloads, and the others wait for its file: a new file, and the replacement of an old file
        path, original = self.folder / "test.reac", _data._download_packed
        self.assertEqual(self._download_in_threads(original), (1, []))
        self.assertEqual(path.read_bytes(), self.reac)
        path.write_bytes((OLD + "\n").encode())
        self.assertEqual(self._download_in_threads(original), (1, []))
        self.assertEqual(path.read_bytes(), self.reac)

    def test_downloads_at_the_same_time_with_no_connection(self) -> None:
        path = self.folder / "test.reac"
        path.write_bytes((OLD + "\n").encode())
        calls, messages = self._download_in_threads(mock.Mock(side_effect=urllib.error.URLError("no network")))
        self.assertEqual(calls, 1)          # not one after the other
        self.assertEqual(len(messages), 3)
        self.assertEqual(path.read_text(), OLD + "\n")

    def test_the_cache_of_an_old_file(self) -> None:
        (self.folder / "test.nisreac").write_text("cache")
        with self.assertWarnsRegex(UserWarning, "test.nisreac was made from the old test.reac: make it again"):
            self._download_over(OLD)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            nis.data.download("test", parts=["reactions"], folder=self.folder)

    def test_the_decay_data_of_a_dataset(self) -> None:
        dec = b"Test-1.0, radioactive decay data, test10-decay-v1\n"
        self.files["test10-decay-v1.dec.gz"] = packed = gzip.compress(dec)
        dataset = _data.Dataset("test10-decay-v1", "test10-decay-v1.dec.gz", hashlib.sha256(packed).hexdigest())
        path = self.folder / "test.dec"
        with mock.patch.dict(_data.DATASETS, {"test": {"decay": dataset}}):
            nis.data.download("test", parts=["decay"], folder=self.folder)
            self.assertEqual(path.read_bytes(), dec)
            # the decay data of the NIS data release has the same values, so it is not downloaded again
            path.write_bytes(self.dec)
            nis.data.download("test", parts=["decay"], folder=self.folder)
            self.assertEqual(path.read_bytes(), self.dec)

    def test_the_datasets(self) -> None:
        for key, parts in _data.DATASETS.items():
            if key == "test":
                continue
            # all the parts of the library are there
            self.assertEqual(list(parts), nis.data.LIBRARIES[key])
            for part, dataset in parts.items():
                self.assertRegex(dataset.sha256, "^[0-9a-f]{64}$")
                kind = "groupwise" if part == "reactions" else part
                self.assertRegex(dataset.tag, rf"^\w+-{kind}-v\d+$")
                version = dataset.tag.rpartition("-")[2]
                self.assertTrue(dataset.name.endswith(f"-{version}.{_data._SUFFIX[part]}.gz"), dataset.name)
        # the cross sections are not on the NIS data release
        self.assertEqual({key for key, parts in nis.data.LIBRARIES.items() if "reactions" in parts},
                         {key for key, parts in _data.DATASETS.items() if "reactions" in parts} - {"test"})

    def test_errors(self) -> None:
        with self.assertRaises(ValueError):
            nis.data.download("test", parts=["reactions"], folder=self.folder, source="original")
        with self.assertRaises(ValueError):
            nis.data.download("test", folder=self.folder, source="web")
