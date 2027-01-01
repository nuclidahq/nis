"""
Tests of nispy.data.process: a library from your own ENDF files (processing/nisdata/custom.py).

The decay data is from src/tests/resources/mini, and the neutron processing is replaced by a function that writes the
cross sections of the same folder, so these tests need no downloads. The last class runs NJOY and PREPRO for H1, from
a test file of ENDFtk (in dependencies/).
"""

import gzip
import io
import os
import subprocess
import sys
import tarfile
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import numpy as np

import nispy as nis
from nispy._nisdata import custom, endf, pipeline
from nispy._nisdata.pipeline import Result

from .processingtests import PROCESS, _fake_endf
from .testdata import ROOT

MINI = ROOT / "src" / "tests" / "resources" / "mini"
H1 = ROOT / "dependencies" / "ENDFtk" / "python" / "test" / "resources" / "n-001_H_001.endf"


def _tapes(path: Path) -> dict:
    """{nuclide: the text of a tape with only this nuclide} of a tape"""
    title = endf.tpid_line("one nuclide")
    return {material.name: title + body.decode() + endf.tend_line()
            for material, body in custom.split_materials(path.read_bytes())}


def _with_half_life(tape: str, half_life: str) -> str:
    """the decay data of a nuclide with another text (11 characters) for its half-life"""
    lines = tape.splitlines(keepends=True)
    first = next(i for i, line in enumerate(lines) if line[70:75] == " 8457")
    lines[first + 1] = half_life.rjust(11) + lines[first + 1][11:]
    return "".join(lines)


class SplitTests(unittest.TestCase):
    """The materials in a tape, also in tapes that are not correct."""

    def names(self, text: str) -> list:
        return [material.name for material, _ in custom.split_materials(text.encode())]

    def setUp(self) -> None:
        self.fe, self.co = _fake_endf(26056, 2631), _fake_endf(27059, 2725)

    def test_one_tape(self) -> None:
        self.assertEqual(self.names(self.fe), ["Fe56"])
        self.assertEqual(self.names(endf.combine_texts([self.fe, self.co], "two")), ["Fe56", "Co59"])

    def test_joined_with_cat(self) -> None:
        self.assertEqual(self.names(self.fe + self.co), ["Fe56", "Co59"])

    def test_no_first_line_and_no_end_line(self) -> None:
        lines = self.fe.splitlines(keepends=True)
        self.assertEqual(self.names("".join(lines[1:-1])), ["Fe56"])

    def test_windows_line_ends(self) -> None:
        unix = custom.split_materials(self.fe.encode())
        self.assertEqual(custom.split_materials(self.fe.replace("\n", "\r\n").encode()), unix)

    def test_a_file_that_is_not_complete(self) -> None:
        with self.assertRaisesRegex(ValueError, "Co59 has no end line"):
            self.names(self.fe + "".join(self.co.splitlines(keepends=True)[:5]))


class ProcessTestCase(unittest.TestCase):
    """The mini data as files, and a fake neutron processing."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.decay = _tapes(MINI / "decay.dec")
        cls.groups = _tapes(MINI / "reactions.reac")

    def setUp(self) -> None:
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.dir = Path(temporary.name)
        self.processed = []         # the nuclides that the fake NJOY processed, with the temperature
        self.broken = set()         # the nuclides that fail
        for patch in (mock.patch.dict(os.environ, {"NIS_DATA": str(self.dir / "nis")}),
                      mock.patch("nispy._nisdata.custom.process_file", self.fake_process_file),
                      mock.patch("sys.stderr", io.StringIO())):
            patch.start()
            self.addCleanup(patch.stop)

    def fake_process_file(self, source, folder, temperature, force=False, progress=None) -> Result:
        name = endf.read_material(source).name
        self.processed.append((name, temperature))
        if name in self.broken:
            return Result(source, name, error="njoy failed: bad data")
        output = Path(folder) / f"{name}.asc"
        output.write_text(self.groups[name])
        return Result(source, name, output, ok=True)

    def write(self, folder: str, files: dict) -> Path:
        for name, text in files.items():
            path = self.dir / folder / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
        return self.dir / folder

    def neutrons(self, folder: str = "n", nuclides=("Al27", "Co59", "Nb93")) -> Path:
        za = {"Al27": (13027, 1325), "Co59": (27059, 2725), "Nb93": (41093, 4125)}
        return self.write(folder, {f"{name}.endf": _fake_endf(*za[name]) for name in nuclides})

    def decays(self, folder: str = "d") -> Path:
        return self.write(folder, {f"{name}.endf": text for name, text in self.decay.items()})


class ProcessTests(ProcessTestCase):

    def test_a_calculation_gives_the_same_result_as_the_files(self) -> None:
        report = nis.data.process("mine", [self.neutrons(), self.decays()], title="My library")
        self.assertTrue(report.ok, report)
        self.assertEqual(report.nuclides, {"decay": len(self.decay), "reactions": 3})
        mine = nis.Library("mine")
        self.assertEqual(mine.title, "My library")
        files = nis.Library(decay=str(MINI / "decay.dec"), reactions=str(MINI / "reactions.reac"))
        run = {"spectrum": "14 MeV", "flux": 1e12, "time": "1 d", "cooling": ["1 h", "1 d"]}
        co = nis.Material(atoms={"Co59": 1e20})
        expected = nis.irradiate(co, library=files, **run)
        # by its name in a calculation too
        for library in (mine, "mine"):
            result = nis.irradiate(co, library=library, **run)
            np.testing.assert_array_equal(result.activity, expected.activity)
            np.testing.assert_array_equal(result.heat, expected.heat)
        self.assertGreater(expected.activity[0], 0.0)

    def test_the_parts_of_a_library(self) -> None:
        nis.data.process("neutrons", self.neutrons())
        nis.data.process("decay", self.decays())
        mixed = nis.Library(decay="decay", reactions="neutrons")
        self.assertEqual(mixed.title, "decay decay, reactions neutrons")
        self.assertTrue(mixed.has_reactions)
        self.assertEqual(mixed.copy().path("reactions"), mixed.path("reactions"))
        self.assertFalse(nis.Library("decay").has_reactions)
        with self.assertRaisesRegex(ValueError, r"no decay data .*Library\('jeff4', reactions='neutrons'\)"):
            nis.Library("neutrons")
        with self.assertRaisesRegex(ValueError, "decay has no reactions data"):
            nis.Library(decay="decay", reactions="decay")
        with self.assertRaisesRegex(ValueError, "no library 'other'.*neutrons"):
            nis.Library("other")

    def test_the_last_source_is_used(self) -> None:
        changed = _with_half_life(self.decay["Co60"], "1.000000+8")
        update = self.write("update", {"co60.endf": changed})
        nis.data.process("a", [self.decays(), update])
        self.assertEqual(nis.Library("a").nuclide("Co60").half_life, 1e8)
        self.assertEqual(len(nis.Library("a").core_data("decay")), len(self.decay))
        nis.data.process("b", [update, self.decays()])
        self.assertNotEqual(nis.Library("b").nuclide("Co60").half_life, 1e8)
        # a new run with the same name: the data in memory is not the old data
        nis.data.process("a", self.decays())
        self.assertNotEqual(nis.Library("a").nuclide("Co60").half_life, 1e8)

    def test_two_times_in_one_source(self) -> None:
        folder = self.neutrons()
        # the same data two times is not a problem
        self.write("n", {"copy/Co59.endf": _fake_endf(27059, 2725)})
        self.assertEqual(nis.data.process("a", folder).nuclides, {"reactions": 3})
        self.write("n", {"upd/Co59.endf": _fake_endf(27059, 2725).replace(" 1.0 ", " 2.0 ")})
        self.processed.clear()
        with self.assertRaisesRegex(ValueError, "(?s)give them as two sources.*Co59"):
            nis.data.process("b", folder)
        self.assertEqual(self.processed, [])      # it stops at the start

    def test_archives(self) -> None:
        folder = self.neutrons()
        with tarfile.open(self.dir / "n.tar.gz", "w:gz") as tar:
            tar.add(folder / "Al27.endf", "lib/Al27.endf")
            with zipfile.ZipFile(self.dir / "co.zip", "w") as z:      # an archive in an archive
                z.write(folder / "Co59.endf", "Co59.dat")
            tar.add(self.dir / "co.zip", "lib/co.zip")
            readme = self.dir / "README"
            readme.write_text("text\n")
            tar.add(readme, "lib/README")
        (self.dir / "nb.gz").write_bytes(gzip.compress((folder / "Nb93.endf").read_bytes()))
        with zipfile.ZipFile(self.dir / "d.zip", "w") as z:
            for name, text in self.decay.items():
                z.writestr(f"dec/{name}.endf", text)
        report = nis.data.process("a", [self.dir / "n.tar.gz", self.dir / "nb.gz", str(self.dir / "d.zip")])
        self.assertEqual(report.nuclides, {"decay": len(self.decay), "reactions": 3})
        self.assertEqual(len(report.ignored), 1)
        self.assertIn("README", report.ignored[0])
        self.assertIn("1 files that are not ENDF files", str(report))

    def test_only_the_changes_are_processed_again(self) -> None:
        folder = self.neutrons()
        nis.data.process("a", folder, jobs=2)
        self.assertEqual(sorted(name for name, _ in self.processed), ["Al27", "Co59", "Nb93"])
        self.processed.clear()
        nis.data.process("a", folder)
        self.assertEqual(self.processed, [])
        # a correction: only its nuclide
        update = self.write("update", {"x": _fake_endf(27059, 2725).replace(" 1.0 ", " 2.0 ")})
        nis.data.process("a", [folder, update])
        self.assertEqual(self.processed, [("Co59", 293.6)])
        self.processed.clear()
        # another temperature: all
        report = nis.data.process("a", [folder, update], temperature=600)
        self.assertEqual({temperature for _, temperature in self.processed}, {600})
        self.assertEqual(len(self.processed), 3)
        self.assertIn("600 K", str(report))

    def test_only(self) -> None:
        sources = [self.neutrons(), self.decays()]
        report = nis.data.process("a", sources, only=["co-59", "Al27"])
        self.assertEqual(report.nuclides, {"decay": len(self.decay), "reactions": 2})
        self.assertIn("only some of the 3 nuclides", str(report))
        for one in ("Nb93", 410930, np.int64(410930), [np.int64(410930)]):
            self.assertEqual(nis.data.process("b", sources, only=one).nuclides["reactions"], 1)
        with self.assertRaisesRegex(ValueError, "no cross sections of Fe56"):
            nis.data.process("a", sources, only=["Fe56"])
        with self.assertRaisesRegex(ValueError, "only is empty"):
            nis.data.process("a", sources, only=[])
        with self.assertRaisesRegex(ValueError, "not a nuclide name"):
            nis.data.process("a", sources, only=["iron"])

    def test_a_nuclide_that_fails(self) -> None:
        self.broken = {"Co59"}
        folder = self.neutrons()
        report = nis.data.process("a", folder)
        self.assertFalse(report.ok)
        self.assertEqual(report.failed, {"reactions": {"Co59": "njoy failed: bad data"}})
        self.assertEqual(report.nuclides, {"reactions": 2})
        self.assertIn("FAILED, not in the library  Co59 (cross sections): njoy failed: bad data", str(report))
        # the next run tries it again, and only it
        self.broken, self.processed = set(), []
        self.assertTrue(nis.data.process("a", folder).ok)
        self.assertEqual([name for name, _ in self.processed], ["Co59"])

    def test_decay_data_that_nis_cannot_read(self) -> None:
        folder = self.decays()
        self.write("d", {"Co60.endf": _with_half_life(self.decay["Co60"], "no number"),
                         "short.endf": "".join(self.decay["Al28"].splitlines(keepends=True)[:6])})
        (folder / "Al28.endf").unlink()
        report = nis.data.process("a", folder)
        self.assertEqual(list(report.failed["decay"]), ["Co60"])
        self.assertIn("not complete", " ".join(report.failed["files"].values()))
        self.assertEqual(report.nuclides, {"decay": len(self.decay) - 2})
        self.assertEqual(len(nis.Library("a").core_data("decay")), len(self.decay) - 2)

    def test_the_parts_of_an_old_run_are_removed(self) -> None:
        report = nis.data.process("a", [self.neutrons(), self.decays()])
        self.assertTrue(Path(report.files["reactions"]).is_file())
        nis.data.process("a", self.decays())
        self.assertFalse(Path(report.files["reactions"]).exists())
        self.assertFalse(nis.Library("a").has_reactions)

    def test_two_runs_at_the_same_time(self) -> None:
        folder, errors = self.neutrons(), []

        def second_run(source, *args, **options) -> Result:
            # a run with the same name is an error, one with another name is not
            try:
                nis.data.process("a", folder)
            except RuntimeError as e:
                errors.append(str(e))
            nis.data.process("b", self.decays())
            return self.fake_process_file(source, *args, **options)

        with mock.patch("nispy._nisdata.custom.process_file", second_run):
            self.assertTrue(nis.data.process("a", folder, jobs=1).ok)
        self.assertEqual(len(errors), 3)
        self.assertIn("another run makes the library 'a' now", errors[0])
        # the lock ends with the run
        self.assertTrue(nis.data.process("a", folder).ok)

    def test_two_processes_at_the_same_time(self) -> None:
        folder = self.dir / "nis" / "libraries" / "a"
        folder.mkdir(parents=True)
        code = ("import sys; from pathlib import Path; from nispy._nisdata import custom\n"
                "with custom._only_one_run(Path(sys.argv[1])): print('locked', flush=True); sys.stdin.read()")
        with subprocess.Popen([sys.executable, "-c", code, str(folder)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                              text=True) as other:
            self.assertEqual(other.stdout.readline(), "locked\n")
            with self.assertRaisesRegex(RuntimeError, "another run makes the library 'a'"):
                nis.data.process("a", self.decays())
            other.kill()            # a run that stops with no clean-up leaves no lock
            other.wait()
            self.assertTrue(nis.data.process("a", self.decays()).ok)

    def test_a_run_that_stops_continues(self) -> None:
        folder = self.neutrons()

        def stop(source, *args, **options) -> Result:
            if self.processed:
                raise KeyboardInterrupt
            return self.fake_process_file(source, *args, **options)

        with mock.patch("nispy._nisdata.custom.process_file", stop), self.assertRaises(KeyboardInterrupt):
            nis.data.process("a", folder, jobs=1)
        self.assertEqual(nis._data.processed_libraries(), {})
        self.assertEqual(len(self.processed), 1)
        self.assertEqual(nis.data.process("a", folder).nuclides, {"reactions": 3})
        self.assertEqual(sorted(name for name, _ in self.processed), ["Al27", "Co59", "Nb93"])     # each one time

    def test_archives_that_cannot_be_read(self) -> None:
        folder = self.dir / "z"
        folder.mkdir()
        with zipfile.ZipFile(folder / "good.zip", "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("a", self.decay["Co60"])
        good = (folder / "good.zip").read_bytes()
        encrypted, damaged = bytearray(good), bytearray(good)
        encrypted[6] |= 1                                       # the flag of the file, and in the directory
        encrypted[encrypted.find(b"PK\x01\x02") + 8] |= 1
        damaged[31:37] = b"\xff" * 6                            # the start of the compressed data
        packed = bytearray(gzip.compress(self.decay["Co60"].encode()))
        packed[10:16] = b"\xff" * 6
        with tarfile.open(folder / "good.tar.gz", "w:gz") as tar:
            tar.add(folder / "good.zip", "good.zip")
        checksum = bytearray((folder / "good.tar.gz").read_bytes())
        (folder / "good.tar.gz").unlink()
        checksum[-8] ^= 255                                     # all the data is there, but not its checksum
        for name, content in (("encrypted.zip", encrypted), ("damaged.zip", damaged), ("damaged.gz", packed),
                              ("checksum.tar.gz", checksum), ("short.tar.gz", checksum[:-20])):
            path = folder / name
            path.write_bytes(content)
            # its name is in the error, also if the source is its folder
            for source in (path, folder):
                with self.subTest(name, source=source), self.assertRaisesRegex(ValueError, f"cannot read .*{name}: ."):
                    nis.data.process("a", source)
            path.unlink()

    def test_a_source_with_no_endf_files(self) -> None:
        # a login page that was saved as the corrections of the library: the library is not made without them
        page, empty = self.write("upd", {"upd.tar.gz": "<html>"}) / "upd.tar.gz", self.dir / "empty"
        empty.mkdir()
        for source in (page, empty):
            with self.subTest(source), self.assertRaisesRegex(ValueError, f"{source.name} has no ENDF-6 files"):
                nis.data.process("a", [self.decays(), source])
        self.assertEqual(nis._data.processed_libraries(), {})

    def test_linked_folders(self) -> None:
        library = self.write("lib", {"README": "text\n"})
        try:
            (library / "neutrons").symlink_to(self.neutrons(), target_is_directory=True)
            (library / "again").symlink_to(library, target_is_directory=True)       # a loop
            (library / "missing").symlink_to(self.dir / "nothing")
        except OSError as e:
            self.skipTest(f"no links on this system: {e}")
        report = nis.data.process("a", library)
        self.assertEqual(report.nuclides, {"reactions": 3})
        self.assertEqual(sorted(Path(name).name for name in report.ignored), ["README", "missing"])

    def test_a_wrong_isomeric_state(self) -> None:
        folder = self.decays()
        lines = self.decay["Co60"].splitlines(keepends=True)
        lines[2] = lines[2][:33] + f"{99:11d}" + lines[2][44:]
        self.write("d", {"Co60.endf": "".join(lines)})
        report = nis.data.process("a", folder)
        self.assertEqual(report.nuclides, {"decay": len(self.decay) - 1})
        (file, error), = report.failed["files"].items()
        self.assertIn("Co60.endf, MAT=", file)
        self.assertIn("LISO=99", error)

    def test_the_staging_folder(self) -> None:
        # /dev/shm of Docker has 64 MB: with less than two times the needed space, it is not used
        with mock.patch.object(pipeline.Path, "is_dir", return_value=True), \
                mock.patch("os.access", return_value=True), mock.patch("shutil.disk_usage") as usage:
            usage.return_value.free = 64 << 20
            self.assertEqual(pipeline.default_work_root(30 << 20), Path("/dev/shm"))
            self.assertEqual(pipeline.default_work_root(40 << 20), Path(tempfile.gettempdir()))
        with mock.patch("nispy._nisdata.custom.default_work_root", return_value=self.dir) as root:
            nis.data.process("a", self.neutrons(), jobs=1)
        size = max(len(body) for path in (self.dir / "n").iterdir()
                   for _, body in custom.split_materials(path.read_bytes()))
        root.assert_called_once()
        self.assertTrue(size <= root.call_args.args[0] <= 2 * size)

    def test_errors(self) -> None:
        folder = self.neutrons()
        for name in ("jeff4", "JEFF4", "", "a/b", "..", "a b"):
            with self.subTest(name), self.assertRaises(ValueError):
                nis.data.process(name, folder)
        for options in ({"jobs": 0}, {"jobs": 1.5}, {"temperature": 0}, {"temperature": float("nan")}):
            with self.subTest(options), self.assertRaises(ValueError):
                nis.data.process("a", folder, **options)
        with self.assertRaises(FileNotFoundError):
            nis.data.process("a", self.dir / "nothing")
        with self.assertRaises(ValueError):
            nis.data.process("a", [])
        with self.assertRaisesRegex(ValueError, "no ENDF-6"):
            nis.data.process("a", self.write("text", {"a.txt": "text\n"}))
        self.assertEqual(nis._data.processed_libraries(), {})


class JoinedFilesTests(unittest.TestCase):

    def test_files_joined_with_cat_are_an_error(self) -> None:
        folder = Path(tempfile.mkdtemp())
        for name, read in (("decay.dec", nis.core.decay_data_from_file),
                           ("reactions.reac", nis.core.reaction_data_from_file)):
            tapes = list(_tapes(MINI / name).values())
            path = folder / name
            path.write_text(tapes[0] + tapes[1])
            with self.subTest(name), self.assertRaisesRegex(RuntimeError, "more nuclides after its end line"):
                read(str(path))


class CommandTests(ProcessTestCase):

    def test_the_command(self) -> None:
        run = subprocess.run([sys.executable, str(PROCESS), "library", "mine", str(self.decays()), "--data",
                              str(self.dir / "data"), "--title", "Mine"], capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        with mock.patch.dict(os.environ, {"NIS_DATA": str(self.dir / "data")}):
            self.assertEqual(nis.Library("mine").title, "Mine")

    def test_the_names_of_only(self) -> None:
        # the same names as in Python: fe-56 is Fe56
        def run(*only: str) -> str:
            return subprocess.run([sys.executable, str(PROCESS), "library", "mine", str(self.neutrons()), "--data",
                                   str(self.dir / "data"), "--only", *only], capture_output=True, text=True).stderr
        self.assertIn("no cross sections of Am242m, Fe56", run("fe-56", "am242m", "co-59"))
        self.assertIn("'iron' is not a nuclide name", run("iron"))


@unittest.skipUnless(H1.is_file(), "needs the test files of ENDFtk in dependencies/")
class RealProcessingTests(unittest.TestCase):
    """H1 with NJOY and PREPRO, from the installed package."""

    def test_the_cross_sections_of_h1(self) -> None:
        from nispy._nisdata.pipeline import process_file
        folder = Path(tempfile.mkdtemp())
        expected = process_file(H1, folder / "expected")
        self.assertTrue(expected.ok, expected.error)
        with mock.patch.dict(os.environ, {"NIS_DATA": str(folder)}):
            report = nis.data.process("a", H1, jobs=1)
            self.assertTrue(report.ok, report)
            # the same as the processing of the file itself
            self.assertEqual(endf.materials_text(report.files["reactions"]), endf.materials_text(expected.output))
            library = nis.Library(decay=str(MINI / "decay.dec"), reactions="a")
            self.assertAlmostEqual(library.reaction("H1", "n,g").at(0.0253), 0.332, delta=0.01)
