"""
Tests of the data processing (processing/nisdata and processing/process.py).

The fast tests need nothing. The step and pipeline tests need rustjoy (pip install 'rustjoy>=0.5,<0.6') and the
NJOY2016 test files, which 'process.py testfiles' clones (or NISDATA_TEST_ENDF_DIR).
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from .testdata import PROCESSING_DIR, ROOT

from nisdata import decks, endf, levels, mt5
from nisdata import testfiles
from nisdata.pipeline import check_output, check_rustjoy, error_text, process_file, recipe_threads
from nisdata.runner import check_unique, process_all

PROCESS = PROCESSING_DIR / "process.py"


def _have_rustjoy() -> bool:
    try:
        check_rustjoy()
    except FileNotFoundError:
        return False
    return True


def _line(data: str, mat: int, mf: int, mt: int, n: int = 1) -> str:
    return f"{data:66s}{mat:4d}{mf:2d}{mt:3d}{n:5d}\n"


def _fake_endf(za: int, mat: int, liso: int = 0, nsub: int = 10, tpid: str = "a test tape") -> str:
    """The start of an ENDF file: TPID, the first 3 lines of MF1/MT451, a cross section and the end lines."""
    return (
        _line(tpid, 1, 0, 0, 0)
        + _line(f"{za:11.1f} 1.000000+0          0          0          0          0", mat, 1, 451)
        + _line(" 0.000000+0 0.000000+0          0" + f"{liso:11d}" + "          0          6", mat, 1, 451, 2)
        + _line(" 1.000000+0 2.000000+7          0          0" + f"{nsub:11d}" + "          0", mat, 1, 451, 3)
        + _line(" 1.0", mat, 3, 1, 1)
        + _line("", mat, 3, 0, 99999)
        + _line("", mat, 0, 0, 0)
        + _line("", 0, 0, 0, 0)
        + _line("", -1, 0, 0, 0)
    )


class EndfTextTests(unittest.TestCase):
    def setUp(self) -> None:
        self.dir = Path(tempfile.mkdtemp())

    def write(self, name: str, text: str) -> Path:
        path = self.dir / name
        path.write_text(text)
        return path

    def test_numbers(self) -> None:
        self.assertEqual(endf.endf_float(" 2.605600+4"), 26056.0)
        self.assertEqual(endf.endf_float("-1.5-3"), -0.0015)
        self.assertEqual(endf.endf_float("1.0E+2"), 100.0)
        self.assertEqual(endf.endf_float("   "), 0.0)
        self.assertEqual(endf.endf_int("    12"), 12)

    def test_read_material(self) -> None:
        m = endf.read_material(self.write("fe", _fake_endf(26056, 2631)))
        self.assertEqual((m.mat, m.za, m.liso, m.nsub), (2631, 26056, 0, 10))
        self.assertEqual((m.z, m.a, m.zai, m.name), (26, 56, 260560, "Fe56"))
        isomer = endf.read_material(self.write("ag", _fake_endf(47110, 4746, liso=1)))
        self.assertEqual((isomer.name, isomer.zai), ("Ag110m", 471101))
        self.assertEqual(endf.Material(0, 72178, 2, 10).name, "Hf178n")

    def test_not_endf(self) -> None:
        with self.assertRaises(ValueError):
            endf.read_material(self.write("readme.txt", "not an ENDF file\n"))

    def test_find_neutron_files(self) -> None:
        self.write("n-Fe056.tendl", _fake_endf(26056, 2631))
        (self.dir / "sub").mkdir()
        self.write("sub/n-Co059.tendl", _fake_endf(27059, 2725))
        self.write("tsl-HinH2O.endf", _fake_endf(1, 1, nsub=12))
        self.write("README", "text\n")
        names = [p.name for p in endf.find_endf_files(self.dir)]
        self.assertEqual(sorted(names), ["n-Co059.tendl", "n-Fe056.tendl"])

    def test_combine(self) -> None:
        files = [self.write("b", _fake_endf(27059, 2725)), self.write("a", _fake_endf(26056, 2631)),
                 self.write("c", _fake_endf(27058, 2722, liso=1))]
        out = self.dir / "all.reac"
        self.assertEqual(endf.combine(files, out, "My library"), 3)
        lines = out.read_text().splitlines()
        self.assertTrue(lines[0].startswith("My library"))
        self.assertEqual(endf.mat_mf_mt(lines[0]), (1, 0, 0))
        self.assertEqual(endf.mat_mf_mt(lines[-1]), (-1, 0, 0))
        # one TPID and one TEND, the materials ordered by ZA and isomer state
        self.assertEqual(sum(endf.mat_mf_mt(line)[0] == -1 for line in lines), 1)
        mats = [endf.mat_mf_mt(line)[0] for line in lines if endf.mat_mf_mt(line)[1:] == (1, 451)]
        self.assertEqual(sorted(set(mats), key=mats.index), [2631, 2722, 2725])
        # each material ends with its MEND line (MAT 0)
        self.assertEqual(sum(endf.mat_mf_mt(line)[0] == 0 for line in lines), 3)
        self.assertTrue(all(len(line) == 80 for line in lines))

    def test_unique_nuclides(self) -> None:
        a = self.write("a", _fake_endf(26056, 2631))
        b = self.write("b", _fake_endf(26056, 2631, tpid="another library"))
        c = self.write("c", _fake_endf(27059, 2725))
        check_unique([a, c])
        with self.assertRaisesRegex(ValueError, "Fe56"):
            check_unique([a, b, c])


# The UKAEA decks of each PREPRO code (fixed format: the codes read the lines by column). The processing gives the
# same tapes with the rustjoy calls of decks.py: UkaeaDeckTests runs these decks too, and compares.
UKAEA_TOLERANCES = """ 0.00000-00 1.00000-04
 1.00000+00 1.00000-04
 2.00000+00 1.00000-03
 2.00000+08 1.00000-03
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
"""
UKAEA_DECKS = {
    "linear": """          0          0 1.0000d-10          1
{source}
{output}
     0 0  0  999999999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.00000-00 {tolerance}
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
""",
    "recent": """          0 1.00000-10          1          1          1          1
{source}
{output}
          1       9999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
""" + UKAEA_TOLERANCES,
    "sigma1": """          0          0 293.6      1.00000-10          1          0
{source}
{output}
          1       9999
                       (BLANK CARD TERMINATES MAT RANGE REQUESTS)
 0.00000+ 0 1.00000-04
 1.00000+ 0 1.00000-04
 2.00000+ 0 1.00000-03
 2.00000+ 8 1.00000-03
                       (BLANK CARD TERMINATES FILE 3 ERROR LAW)
""",
    # (I6,2X,I3,I6,2X,I3): a line that is not aligned selects nothing, and SIXPAK writes an empty MF9
    "sixpak": """{source}
     1    1  9999  999
""",
    "merger": """{output}
                                                                     0 0
{sources}
END
{requests}
                        (blank line terminate request list)
""",
    "activate": "{source}\n{output}\n",
    "fixup": "10001100110001\n{source}\n{output}\n\n",
    "dictin": "{source}\n{output}\n",
    "groupie": """         0       1102         0          -1 1.00000-03           0   1
{source}
{output}
          1          1         1           1          1
Groupie UKAEA-1102 groups
     1 1  1  999999999
                    (blank line terminate request list)
{bounds}
""",
}
UKAEA_MERGE = {
    "prepro": ["000000 1  100000099999", "000000 1  100000099999"],
    "njoy": ["     1 1  1  999999220", "     1 1222  999999999"],
    "both": ["000000 1  100000099999", "000000 320300000003447"],
    "select": ["     1 1  1  9999 2999", "     1 3  1  9999 3  2", "     1 3  4  9999 3999", "     1 4  1  999999999"],
    "final": ["000000 1  1000000 3999", "000000 8  1000000 8999", "00000010  100000010999", "00000033  100000033999",
              "00000040  100000040999"],
}


def _ukaea(code: str, inputs: dict, output: str = "OUT", **fields) -> bytes:
    """Run a UKAEA deck with rustjoy.prustpro.run_program (the PREPRO program, in memory): the output tape."""
    from rustjoy.njoy import to_text
    from rustjoy.prustpro import run_program
    deck = UKAEA_DECKS[code].format(output=output, **fields)
    files = {f"{code.upper()}.INP": deck.encode()}
    for name, tape in inputs.items():
        # the PREPRO programs read text tapes (NJOY gives a binary tape)
        files[name] = (tape if tape.mode == "text" else to_text(tape)).to_bytes()
    return run_program(code, files)["files"].get(output, b"")


class DeckTests(unittest.TestCase):
    def test_groups(self) -> None:
        bounds = decks.group_bounds()
        self.assertEqual(len(bounds), decks.NGROUPS + 1)
        self.assertEqual((bounds[0], bounds[-1]), (1e-5, 1e9))
        self.assertTrue(all(b < c for b, c in zip(bounds, bounds[1:])))

    @unittest.skipUnless(_have_rustjoy(), "needs rustjoy")
    def test_njoy(self) -> None:
        njoy = decks.njoy(2631, 300.0)
        self.assertEqual([type(s).__name__ for s in njoy],
                         ["Reconstruct", "Broaden", "Unresolved", "Heating", "Heating", "GasProduction"])
        self.assertEqual(njoy.operations[0].label, "pendf for material 2631")
        self.assertEqual((njoy.operations[1].temperatures, njoy.operations[2].temperatures), ([300.0], [300.0]))

    @unittest.skipUnless(_have_rustjoy(), "needs rustjoy")
    def test_prepro_group(self) -> None:
        group = decks.prepro_group()
        self.assertEqual([type(s).__name__ for s in group], ["Fixup", "Dictin", "Groupie"])
        self.assertEqual(len(group.operations[2].group_bounds), decks.NGROUPS + 1)

    @unittest.skipUnless(_have_rustjoy(), "needs rustjoy")
    def test_recipe(self) -> None:
        paths = decks.recipe(2631, 300.0).paths
        # a label for each operation, and the NJOY labels are the operations of the NJOY branch
        self.assertEqual(len(paths), len(decks.LABELS))
        njoy = [label for label, path in zip(decks.LABELS, paths) if path.startswith(decks.NJOY_BRANCH)]
        self.assertEqual(njoy, ["reconr", "broadr", "unresr", "heatr 1", "heatr 2", "gaspr", "merger 1"])
        self.assertEqual(paths[decks.LABELS.index("sixpak")], "branch 1 / branch 2 / Sixpak")
        self.assertEqual(paths[-1], "Groupie")

    def test_merge_requests(self) -> None:
        # the MAT/MF/MT ranges of the UKAEA MERGER decks, (I6,I2,I3,I6,I2,I3): blanks are 0
        def ranges(lines: list) -> list:
            return [tuple(int(line[a:b].strip() or 0) for a, b in ((0, 6), (6, 8), (8, 11), (11, 17), (17, 19),
                                                                    (19, 22))) for line in lines]
        self.assertEqual(decks.MERGE_PREPRO, ranges(UKAEA_MERGE["prepro"]))
        self.assertEqual(decks.MERGE_NJOY, ranges(UKAEA_MERGE["njoy"]))
        self.assertEqual(decks.MERGE_BOTH, ranges(UKAEA_MERGE["both"]))
        self.assertEqual(decks.MERGE_SELECT, ranges(UKAEA_MERGE["select"]))
        self.assertEqual(decks.MERGE_FINAL, ranges(UKAEA_MERGE["final"]))

    def test_sixpak_range(self) -> None:
        # SIXPAK reads the range line with (I6,2X,I3,I6,2X,I3) (FORMAT 60 of sixpak.f): MAT 1-9999, MT 1-999.
        # Without the leading spaces it read MAT 11-9999 and MT 999-999, so it wrote no MF9.
        line = UKAEA_DECKS["sixpak"].splitlines()[1]
        self.assertEqual(line, "     1    1  9999  999")
        fields = [line[a:b] for a, b in ((0, 6), (8, 11), (11, 17), (19, 22))]
        self.assertEqual(tuple(int(f) for f in fields), (1, 1, 9999, 999))
        # the columns that the 2X skip are blank
        self.assertEqual((line[6:8], line[17:19]), ("  ", "  "))


class ErrorTextTests(unittest.TestCase):
    def test_first_error(self) -> None:
        log = "start\n ERROR - At least one Spin-Pair# MUST = 2\n   Check and Correct Data\n more\n"
        self.assertEqual(error_text(log), "ERROR - At least one Spin-Pair# MUST = 2 Check and Correct Data")
        self.assertEqual(error_text("a\nb\nlast line\n"), "last line")
        self.assertEqual(error_text(""), "no output")


class ThreadsTests(unittest.TestCase):
    def test_threads(self) -> None:
        from unittest import mock
        for value, threads in (("", 2), ("1", 1), ("4", 4)):
            with mock.patch.dict(os.environ, NISDATA_THREADS=value):
                self.assertEqual(recipe_threads(), threads)
        for value in ("0", "-1", "x"):
            with mock.patch.dict(os.environ, NISDATA_THREADS=value), self.assertRaises(ValueError):
                recipe_threads()


class RustjoyVersionTests(unittest.TestCase):
    def test_other_version(self) -> None:
        import types
        saved = sys.modules.get("rustjoy")
        sys.modules["rustjoy"] = types.SimpleNamespace(__version__="0.4.0")
        try:
            with self.assertRaisesRegex(FileNotFoundError, "rustjoy 0.4.0 is not a version"):
                check_rustjoy()
            with self.assertRaises(FileNotFoundError):
                process_all([], Path(tempfile.mkdtemp()))
        finally:
            if saved is None:
                del sys.modules["rustjoy"]
            else:
                sys.modules["rustjoy"] = saved


def _test_files_dir() -> Path:
    if os.environ.get("NISDATA_TEST_ENDF_DIR"):
        return Path(os.environ["NISDATA_TEST_ENDF_DIR"])
    return testfiles.default_folder(PROCESSING_DIR / "tools")


def _have_tools() -> bool:
    return _have_rustjoy() and _test_files_dir().is_dir()


# two small files: a TENDL-2023 file and an isomer
TEST_FILES = ("n-018_Ar_37-tendl2023.endf", "n-027_Co_058m1-ENDF8.0.endf")


@unittest.skipUnless(_have_tools() and (_test_files_dir() / "n-028_Ni_063-ENDF8.0.endf").is_file(),
                     "needs rustjoy and the NJOY2016 test files")
class UkaeaDeckTests(unittest.TestCase):
    """Each PREPRO step of the recipe of decks.py gives the same tape as the UKAEA deck, byte for byte."""

    def test_same_as_the_decks(self) -> None:
        from rustjoy import Evaluation
        from rustjoy.njoy import Tape
        # Ar37: a TENDL file; Ni63: it has isomer production in MF6, which SIXPAK writes as MF9
        for name in (TEST_FILES[0], "n-028_Ni_063-ENDF8.0.endf"):
            with self.subTest(name):
                evaluation = Evaluation.from_file(_test_files_dir() / name)
                # the input and the output of each operation of the recipe
                steps = {}

                def hook(event) -> None:
                    if event.phase == "end":
                        steps[decks.LABELS[event.position - 1]] = (event.input, event.output)
                groups = decks.recipe(evaluation.mat).run(evaluation, hooks=[hook], threads=1)
                self.assertEqual(groups.to_bytes(), steps["groupie"][1].to_bytes())

                def same(label: str, inputs: dict, code: str = "", **fields) -> None:
                    fields.setdefault("source", "IN")
                    deck = _ukaea(code or label.split()[0], {k: v.tape for k, v in inputs.items()}, **fields)
                    self.assertEqual(steps[label][1].tape.to_bytes(), deck, f"{name}: {label}")

                def merger(label: str, names: tuple, key: str) -> None:
                    tapes = steps[label][0] if isinstance(steps[label][0], tuple) else (steps[label][0],)
                    inputs = {n: t for n, t in zip(names, tapes) if t is not None}
                    same(label, inputs, sources="\n".join(inputs), requests="\n".join(UKAEA_MERGE[key]))

                same("linear", {"IN": steps["linear"][0]}, tolerance="1.00000-04")
                same("recent", {"IN": steps["recent"][0]})
                same("sigma1", {"IN": steps["sigma1"][0]})
                if name.startswith("n-028"):
                    self.assertIsNotNone(steps["sixpak"][1])
                if steps["sixpak"][1] is not None:
                    mf9 = Tape.from_bytes(_ukaea("sixpak", {"IN": steps["sixpak"][0].tape}, output="ENDFB.MF9",
                                                 source="IN"))
                    self.assertEqual(steps["sixpak"][1].tape.to_bytes(),
                                     _ukaea("linear", {"IN": mf9}, tolerance="1.00000-02", source="IN"), name)
                # MT5: SIXPAK and ACTIVATE made MF10/MT5, so the tape does not change. A tape without it gets it.
                self.assertEqual(steps["mt5"][1].to_bytes(), steps["mt5"][0].to_bytes())
                added = decks.add_mt5(steps["sigma1"][1]).to_bytes().decode()
                self.assertIn((10, 5), {endf.mat_mf_mt(line)[1:] for line in added.splitlines()})
                merger("merger 0", ("SIGMA1", "MF9"), "prepro")
                same("activate", {"IN": steps["activate"][0]})
                merger("merger 1", ("IN",), "njoy")
                merger("merger 2", ("ACTIVATE", "IN"), "both")
                merger("merger 3", ("IN",), "select")
                merger("merger 4", ("IN",), "final")
                same("fixup", {"IN": steps["fixup"][0]})
                same("dictin", {"IN": steps["dictin"][0]})
                same("groupie", {"IN": steps["groupie"][0]}, bounds=decks.GROUPS_FILE.read_text().rstrip("\n"))


@unittest.skipUnless(_have_rustjoy() and _test_files_dir().is_dir(), "needs rustjoy and the NJOY2016 test files")
class NjoyTests(unittest.TestCase):
    """The NJOY step gives the same PENDF tape as the NJOY deck of the UKAEA processing, byte for byte."""

    def test_same_as_the_deck(self) -> None:
        from rustjoy import Evaluation
        from rustjoy import njoy as nj
        for name in TEST_FILES:
            path = _test_files_dir() / name
            evaluation = Evaluation.from_file(path)
            pendf = decks.njoy(evaluation.mat).run(evaluation, threads=1)
            # the deck, one NJOY module at a time (the same tapes as NJOY2016)
            endf, mat, t = nj.Tape.from_file(path), evaluation.mat, decks.DEFAULT_TEMPERATURE
            tape = nj.reconr(endf, mat=mat, err=0.001, label=f"pendf for material {mat}")
            tape = nj.broadr(endf, tape, mat=mat, temperatures=[t], errthn=0.001)
            tape = nj.unresr(endf, tape, mat=mat, temperatures=[t], sigma_zeros=[1e10])
            tape = nj.heatr(endf, tape, mat=mat, partial_kermas=[302, 303, 304, 318, 401, 403, 407], local=True,
                            iprint=2)
            tape = nj.heatr(endf, tape, mat=mat, partial_kermas=[442, 443, 444, 445, 446, 447], local=True, iprint=2)
            tape = nj.gaspr(endf, tape)
            self.assertEqual(pendf.to_bytes(), nj.to_text(tape).to_bytes(), name)


@unittest.skipUnless(_have_tools(), "needs rustjoy and the NJOY2016 test files (processing/process.py testfiles)")
class PipelineTests(unittest.TestCase):
    """Process real ENDF files with rustjoy (NJOY and PREPRO)."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.dir = Path(tempfile.mkdtemp())
        cls.raw = cls.dir / "raw"
        cls.raw.mkdir()
        for name in TEST_FILES:
            (cls.raw / name).symlink_to(_test_files_dir() / name)
        cls.out = cls.dir / "out"
        cls.results = process_all(sorted(cls.raw.iterdir()), cls.out, jobs=2, quiet=True)

    def test_all_done(self) -> None:
        self.assertEqual(sorted((r.name, r.ok) for r in self.results), [("Ar37", True), ("Co58m", True)],
                         [r.error for r in self.results])
        summary = json.loads((self.out / "summary.json").read_text())
        self.assertEqual((summary["files"], summary["processed"], summary["failed"]), (2, 2, 0))

    def test_output(self) -> None:
        for name, za, liso in (("Ar37", 18037, 0), ("Co58m", 27058, 1)):
            path = self.out / f"{name}.asc"
            check_output(path, endf.read_material(path))
            material = endf.read_material(path)
            self.assertEqual((material.za, material.liso), (za, liso))
            sections = {endf.mat_mf_mt(line)[1:] for line in path.read_text().splitlines()}
            # the total, elastic and capture, kerma and damage from NJOY HEATR, gas production from GASPR
            for section in [(3, 1), (3, 2), (3, 102), (3, 301), (3, 444), (3, 203)]:
                self.assertIn(section, sections, f"{name} has no MF{section[0]}/MT{section[1]}")

    def test_isomer_production_from_mf6(self) -> None:
        # Ni63 has its isomer production in MF6 only: SIXPAK makes MF9 of it, and ACTIVATE makes MF10
        out = self.dir / "ni63"
        work = self.dir / "ni63_work"
        work.mkdir()
        result = process_file(_test_files_dir() / "n-028_Ni_063-ENDF8.0.endf", out, work_root=work, keep=True)
        self.assertTrue(result.ok, result.error)
        folder = next(work.iterdir())
        for name, section in (("SIXPAK.OUT", (9, 5)), ("ACTIVATE.OUT", (10, 5))):
            sections = {endf.mat_mf_mt(line)[1:] for line in (folder / name).read_text().splitlines()}
            self.assertIn(section, sections, f"{name} has no MF{section[0]} data")
        sections = {endf.mat_mf_mt(line)[1:] for line in result.output.read_text().splitlines()}
        self.assertIn((10, 5), sections)

    def test_done_nuclides_are_skipped(self) -> None:
        again = process_all(sorted(self.raw.iterdir()), self.out, jobs=2, quiet=True)
        self.assertTrue(all(r.ok and r.skipped for r in again))

    def test_failure_is_reported(self) -> None:
        bad = self.dir / "bad"
        bad.mkdir()
        # the header is good but there is no data
        (bad / "n-bad.endf").write_text(_fake_endf(26056, 2631))
        out = self.dir / "bad_out"
        result = process_file(bad / "n-bad.endf", out)
        self.assertFalse(result.ok)
        self.assertTrue(result.error)
        self.assertTrue((out / "logs" / "Fe56.log").is_file())
        self.assertFalse((out / "Fe56.asc").exists())

    def test_mt5_failure_is_reported(self) -> None:
        from unittest import mock
        out = self.dir / "mt5_out"
        with mock.patch("nisdata.mt5.add_residual_production_text", side_effect=ValueError("bad law")):
            result = process_file(self.raw / TEST_FILES[1], out)
        self.assertEqual((result.ok, result.error), (False, "mt5 failed: ValueError: bad law"))
        self.assertIn("bad law", (out / "logs" / "Co58m.log").read_text())

    def test_from_archive(self) -> None:
        import tarfile
        from nisdata.runner import process_archive
        archive = self.dir / "library.tgz"
        with tarfile.open(archive, "w:gz") as tar:
            for name in TEST_FILES:
                tar.add(_test_files_dir() / name, arcname=f"lib/{name}")
            # not a neutron file, and not an ENDF file: both ignored
            tar.add(_test_files_dir() / "tsl-HinZrH-ENDF8.0.endf", arcname="lib/tsl-HinZrH.endf")
            readme = self.dir / "README"
            readme.write_text("text\n")
            tar.add(readme, arcname="lib/README")
        out = self.dir / "from_archive"
        results = process_archive(archive, out, jobs=2, quiet=True, only=("Ar37",))
        self.assertEqual([(r.name, r.ok) for r in results], [("Ar37", True)], [r.error for r in results])
        self.assertTrue(str(results[0].source).endswith("library.tgz:lib/n-018_Ar_37-tendl2023.endf"))
        # the same output as from the file
        self.assertEqual((out / "Ar37.asc").read_text(), (self.out / "Ar37.asc").read_text())

    def test_combine_and_read_with_nis(self) -> None:
        output = self.dir / "new" / "folder" / "test.reac"    # the folder is made
        run = subprocess.run([sys.executable, str(PROCESS), "combine", str(self.out), "--output", str(output),
                              "--title", "test", "--nis-cache", ""], capture_output=True, text=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        try:
            import nispy
        except ImportError:
            self.skipTest("needs nispy")
        data = nispy.core.reaction_data_from_file(str(output))
        # thermal capture of Ar37 gives Ar38
        index = {zai: i for i, zai in enumerate(nispy.data.ALL_ZAIS())}
        spectrum = nispy.core.Spectrum([0.0252, 0.0254], [1e14])
        mat = nispy.core.reaction_mat(data, spectrum)
        ar37, ar38 = nispy.zai.get_from_name("Ar37"), nispy.zai.get_from_name("Ar38")
        self.assertGreater(mat[index[ar37], index[ar38]], 0.0)


class CommandLineTests(unittest.TestCase):
    def run_process(self, *args) -> subprocess.CompletedProcess:
        return subprocess.run([sys.executable, str(PROCESS), *map(str, args)], capture_output=True, text=True,
                              cwd=ROOT)

    def test_help(self) -> None:
        run = self.run_process("--help")
        self.assertEqual(run.returncode, 0)
        for command in ("bootstrap", "libraries", "decay", "yields", "reactions", "testfiles", "fetch", "run", "combine", "tendl"):
            self.assertIn(command, run.stdout)

    def test_duplicates_are_an_error(self) -> None:
        folder = Path(tempfile.mkdtemp())
        (folder / "a.endf").write_text(_fake_endf(26056, 2631))
        (folder / "b.endf").write_text(_fake_endf(26056, 2631))
        run = self.run_process("run", folder, "--output", folder / "out")
        self.assertEqual(run.returncode, 2)
        self.assertIn("more than one file for the same nuclide", run.stderr)

    def test_combine_needs_files(self) -> None:
        run = self.run_process("combine", tempfile.mkdtemp(), "--output", Path(tempfile.mkdtemp()) / "x.reac")
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("no processed files", run.stderr)


class DownloadTests(unittest.TestCase):
    """fetch.download continues a stopped download with a range request."""

    def test_progress_in_a_log(self) -> None:
        import io
        from nisdata import fetch

        # a small file comes in one part: one line in a log, not the same 100% line twice
        log = io.StringIO()
        progress = fetch.Progress(1000, stream=log)
        progress.add(1000)
        progress.end()
        self.assertEqual(log.getvalue().count("\n"), 1, log.getvalue())
        self.assertIn("100.0%", log.getvalue())
        # a part that is not shown yet is shown at the end
        log = io.StringIO()
        progress = fetch.Progress(1000, stream=log)
        progress.add(500)
        progress.add(500)
        progress.end()
        self.assertEqual(log.getvalue().splitlines()[-1].split()[1], "100.0%", log.getvalue())

    def test_continue_after_a_drop(self) -> None:
        import http.server
        import threading
        from nisdata import fetch

        content = bytes(range(256)) * 4000
        calls = []

        class Handler(http.server.BaseHTTPRequestHandler):
            def do_GET(self):
                start = int(self.headers.get("Range", "bytes=0-")[6:].rstrip("-") or 0)
                calls.append(start)
                self.send_response(206 if start else 200)
                if start:
                    self.send_header("Content-Range", f"bytes {start}-{len(content) - 1}/{len(content)}")
                self.send_header("Content-Length", str(len(content) - start))
                self.end_headers()
                # the first time, stop after a part of the file
                end = len(content) // 3 if len(calls) == 1 else len(content)
                self.wfile.write(content[start:end])

            def log_message(self, *args):
                pass

        server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        threading.Thread(target=server.serve_forever, daemon=True).start()
        self.addCleanup(server.shutdown)
        original_sleep = fetch.time.sleep
        fetch.time.sleep = lambda s: None
        self.addCleanup(setattr, fetch.time, "sleep", original_sleep)

        target = Path(tempfile.mkdtemp()) / "file.tgz"
        fetch.download(f"http://127.0.0.1:{server.server_port}/file.tgz", target, tries=3)
        self.assertEqual(target.read_bytes(), content)
        self.assertEqual(calls, [0, len(content) // 3])
        self.assertFalse(target.with_suffix(".tgz.part").exists())


def _serve(content: bytes, seen_headers: list = None):
    """A local web server that gives the content. Returns its address and a function to stop it."""
    import http.server
    import threading

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            if seen_headers is not None:
                seen_headers.append(dict(self.headers))
            self.send_response(200)
            self.send_header("Content-Length", str(len(content)))
            self.end_headers()
            self.wfile.write(content)

        def log_message(self, *args):
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return f"http://127.0.0.1:{server.server_port}", server.shutdown


class LibraryTests(unittest.TestCase):
    """The downloads of nisdata/libraries.py, without the network."""

    def test_the_list(self) -> None:
        from nisdata import libraries
        self.assertIn("jeff311", libraries.LIBRARIES)
        self.assertEqual(libraries.get("jeff4").parts(), ["decay", "nfy", "sfy", "neutron"])
        for lib in libraries.LIBRARIES.values():
            for part in lib.parts():
                source = getattr(lib, part)
                self.assertRegex(source.md5, "^[0-9a-f]{32}$")
                self.assertTrue(source.url.startswith("https://"))
        with self.assertRaises(ValueError):
            libraries.get("jeff5")

    def test_the_first_line_is_added(self) -> None:
        from nisdata import libraries
        tape = _fake_endf(92235, 9228, nsub=5)
        without = "".join(tape.splitlines(keepends=True)[1:])
        fixed = libraries.fix_tape(without, "JEFF-4.0 yields")
        self.assertTrue(fixed.startswith("JEFF-4.0 yields"))
        self.assertEqual(fixed.splitlines()[1:], without.splitlines())
        # a tape with its first line does not change
        self.assertEqual(libraries.fix_tape(tape, "x"), tape)

    def test_a_list_of_8_items_is_made_12(self) -> None:
        from nisdata import libraries
        head = _line(" 8.400000+4 3.000000+3          0          0          8          0", 128, 8, 457, 8)
        first = _line(" 1.000000+0 0.000000+0 8.420000+1 1.500000+0 0.000000+0 0.000000+0", 128, 8, 457, 9)
        second = _line(" 1.280000-1 2.100000-2", 128, 8, 457, 10)
        # a decay mode list has N2 > 0 and does not change
        modes = _line(" 0.000000+0 0.000000+0          0          0          8          1", 128, 8, 457, 5)
        tape = _fake_endf(2004, 128, nsub=4)
        fixed = libraries.fix_tape(tape + head + first + second, "x").splitlines(keepends=True)
        self.assertEqual(fixed[-3][44:55], "         12")
        self.assertEqual(fixed[-3][:44], head[:44])
        self.assertEqual(fixed[-2], first)
        self.assertEqual(fixed[-1], second[:22] + " 0.000000+0" * 4 + second[66:])
        self.assertEqual(len(fixed[-1]), len(second))
        # the same head with something in the second line after 2 items is an error
        bad = _line(" 1.280000-1 2.100000-2 1.000000+0", 128, 8, 457, 10)
        with self.assertRaises(ValueError):
            libraries.fix_tape(tape + head + first + bad, "x")
        self.assertEqual(libraries.fix_tape(modes, "x"), modes)

    def test_one_tape_from_a_zip(self) -> None:
        import zipfile
        from nisdata import libraries
        folder = Path(tempfile.mkdtemp())
        archive = folder / "decay.zip"
        with zipfile.ZipFile(archive, "w") as z:
            z.writestr("decay/dec-027_Co_060.endf", _fake_endf(27060, 2725, nsub=4))
            z.writestr("decay/dec-001_H_003.endf", _fake_endf(1003, 3, nsub=4))
            z.writestr("decay/CHANGELOG.txt", "not ENDF\n")
            z.writestr("decay/n-026_Fe_056.endf", _fake_endf(26056, 2631, nsub=10))
        tape = libraries.tape_from(archive, libraries.DECAY_SUBLIBRARY, "Decay")
        lines = tape.splitlines()
        self.assertTrue(lines[0].startswith("Decay"))
        mats = [endf.mat_mf_mt(line)[0] for line in lines if line[70:80] == " 1451    1"]
        self.assertEqual(mats, [3, 2725])     # H3 then Co60, and not the neutron file
        self.assertEqual(endf.mat_mf_mt(lines[-1])[0], -1)
        self.assertEqual(sum(1 for line in lines if endf.mat_mf_mt(line)[0] == -1), 1)

    def test_the_md5_is_checked(self) -> None:
        import hashlib
        from nisdata import libraries
        content = b"some data\n" * 1000
        headers = []
        address, stop = _serve(content, headers)
        self.addCleanup(stop)
        folder = Path(tempfile.mkdtemp())

        good = libraries.Source(f"{address}/a.txt", "a.txt", hashlib.md5(content).hexdigest())
        self.assertEqual(libraries.download(good, folder).read_bytes(), content)
        # the data bank refuses the default python name
        self.assertTrue(headers[0]["User-Agent"].startswith("nisdata"))

        bad = libraries.Source(f"{address}/b.txt", "b.txt", "0" * 32)
        with self.assertRaises(ValueError):
            libraries.download(bad, folder)
        self.assertFalse((folder / "b.txt").exists())
        self.assertTrue((folder / "b.txt.bad").exists())

    def test_make_a_decay_file(self) -> None:
        import hashlib
        import zipfile
        from nisdata import libraries
        buffer = Path(tempfile.mkdtemp()) / "d.zip"
        with zipfile.ZipFile(buffer, "w") as z:
            z.writestr("dec-001_H_003.endf", _fake_endf(1003, 3, nsub=4))
        content = buffer.read_bytes()
        address, stop = _serve(content)
        self.addCleanup(stop)
        lib = libraries.Library("test", "Test-1.0", "none",
                                decay=libraries.Source(f"{address}/d.zip", "d.zip", hashlib.md5(content).hexdigest()))
        raw, data = Path(tempfile.mkdtemp()), Path(tempfile.mkdtemp())
        path = libraries.make(lib, "decay", raw, data)
        self.assertEqual(path, data / "test.dec")
        self.assertTrue(path.read_text().startswith("Test-1.0 Radioactive Decay Data"))
        # it is not made again
        path.write_text("changed")
        libraries.make(lib, "decay", raw, data)
        self.assertEqual(path.read_text(), "changed")
        libraries.make(lib, "decay", raw, data, force=True)
        self.assertNotEqual(path.read_text(), "changed")
        with self.assertRaises(ValueError):
            libraries.make(lib, "nfy", raw, data)
        # a git lfs pointer file is made again
        path.write_text("version https://git-lfs.github.com/spec/v1\noid sha256:642e\nsize 67543551\n")
        self.assertFalse(libraries.is_there(path))
        libraries.make(lib, "decay", raw, data)
        self.assertTrue(path.read_text().startswith("Test-1.0"))

    def test_libraries_command(self) -> None:
        run = subprocess.run([sys.executable, str(PROCESS), "libraries"], capture_output=True, text=True, cwd=ROOT)
        self.assertEqual(run.returncode, 0)
        for key in ("jeff311", "jeff4", "endfbvii1", "endfbviii0", "endfbviii1"):
            self.assertIn(key, run.stdout)


def _numbers(values: list) -> list:
    """Lines of 6 ENDF numbers (the MAT, MF, MT are added later)."""
    from nisdata.mt5 import _number
    return ["".join(v if isinstance(v, str) else _number(v) for v in values[k:k + 6])
            for k in range(0, len(values), 6)]


def _tab1(c1, c2, l1, l2, xs: list, ys: list, law: int = 2) -> list:
    head = ["".join([*_numbers([c1, c2]), f"{l1:11d}{l2:11d}{1:11d}{len(xs):11d}"])]
    pairs = []
    for x, y in zip(xs, ys):
        pairs += [x, y]
    return head + [f"{len(xs):11d}{law:11d}"] + _numbers(pairs)


def _section(mat: int, mf: int, mt: int, rows: list) -> str:
    return "".join(_line(r, mat, mf, mt, i + 1) for i, r in enumerate(rows)) + _line("", mat, mf, 0, 99999)


def _material_with_mt5(mat: int = 2525) -> str:
    """Mn55 with MF3/MT5 and MF6/MT5: V52 (LAW=0), Cr54 in its 1st isomer (LAW=1, with angular data) and alpha."""
    head = "".join([*_numbers([25055.0, 54.466]), f"{0:11d}{0:11d}{0:11d}{0:11d}"])
    mf3 = _section(mat, 3, 5, [head] + _tab1(0.0, 0.0, 0, 0, [1e6, 1e7, 2e7], [0.0, 0.2, 0.4]))
    mf6_head = "".join([*_numbers([25055.0, 54.466]), f"{0:11d}{1:11d}{3:11d}{0:11d}"])
    v52 = _tab1(23052.0, 51.0, 0, 0, [1e6, 2e7], [1.0, 1.0])
    # LAW=1: a TAB2 with 1 energy, then a LIST of 3 numbers
    cr54 = _tab1(24054.0, 53.0, 1, 1, [1e6, 1e7, 2e7], [0.5, 0.5, 0.0])
    cr54 += [f"{'':22s}{1:11d}{2:11d}{1:11d}{1:11d}", f"{1:11d}{2:11d}"]
    cr54 += ["".join([*_numbers([0.0, 1e7]), f"{0:11d}{1:11d}{3:11d}{1:11d}"])] + _numbers([1.0, 2.0, 3.0])
    alpha = _tab1(2004.0, 3.97, 0, 0, [1e6, 2e7], [2.0, 2.0])
    mf6 = _section(mat, 6, 5, [mf6_head] + v52 + cr54 + alpha)
    mf10_other = _section(mat, 10, 37, ["".join([*_numbers([25055.0, 54.466]), f"{0:11d}{0:11d}{1:11d}{0:11d}"])]
                          + _tab1(0.0, 0.0, 25052, 0, [1e7, 2e7], [0.1, 0.1]))
    start = "".join(_fake_endf(25055, mat, nsub=10).splitlines(keepends=True)[:4])
    return (start + _line("", mat, 1, 0, 99999) + _line("", mat, 0, 0, 0) + mf3 + _line("", mat, 0, 0, 0)
            + mf6 + _line("", mat, 0, 0, 0) + mf10_other + _line("", mat, 0, 0, 0)
            + _line("", 0, 0, 0, 0) + _line("", -1, 0, 0, 0))


class ResidualProductionTests(unittest.TestCase):
    """The products of MT=5 from MF6 into MF10 (nisdata/mt5.py)."""

    def products(self, text: str) -> dict:
        from nisdata import mt5
        lines = [l for l in text.splitlines(keepends=True) if endf.mat_mf_mt(l)[1:] == (10, 5)]
        reader = mt5._Reader(lines)
        out = {}
        for _ in range(reader.cont()[4]):
            head, x, y, _, _ = reader.tab1()
            out[(head[2], head[3])] = dict(zip(x, y))
        return out

    def test_products(self) -> None:
        from nisdata import mt5
        folder = Path(tempfile.mkdtemp())
        source = folder / "in.endf"
        source.write_text(_material_with_mt5())
        self.assertEqual(mt5.add_residual_production(source, folder / "out.endf"), 3)
        out = (folder / "out.endf").read_text()
        products = self.products(out)
        self.assertEqual(set(products), {(23052, 0), (24054, 1), (2004, 0)})
        # sigma_5 times the yield, on the energies of both
        self.assertAlmostEqual(products[(23052, 0)][1e7], 0.2)
        self.assertAlmostEqual(products[(24054, 1)][1e7], 0.1)
        self.assertAlmostEqual(products[(24054, 1)][2e7], 0.0)
        self.assertEqual(sorted(products[(23052, 0)]), [1e6, 1e7, 2e7])
        self.assertAlmostEqual(products[(2004, 0)][2e7], 0.8)
        # MF10/MT5 is before MF10/MT37, in the same file
        keys = [endf.mat_mf_mt(l) for l in out.splitlines() if len(l) >= 75]
        sections = [k for i, k in enumerate(keys) if k[2] > 0 and (i == 0 or keys[i - 1] != k)]
        self.assertEqual([k for k in sections if k[1] == 10], [(2525, 10, 5), (2525, 10, 37)])
        self.assertEqual(sum(1 for k in keys if k == (2525, 0, 0)), 4)
        # nothing to add a second time
        self.assertEqual(mt5.add_residual_production(folder / "out.endf", folder / "again.endf"), 0)

    def test_a_step_stays_a_step(self) -> None:
        from nisdata import mt5
        # as after SIGMA1: the cross section starts with a step at its threshold (two points at 1e7)
        grid, values = mt5._product([1e7, 1e7, 2e7], [0.0, 0.2, 0.4], [3], [2], [1e-5, 2e7], [1.0, 1.0], [2], [2])
        self.assertEqual(grid, [1e-5, 1e7, 1e7, 2e7])
        self.assertEqual(values, [0.0, 0.0, 0.2, 0.4])
        # a step in the yield, and a histogram (INT=1)
        grid, values = mt5._product([1e6, 2e7], [1.0, 1.0], [2], [2], [1e6, 1e7, 1e7, 2e7], [0.5, 0.5, 1.0, 1.0],
                                    [4], [2])
        self.assertEqual(list(zip(grid, values)), [(1e6, 0.5), (1e7, 0.5), (1e7, 1.0), (2e7, 1.0)])
        self.assertEqual(mt5._value([1e6, 1e7, 2e7], [1.0, 3.0, 3.0], [3], [1], 5e6), 1.0)

    def test_numbers_fit_in_11_characters(self) -> None:
        from nisdata import mt5
        for v in (1.0, 1.18e7, 3.878602e-10, -5.536369e-26, 1.5e-120, -1.0e100, 2.0e-99, 123456789.0):
            text = mt5._number(v)
            self.assertEqual(len(text), 11, text)
            if abs(v) >= 1e-99:
                self.assertAlmostEqual(endf.endf_float(text) / v, 1.0, places=3)
        self.assertEqual(mt5._number(1.5e-120), " 0.000000+0")
        # no negative cross sections
        _, values = mt5._product([1e6, 2e7], [-1e-26, 1.0], [2], [2], [1e6, 2e7], [1.0, 1.0], [2], [2])
        self.assertEqual(values[0], 0.0)

    def test_new_mf10(self) -> None:
        from nisdata import mt5
        text = _material_with_mt5()
        lines = [l for l in text.splitlines(keepends=True) if endf.mat_mf_mt(l)[1] != 10]
        # one FEND line too many is left where MF10 was
        fends = [i for i, l in enumerate(lines) if endf.mat_mf_mt(l) == (2525, 0, 0)]
        del lines[fends[-1]]
        folder = Path(tempfile.mkdtemp())
        (folder / "in.endf").write_text("".join(lines))
        self.assertEqual(mt5.add_residual_production(folder / "in.endf", folder / "out.endf"), 3)
        out = (folder / "out.endf").read_text().splitlines()
        keys = [endf.mat_mf_mt(l) for l in out if len(l) >= 75]
        last10 = max(i for i, k in enumerate(keys) if k[1] == 10)
        self.assertEqual(keys[last10 + 1], (2525, 0, 0))
        self.assertEqual(keys[last10 + 2], (0, 0, 0))

    def test_no_mt5(self) -> None:
        from nisdata import mt5
        folder = Path(tempfile.mkdtemp())
        (folder / "in.endf").write_text(_fake_endf(26056, 2631))
        self.assertEqual(mt5.add_residual_production(folder / "in.endf", folder / "out.endf"), 0)
        self.assertEqual((folder / "out.endf").read_text(), _fake_endf(26056, 2631))


def _groups(sections: dict) -> str:
    """The group cross sections of a nuclide, {MT: (the first group, the values)}, as GROUPIE writes them."""
    bounds, body, index = decks.group_bounds(), [], []
    for mt, (first, values) in sorted(sections.items()):
        points = [x for pair in zip(bounds[first:], [*values, 0.0]) for x in pair]
        rows = [f"{mt5._number(17035.0)}{mt5._number(34.66845)}{0:11d}{0:11d}{0:11d}{0:11d}",
                f"{mt5._number(6.1522e5)}{mt5._number(6.1522e5)}{0:11d}{0:11d}{1:11d}{len(values) + 1:11d}",
                f"{len(values) + 1:11d}{1:11d}", *_numbers(points)]
        body += [f"{row:66s}1725 3{mt:3d}{k:5d}\n" for k, row in enumerate(rows, 1)]
        body.append(f"{'':66s}1725 3  099999\n")
        index.append(f"{'':22s}{3:11d}{mt:11d}{len(rows):11d}{0:11d}1725 1451    1\n")
    return "".join([*index, *body, f"{'':66s}1725 0  0    0\n", f"{'':66s}   0 0  0    0\n"])


def _group_values(text: str, mt: int) -> list:
    """the values of all the groups of a reaction"""
    lines = [line for line in text.splitlines() if line[70:75] == f" 3{mt:3d}"]
    energies, values = levels._table(lines)
    first = min(range(decks.NGROUPS), key=lambda k: abs(decks.group_bounds()[k] - endf.endf_float(energies[0])))
    return [0.0] * first + values[:-1] + [0.0] * (decks.NGROUPS - first - len(values) + 1)


class LevelTests(unittest.TestCase):
    """(n,p) to (n,alpha) are not less than the sum of their levels."""

    N = decks.NGROUPS

    def test_the_resonances_are_only_in_the_levels(self) -> None:
        # as (n,p) of Cl35 in JEFF-4.0: the reaction starts at group 600, the first level has all the groups
        sections = {1: (0, [9.0] * self.N), 103: (600, [3.0] * (self.N - 600)), 600: (0, [0.5] * self.N),
                    601: (700, [0.25] * (self.N - 700))}
        text, changed = levels.complete_reactions(_groups(sections))
        self.assertEqual(changed, [103])
        # the larger value stays: a reaction can have more than its levels
        self.assertEqual(_group_values(text, 103), [0.5] * 600 + [3.0] * (self.N - 600))
        # the other sections do not change, and the index has the new number of lines
        def without(tape: str) -> list:
            return [line for line in tape.splitlines() if line[70:75] != " 3103" and line[33:44] != f"{103:11d}"]
        self.assertEqual(without(text), without(_groups(sections)))
        lines = text.splitlines()
        (index,) = [line for line in lines if line[70:75] == " 1451" and line[33:44] == f"{103:11d}"]
        self.assertEqual(int(index[44:55]), sum(line[70:75] == " 3103" for line in lines))
        # it is correct now
        self.assertEqual(levels.complete_reactions(text), (text, []))

    def test_a_reaction_with_a_threshold(self) -> None:
        # as (n,alpha) of O16 in JEFF-4.0
        sections = {1: (0, [9.0] * self.N), 107: (900, [1.0] * 50), 800: (850, [0.5] * 100)}
        text, changed = levels.complete_reactions(_groups(sections))
        self.assertEqual(changed, [107])
        self.assertEqual(_group_values(text, 107), [0.0] * 850 + [0.5] * 50 + [1.0] * 50 + [0.0] * (self.N - 950))
        lines = [line for line in text.splitlines() if line[70:75] == " 3107"]
        self.assertEqual(int(lines[1][55:66]), 101)     # only the groups that are not zero

    def test_a_correct_file_does_not_change(self) -> None:
        total = {1: (0, [9.0] * self.N)}
        for sections in ({103: (0, [1.0] * self.N), 600: (0, [1.003] * self.N)},    # rounding
                         {107: (0, [1.0] * self.N)},                                # no levels
                         {600: (0, [1.0] * self.N)}, {}):                           # no reaction
            text = _groups({**total, **sections})
            self.assertEqual(levels.complete_reactions(text), (text, []))

    def test_other_groups_are_an_error(self) -> None:
        text = _groups({1: (0, [9.0] * self.N), 103: (0, [1.0] * self.N), 600: (0, [2.0] * self.N)})
        lines = text.splitlines(keepends=True)
        k = next(k for k, line in enumerate(lines) if line[70:75] == " 3600") + 3
        lines[k] = mt5._number(1.01e-5) + lines[k][11:]
        with self.assertRaisesRegex(ValueError, "MT=600 does not have the groups of the total"):
            levels.complete_reactions("".join(lines))


class VersionTests(unittest.TestCase):
    """Reaction data of an older version of the processing is made again."""

    def test_up_to_date(self) -> None:
        sys.path.insert(0, str(PROCESSING_DIR))
        import importlib
        process = importlib.import_module("process")
        folder = Path(tempfile.mkdtemp())
        new, old = folder / "new.reac", folder / "old.reac"
        new.write_text(endf.tpid_line(process._title("JEFF-4.0 Incident Neutron File")) + "x" * 2000)
        old.write_text(endf.tpid_line("JEFF-4.0 Incident Neutron File (1102 groups)") + "x" * 2000)
        self.assertTrue(process._up_to_date(new))
        self.assertFalse(process._up_to_date(old))
        self.assertFalse(process._up_to_date(folder / "none.reac"))

    def test_old_processed_files_are_moved(self) -> None:
        import importlib
        sys.path.insert(0, str(PROCESSING_DIR))
        process = importlib.import_module("process")
        folder = Path(tempfile.mkdtemp())
        (folder / "Fe56.asc").write_text("old")
        process._check_version(folder)
        self.assertFalse((folder / "Fe56.asc").exists())
        self.assertEqual((folder / "version-1" / "Fe56.asc").read_text(), "old")
        self.assertEqual((folder / "VERSION").read_text().strip(), str(process.VERSION))
        # a file of this version stays (a stopped run continues)
        (folder / "Co59.asc").write_text("new")
        process._check_version(folder)
        self.assertTrue((folder / "Co59.asc").exists())

    def test_allow_old(self) -> None:
        import importlib
        sys.path.insert(0, str(PROCESSING_DIR))
        folder = Path(tempfile.mkdtemp())
        old = folder / "tendl2025.reac"
        old.write_text(endf.tpid_line("TENDL-2025 Incident Neutron File (1102 groups)") + "x" * 2000)
        run = subprocess.run([sys.executable, str(PROCESS), "tendl", "--output", old, "--allow-old"],
                             capture_output=True, text=True, cwd=ROOT)
        self.assertEqual(run.returncode, 0)
        self.assertIn("it is used as it is", run.stderr)
        # a file of a bad version is never used
        bad = folder / "bad.reac"
        bad.write_text(endf.tpid_line("TENDL-2025 Incident Neutron File (1102 groups, nisdata 2)") + "x" * 2000)
        process = importlib.import_module("process")
        args = type("Args", (), {"force": False, "allow_old": True})()
        self.assertFalse(process._use_existing(bad, args))
        incomplete = folder / "incomplete.reac"
        incomplete.write_text(endf.tpid_line("TENDL-2025 Incident Neutron File (1102 groups, INCOMPLETE)") + "x" * 2000)
        self.assertFalse(process._use_existing(incomplete, args))
        # a file with a version, but nuclides failed in the last run of its folder (made by an older NIS)
        new = folder / "new.reac"
        new.write_text(endf.tpid_line(process._title("JEFF-4.0 Incident Neutron File")) + "x" * 2000)
        out = folder / "out"
        out.mkdir()
        self.assertTrue(process._use_existing(new, args, out))
        (out / "summary.json").write_text('{"files": 593, "failed": 1}')
        self.assertFalse(process._use_existing(new, args, out))
        self.assertTrue(process._use_existing(old, args))
