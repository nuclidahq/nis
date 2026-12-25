"""
Tests of the simple API: nis.Material, nis.spectrum, nis.irradiate, nis.compare and nis.Library.

Most tests use the small data in src/tests/resources/mini (Al27, Co59, Nb93), so they run in CI. The tests with
the JEFF-4.0 data run only if it is downloaded (nis.data.download("jeff4"), or set NIS_DATA to its folder).
"""

import math
import unittest

import numpy as np

import nispy as nis
from nispy._materials import isotope_masses, natural_abundances
from nispy._units import electronvolts, format_time, grams, seconds

from .testdata import ROOT, has_data

MINI_DIR = ROOT / "src" / "tests" / "resources" / "mini"
AVOGADRO = 6.02214076e23


def mini_library():
    return nis.Library(decay=str(MINI_DIR / "decay.dec"), reactions=str(MINI_DIR / "reactions.reac"), title="mini")


def has_jeff4():
    folder = nis.data.data_folder()
    return all(has_data(folder / f"jeff4.{ext}") for ext in ("dec", "reac", "nfy", "sfy"))


class UnitsTest(unittest.TestCase):

    def test_times(self):
        self.assertEqual(seconds(5), 5.0)
        self.assertEqual(seconds("1 h"), 3600.0)
        self.assertEqual(seconds("2d"), 172800.0)
        self.assertEqual(seconds("1 y"), 365.25*86400)
        self.assertEqual(seconds("1.5e3 s"), 1500.0)
        self.assertAlmostEqual(seconds("10 µs"), 1e-5)
        for bad in ("-1 s", "1 parsec", "h", float("nan")):
            with self.assertRaises(ValueError):
                seconds(bad)
        # the units are not case sensitive, and a number as a text is in seconds
        self.assertEqual(seconds("1 H"), 3600.0)
        self.assertEqual(seconds("1 Y"), seconds("1 y"))
        self.assertEqual(seconds("3600"), 3600.0)
        self.assertEqual(grams("1 KG"), 1000.0)
        with self.assertRaises(ValueError):
            seconds(True)
        self.assertEqual(electronvolts("14 MeV"), 14e6)
        self.assertEqual(electronvolts("2.5 keV"), 2500.0)
        self.assertEqual(electronvolts(0.0253), 0.0253)
        with self.assertRaises(ValueError):
            electronvolts("fast")

    def test_masses(self):
        self.assertEqual(grams("1 kg"), 1000.0)
        self.assertEqual(grams("5 mg"), 5e-3)
        self.assertEqual(grams(2), 2.0)
        with self.assertRaises(ValueError):
            grams("1 lb")

    def test_format_time(self):
        self.assertEqual(format_time(3600), "1 h")
        self.assertEqual(format_time(float("inf")), "stable")


class MaterialTest(unittest.TestCase):

    def test_the_abundances_sum_to_one(self):
        for element, isotopes in natural_abundances().items():
            self.assertAlmostEqual(sum(isotopes.values()), 1.0, delta=1e-5, msg=element)     # 6 digits
            for nuclide in isotopes:
                self.assertIn(nuclide, isotope_masses())

    def test_natural_tantalum_has_the_isomer(self):
        # natural Ta180 is Ta180m (half-life above 1e15 y), not the ground state (8 h)
        ta = nis.Material("Ta", mass="1 g")
        self.assertEqual(sorted(ta.atoms), ["Ta180m", "Ta181"])

    def test_no_cooling(self):
        result = nis.irradiate(nis.Material(atoms={"Co59": 1e20}), "thermal", 1e10, "1 d", cooling=None)
        self.assertEqual(result.labels, ["end of irradiation"])

    def test_natural_lithium_and_uranium(self):
        # lithium: the NIST value, not the center of the CIAAW range (0.0485); uranium: CIAAW
        self.assertAlmostEqual(natural_abundances()["Li"]["Li6"], 0.0759)
        self.assertAlmostEqual(natural_abundances()["U"]["U235"], 0.007204)
        self.assertEqual(sorted(nis.Material("U", mass="1 g").atoms), ["U234", "U235", "U238"])

    def test_a_zai_in_a_composition(self):
        self.assertEqual(list(nis.Material({270590: 1}, mass="1 g").atoms), ["Co59"])

    def test_natural_tungsten(self):
        w = nis.Material("W", mass="1 kg")
        molar = sum(f*isotope_masses()[n] for n, f in natural_abundances()["W"].items())
        self.assertAlmostEqual(molar, 183.84, places=2)
        self.assertAlmostEqual(sum(w.atoms.values()), 1000/molar*AVOGADRO, delta=1e15)
        self.assertAlmostEqual(w.atoms["W184"]/sum(w.atoms.values()), natural_abundances()["W"]["W184"])
        self.assertAlmostEqual(w.mass, 1000.0)

    def test_mass_fractions(self):
        m = nis.Material({"Co59": 1, "Al27": 3}, mass="4 g")
        self.assertAlmostEqual(m.atoms["Co59"]*isotope_masses()["Co59"]/AVOGADRO, 1.0)
        self.assertAlmostEqual(m.atoms["Al27"]*isotope_masses()["Al27"]/AVOGADRO, 3.0)

    def test_atom_fractions(self):
        m = nis.Material({"Li6": 0.9, "Li7": 0.1}, mass="10 g", fractions="atom")
        self.assertAlmostEqual(m.atoms["Li6"]/m.atoms["Li7"], 9.0)
        mass = sum(n*isotope_masses()[k] for k, n in m.atoms.items())/AVOGADRO
        self.assertAlmostEqual(mass, 10.0)

    def test_atoms(self):
        m = nis.Material(atoms={"co59": 1e20})
        self.assertEqual(m.atoms, {"Co59": 1e20})

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            nis.Material("W")
        with self.assertRaises(ValueError):
            nis.Material("Xx", mass="1 g")
        with self.assertRaises(ValueError):
            nis.Material({"W": -1}, mass="1 g")
        with self.assertRaises(ValueError):
            nis.Material(atoms={"Co60": -1e20})
        with self.assertRaises(ValueError) as error:
            nis.Material("Tc", mass="1 g")              # no natural isotopes
        self.assertIn("no natural isotopes", str(error.exception))
        self.assertIn("Tc99", str(error.exception))
        with self.assertRaises(ValueError):
            nis.Material(atoms={})
        self.assertEqual(nis.Material("fe", mass="1 g").name, "Fe")
        self.assertEqual(nis.Material({"fe": 1, "w184": 1}, mass="1 g").name, "Fe, W184")


class SpectrumTest(unittest.TestCase):

    def test_bad_groups(self):
        for bounds, values in (([1, 2, 3], [1.0]), ([1, 2, 3], [1.0, -1.0]), ([3, 2, 1], [1.0, 1.0]),
                               ([1, 2], [0.0]), ([-1, 2], [1.0])):
            with self.assertRaises(ValueError):
                nis.spectrum(bounds, values)
        self.assertEqual(list(nis.spectrum(14e6).x), list(nis.spectrum("14 MeV").x))

    def test_one_energy(self):
        s = nis.spectrum("14 MeV")
        self.assertEqual(len(s.y), 1)
        self.assertAlmostEqual(math.sqrt(s.x[0]*s.x[1]), 14e6, delta=1e3)
        self.assertAlmostEqual(math.sqrt(nis.spectrum("dt").x[0]*nis.spectrum("dt").x[1]), 14.1e6, delta=1e3)

    def test_shapes(self):
        for kind in ("thermal", "fission"):
            s = nis.spectrum(kind)
            self.assertAlmostEqual(sum(s.y), 1.0)
            self.assertEqual(len(s.x), len(s.y) + 1)
        thermal, fission = nis.spectrum("thermal"), nis.spectrum("fission")
        peak = lambda s: s.x[int(np.argmax(np.asarray(s.y)/np.diff(np.log(s.x))))]
        self.assertLess(peak(thermal), 0.1)
        self.assertGreater(peak(fission), 1e5)

    def test_groups(self):
        s = nis.spectrum([1.0, 10.0, 100.0], [1.0, 2.0])
        self.assertEqual(list(s.y), [1.0, 2.0])
        with self.assertRaises(ValueError):
            nis.spectrum("very fast")


class NamesTest(unittest.TestCase):

    def test_nuclide_names(self):
        from nispy._names import mt_of, zai_of
        self.assertEqual(zai_of("Co60"), 270600)
        self.assertEqual(zai_of("co-60"), 270600)
        self.assertEqual(zai_of("U 238"), 922380)
        self.assertEqual(zai_of("Am242m"), 952421)
        self.assertEqual(zai_of(270600), 270600)
        for bad in ("Xx99", "Co", "Co600", "Co60z"):
            with self.assertRaises(ValueError):
                zai_of(bad)
        self.assertEqual(mt_of("n,g"), 102)
        self.assertEqual(mt_of("(n,gamma)"), 102)
        self.assertEqual(mt_of("n, 2n"), 16)
        self.assertEqual(mt_of(103), 103)
        with self.assertRaises(ValueError):
            mt_of("n,banana")


class LibraryTest(unittest.TestCase):

    def test_bad_library(self):
        with self.assertRaises(ValueError):
            nis.Library("jeff99")
        with self.assertRaises(ValueError):
            nis.Library(decay="jeff311", reactions="jeff311")     # jeff311 has no cross sections
        with self.assertRaises(FileNotFoundError):
            nis.Library(decay="no/such/file.dec").path("decay")

    def test_nuclide(self):
        lib = mini_library()
        co60 = lib.nuclide("Co60")
        self.assertAlmostEqual(co60.half_life/(365.25*86400), 5.27, places=2)
        self.assertAlmostEqual(co60.decay_constant, math.log(2)/co60.half_life, delta=1e-15)
        self.assertEqual([(b.mode, b.daughter) for b in co60.modes], [("β-", "Ni60")])
        self.assertTrue(lib.nuclide("Co59").stable)
        self.assertEqual(lib.nuclide("Co59").half_life, float("inf"))
        self.assertIn("Co60: half-life", repr(co60))

    def test_decay_chain(self):
        chain = mini_library().decay_chain("Co60")
        self.assertEqual(chain.nuclides, ["Co60", "Ni60"])
        self.assertEqual(len(chain.links), 1)
        self.assertIn("Ni60", chain)
        self.assertIn("└── β- 100 % -> Ni60", repr(chain))
        self.assertEqual(mini_library().nuclide("Co60").decay_chain(max_depth=0).nuclides, ["Co60"])

    def test_reactions(self):
        lib = mini_library()
        names = [r.name for r in lib.reactions("Co59")]
        self.assertIn("Co59(n,g)", names)
        ng = lib.reaction("Co59", "n,g")
        self.assertIn("Co60", ng.products)
        self.assertGreater(ng.at(0.0253), 10.0)                 # 37 b at thermal energy
        self.assertAlmostEqual(ng.average("thermal"), ng.average(nis.spectrum("thermal")))
        with self.assertRaises(ValueError):
            lib.reaction("Co59", "n,f")

    def test_the_states_are_as_nis_uses_them(self):
        """the rate of each product from Reaction is the rate in an irradiation"""
        lib = mini_library()
        ng = lib.reaction("Nb93", "n,g")
        self.assertEqual(ng.products, ["Nb94", "Nb94m"])
        branching = ng.branching("thermal")
        self.assertAlmostEqual(sum(branching.values()), 1.0)
        parts = [lib.reaction("Nb93", "n,g", state=s).average("thermal") for s in ng.states]
        self.assertAlmostEqual(sum(parts), ng.average("thermal"), places=9)
        n0, flux = 1e20, 1e6
        atoms = nis.irradiate(nis.Material(atoms={"Nb93": n0}), spectrum="thermal", flux=flux, time=1e-3,
                              library=lib)[0].atoms
        for product, part in zip(ng.products, parts):
            self.assertAlmostEqual(atoms[product]/(n0*flux*1e-3*1e-24)/part, 1.0, places=4)
        with self.assertRaises(ValueError):
            lib.reaction("Nb93", "n,g", state=5)

    def test_names_and_exports(self):
        lib = mini_library()
        # the same nuclide or reaction of the same library is equal, whatever its name
        self.assertEqual(lib.nuclide("Co60"), lib.nuclide("co-60"))
        self.assertNotEqual(lib.nuclide("Co60"), lib.copy().nuclide("Co60"))
        self.assertEqual(lib.reaction("Co59", "n,g"), lib.reaction("Co59", 102))
        self.assertEqual(len({lib.reaction("Co59", "n,g"), lib.reaction("Co59", 102)}), 1)
        self.assertNotEqual(lib.reaction("Nb93", "n,g"), lib.reaction("Nb93", "n,g", state=1))
        # an energy can be a text, the same as for a spectrum
        ng = lib.reaction("Co59", "n,g")
        self.assertEqual(ng.at("0.0253 eV"), ng.at(0.0253))
        with self.assertRaises(ValueError):
            ng.at("thermal")
        for name in ("Snapshot", "Comparison", "ComparisonTable", "Table", "Nuclide", "Reaction", "DecayChain"):
            self.assertIn(name, nis.__all__)
        self.assertIsInstance(lib.reaction("Co59", "n,g"), nis.Reaction)
        self.assertIsInstance(lib.nuclide("Co60"), nis.Nuclide)
        self.assertIsInstance(lib.decay_chain("Co60"), nis.DecayChain)
        self.assertTrue(all(isinstance(p, str) for r in lib.reactions("Co59") for p in r.products))
        with self.assertRaises(ValueError):
            lib.edit("decays", lambda data: None)          # the parts: decay, reactions, yields, sf_yields

    def test_average_is_in_barns(self):
        lib = mini_library()
        lib.add_reaction("Al27", 37, [1.0, 1e6, 2e7], [2.0, 4.0])
        reaction = lib.reaction("Al27", "n,4n")
        self.assertAlmostEqual(reaction.average(nis.spectrum([1e6, 2e7], [5.0])), 4.0)
        self.assertAlmostEqual(reaction.average(nis.spectrum([1.0, 1e6, 2e7], [1.0, 3.0])), 3.5)
        self.assertEqual(reaction.at(5e5), 2.0)
        self.assertEqual(reaction.at(3e7), 0.0)
        with self.assertRaises(ValueError):
            lib.add_reaction("Al27", 37, [1.0, 2e7], [1.0])
        # the state is None for the total, as in reaction()
        lib.add_reaction("Co59", 37, [1.0, 2e7], [1.0], state=None)
        self.assertEqual(lib.reaction("Co59", "n,4n").at(1e6), 1.0)
        with self.assertRaises(ValueError):
            lib.add_reaction("Co59", 41, [1.0, 2e7], [1.0], state=-1)

    def test_a_change_stays_in_its_library(self):
        lib = mini_library()
        before = lib.reaction("Co59", "n,g").at(0.0253)
        changed = lib.copy("Co59(n,g) x2")
        changed.reaction("Co59", "n,g").scale(2)
        self.assertAlmostEqual(changed.reaction("Co59", "n,g").at(0.0253), 2*before, places=4)
        self.assertEqual(lib.reaction("Co59", "n,g").at(0.0253), before)
        # a new library of the same files has the data of the files
        self.assertEqual(mini_library().reaction("Co59", "n,g").at(0.0253), before)
        # a copy of the copy has the change too, and a new change only there
        again = changed.copy()
        again.reaction("Co59", "n,g").scale(0.5)
        self.assertAlmostEqual(again.reaction("Co59", "n,g").at(0.0253), before, places=4)
        self.assertAlmostEqual(changed.reaction("Co59", "n,g").at(0.0253), 2*before, places=4)

    def test_a_result_keeps_its_data(self):
        """a change to the library after the calculation does not change the result"""
        lib = mini_library()
        co60 = nis.Material(atoms={"Co60": 1e20})
        result = nis.decay(co60, ["1 y"], library=lib)
        lib.nuclide("Co60").half_life = "1 y"
        expected = nis.decay(co60, ["1 y"], library=mini_library()).activity[0]
        self.assertAlmostEqual(result[0].activity/expected, 1.0, places=12)
        self.assertAlmostEqual(result.top(1)[0].half_life/seconds("1 y"), 5.27, places=2)

    def test_change_the_half_life(self):
        lib, changed = mini_library(), mini_library()
        changed.nuclide("Co60").half_life = "1 y"
        self.assertEqual(changed.nuclide("Co60").half_life, seconds("1 y"))
        self.assertAlmostEqual(changed.nuclide("Co60").decay_constant, math.log(2)/seconds("1 y"))
        self.assertAlmostEqual(lib.nuclide("Co60").half_life/seconds("1 y"), 5.27, places=2)
        co60 = nis.Material(atoms={"Co60": 1e20})
        a = nis.irradiate(co60, library=lib, schedule=nis.Schedule().cool("1 s"))
        b = nis.irradiate(co60, library=changed, schedule=nis.Schedule().cool("1 s"))
        self.assertAlmostEqual(b.activity[0]/a.activity[0], lib.nuclide("Co60").half_life/seconds("1 y"),
                               places=3)
        for bad in (0, "0 s", float("inf")):
            with self.assertRaises(ValueError):
                changed.nuclide("Co60").half_life = bad
        with self.assertWarns(UserWarning):             # a stable nuclide has no decay modes: to the sink
            changed.nuclide("Co59").half_life = "1 y"

    def test_remove_and_set_values(self):
        lib = mini_library()
        ng = lib.reaction("Co59", "n,g")
        self.assertEqual(len(ng.values), len(ng.energies) - 1)          # one value for each group
        ng.values = np.ones(len(ng.energies) - 1)
        self.assertEqual(lib.reaction("Co59", "n,g").at(0.0253), 1.0)
        self.assertTrue(np.all(lib.reaction("Co59", "n,g").values == 1.0))
        with self.assertRaises(ValueError):
            ng.values = [1.0, 2.0]
        with self.assertRaises(ValueError):
            ng.values = -np.ones(len(ng.energies) - 1)
        with self.assertRaises(ValueError):
            ng.scale(-1)
        lib.reaction("Co59", "n,g").remove()
        self.assertNotIn("Co59(n,g)", [r.name for r in lib.reactions("Co59")])
        self.assertIn("Co59(n,g)", [r.name for r in mini_library().reactions("Co59")])


class IrradiateTest(unittest.TestCase):

    def test_cobalt(self):
        """the Co60 from Co59(n,g) in a thermal flux, against the rate equation"""
        lib = mini_library()
        cobalt = nis.Material("Co59", mass="1 g")
        flux, t = 1e12, seconds("1 d")
        result = nis.irradiate(cobalt, spectrum="thermal", flux=flux, time=t, cooling=["1 y"], library=lib)
        self.assertEqual(result.labels, ["end of irradiation", "1 y"])
        sigma = lib.reaction("Co59", "n,g").average("thermal")*1e-24                    # cm2
        lam = lib.nuclide("Co60").decay_constant
        n59 = cobalt.atoms["Co59"]
        expected = n59*sigma*flux*(1 - math.exp(-lam*t))                                  # Bq, Co59 burn-up is small
        co60 = result.at("end of irradiation").by_nuclide("activity")["Co60"]
        self.assertAlmostEqual(co60/expected, 1.0, places=3)
        self.assertAlmostEqual(result.at("1 y").by_nuclide()["Co60"]/co60, math.exp(-lam*seconds("1 y")), places=6)
        self.assertGreater(result.heat[0], 0)
        self.assertEqual(result.top(1)[0].nuclide, "Co60")
        self.assertIn("Co60", repr(result))

    def test_the_activity_is_the_core_activity(self):
        lib = mini_library()
        result = nis.irradiate(nis.Material("Al", mass="1 g"), spectrum="14 MeV", flux=1e10, time="1 h",
                               cooling=["10 min"], library=lib)
        for snapshot in result:
            vector = nis.core.vector_from_inventory(snapshot.atoms)
            self.assertAlmostEqual(snapshot.activity/nis.core.compute_activity(lib.energy_data(), vector), 1.0,
                                   places=10)
            self.assertAlmostEqual(snapshot.heat/nis.core.compute_decay_heat(lib.energy_data(), vector).total,
                                   1.0, places=10)

    def test_schedule(self):
        lib = mini_library()
        cobalt = nis.Material("Co59", mass="1 g")
        one = nis.irradiate(cobalt, spectrum="thermal", flux=1e12, time="2 d", library=lib)
        two = nis.irradiate(cobalt, spectrum="thermal", library=lib,
                            schedule=nis.Schedule().irradiate("1 d", flux=1e12).irradiate("1 d", flux=1e12))
        self.assertAlmostEqual(two.activity[-1]/one.activity[-1], 1.0, places=8)
        self.assertEqual(len(two), 2)

    def test_bad_input(self):
        lib = mini_library()
        cobalt = nis.Material("Co59", mass="1 g")
        with self.assertRaises(ValueError):
            nis.irradiate(cobalt, spectrum="thermal", flux=1e12, time="1 d", cooling=["1 d", "1 h"], library=lib)
        with self.assertRaises(ValueError):
            nis.irradiate(cobalt, spectrum="thermal", flux=-1, time="1 d", library=lib)
        with self.assertRaises(ValueError):
            nis.irradiate(cobalt, spectrum="thermal", flux=1e12, time="1 d", library=nis.Library(
                decay=str(MINI_DIR / "decay.dec")))
        with self.assertRaises(KeyError):
            nis.irradiate(cobalt, spectrum="thermal", flux=1e12, time="1 d", library=lib).at("1 w")
        # a schedule has its own steps: flux, time and cooling are not used with it, so they are an error
        with self.assertRaises(ValueError):
            nis.irradiate(cobalt, spectrum="thermal", flux=1e12, library=lib, schedule=nis.Schedule().cool("1 d"))
        with self.assertRaises(ValueError):
            nis.irradiate(cobalt, spectrum="thermal", cooling=["1 d"], library=lib,
                          schedule=nis.Schedule().cool("1 d"))
        # a dict is not a material: Material({...}) has fractions, Material(atoms={...}) has atoms
        with self.assertRaises(TypeError):
            nis.irradiate({"Co59": 1e20}, spectrum="thermal", flux=1e12, time="1 d", library=lib)

    def test_find_a_result(self):
        lib = mini_library()
        cobalt = nis.Material("Co59", mass="1 g")
        result = nis.irradiate(cobalt, spectrum="thermal", flux=1e12, time=3600, cooling=[60, "1 d"], library=lib)
        self.assertEqual(result.labels, ["end of irradiation", "1 min", "1 d"])     # a number is shown as a time
        self.assertIn("for 1 h", result.description)
        self.assertIs(result.at(60), result[1])                    # a number is a time in seconds, not an index
        self.assertIs(result.at(60.0), result[1])
        self.assertIs(result.at("24 h"), result[2])                # the cooling time
        self.assertIs(result.at("end of irradiation"), result[0])
        self.assertIs(result.at(3600), result[0])                  # else the time from the start
        self.assertEqual(result.top(1)[0].nuclide, result.at("1 d").top(1)[0].nuclide)
        with self.assertRaises(KeyError):
            result.at(1)
        self.assertIsNone(result[0].cooling)
        self.assertEqual(result[2].cooling, 86400.0)
        described = nis.irradiate(cobalt, spectrum=([1e-5, 1.0, 2e7], [1.0, 1.0]), flux=1e12, time="1 h",
                                  library=lib).description
        self.assertIn("2 groups 1e-05-2e+07 eV", described)

    def test_one_time(self):
        lib = mini_library()
        cobalt = nis.Material("Co59", mass="1 g")
        one = nis.irradiate(cobalt, spectrum="thermal", flux=1e12, time="1 d", cooling="1 d", library=lib)
        self.assertEqual(one.labels, ["end of irradiation", "1 d"])
        self.assertEqual(nis.decay(nis.Material(atoms={"Co60": 1e20}), "10 y", library=lib).labels, ["10 y"])
        self.assertEqual(nis.decay(nis.Material(atoms={"Co60": 1e20}), 3600, library=lib).labels, ["1 h"])
        for bad in (dict(time=0), dict(time="1 d", flux="a lot"), dict(time="1 d", flux=float("nan"))):
            args = dict(spectrum="thermal", flux=1e12, library=lib)
            args.update(bad)
            with self.assertRaises(ValueError):
                nis.irradiate(cobalt, **args)
        with self.assertRaises(ValueError):
            nis.Schedule().cool(0)

    def test_the_labels_are_unique(self):
        lib = mini_library()
        cobalt = nis.Material("Co59", mass="1 g")
        shifts = nis.Schedule().irradiate("1 d", flux=1e12).cool("1 d").irradiate("1 d", flux=1e12).cool("1 d")
        result = nis.irradiate(cobalt, spectrum="thermal", schedule=shifts, library=lib)
        self.assertEqual(result.labels, ["irradiate 1 d", "cool 1 d", "irradiate 1 d (2)", "cool 1 d (2)"])
        self.assertIs(result.at("cool 1 d (2)"), result[3])
        with self.assertRaises(KeyError):
            result.at("1 d")                            # two results have a cooling time of 1 d
        self.assertIs(result.at("4 d"), result[3])      # the time from the start

    def test_one_nuclide(self):
        lib = mini_library()
        cobalt = nis.Material("Co59", mass="1 g")
        result = nis.irradiate(cobalt, spectrum="thermal", flux=1e12, time="1 d", cooling=["1 y"], library=lib)
        co60 = result.of("Co60")
        self.assertEqual(len(co60), 2)
        self.assertEqual(co60[0], result[0].by_nuclide()["Co60"])
        self.assertEqual(result[0].of("Ni60"), 0.0)       # none at the end of irradiation: 0, not a KeyError
        self.assertGreater(result.of("Ni60", by="atoms")[1], 0.0)
        self.assertEqual(result.of("Co59", by="atoms")[0], result[0].atoms["Co59"])
        with self.assertRaises(ValueError):
            result.of("Co60", by="mass")

    def test_decay(self):
        lib = mini_library()
        co60 = nis.Material(atoms={"Co60": 1e20})
        result = nis.decay(co60, ["1 y", "10 y"], library=lib)
        self.assertEqual(result.labels, ["1 y", "10 y"])
        lam = lib.nuclide("Co60").decay_constant
        for snapshot, t in zip(result, (seconds("1 y"), seconds("10 y"))):
            self.assertAlmostEqual(snapshot.atoms["Co60"]/(1e20*math.exp(-lam*t)), 1.0, places=9)
            self.assertAlmostEqual(snapshot.time, t)
            self.assertAlmostEqual(snapshot.cooling, t)              # no irradiation: the cooling is from the start
        self.assertIs(result.at("8766 h"), result[0])               # a time in other units
        self.assertEqual(nis.decay(co60, [3600], library=lib).labels, ["1 h"])
        with self.assertRaises(ValueError):
            nis.decay(co60, ["1 y", "1 d"], library=lib)

    def test_the_sink_is_a_total(self):
        lib = mini_library()
        nb = nis.Material("Nb93", mass="1 g")
        result = nis.irradiate(nb, spectrum="14 MeV", flux=1e12, time="1 d", cooling=["1 d"], library=lib)
        self.assertNotIn("SINK", result[0].atoms)
        self.assertGreaterEqual(result[1].sink, result[0].sink)

    def test_compare(self):
        lib = mini_library()
        changed = lib.copy("x2")
        changed.reaction("Co59", "n,g").scale(2)
        comparison = nis.compare(nis.Material("Co59", mass="1 g"), {"mini": lib, "x2": changed},
                                 spectrum="thermal", flux=1e10, time="1 h", cooling=["1 d"])
        ratio = comparison["x2"].at("1 d").by_nuclide()["Co60"]/comparison["mini"].at("1 d").by_nuclide()["Co60"]
        self.assertAlmostEqual(ratio, 2.0, places=4)
        self.assertIn("ratio: to mini", repr(comparison))
        table = comparison.top(3)
        self.assertIn("Co60", repr(table))
        row = next(row for row in table if row.nuclide == "Co60")
        self.assertAlmostEqual(row.values["x2"]/row.values["mini"], 2.0, places=4)
        self.assertAlmostEqual(row.ratios["x2"], 2.0, places=4)
        self.assertIsInstance(table, nis.ComparisonTable)
        self.assertEqual(len(comparison), 2)
        self.assertEqual(list(comparison), ["mini", "x2"])
        self.assertEqual(comparison.names, ["mini", "x2"])
        self.assertIn("x2", comparison)
        self.assertEqual([name for name, _ in comparison.items()], ["mini", "x2"])
        with self.assertRaises(ValueError):
            comparison.plot("atoms")
        with self.assertRaises(ValueError):             # the libraries go in `libraries`
            nis.compare(nis.Material("Co59", mass="1 g"), {"mini": lib, "x2": changed}, library=lib,
                        spectrum="thermal", flux=1e10, time="1 h")
        with self.assertRaises(ValueError):             # two libraries with the same title
            nis.compare(nis.Material("Co59", mass="1 g"), [lib, lib.copy()], spectrum="thermal", flux=1e10,
                        time="1 h")


@unittest.skipUnless(has_jeff4(), "needs the JEFF-4.0 data: nis.data.download('jeff4')")
class SensitivityTest(unittest.TestCase):
    """nis.sensitivity against finite differences of nis.irradiate (central, 1 % each way)"""

    MATERIAL = nis.Material(atoms={"Co59": 1e22, "Nb93": 2e22})
    INPUTS = dict(spectrum="14 MeV", flux=1e14, time="30 d", cooling="10 d")

    def result(self, library, by="activity", flux=1e14, time="30 d", cooling="10 d"):
        result = nis.irradiate(self.MATERIAL, spectrum="14 MeV", flux=flux, time=time, cooling=[cooling],
                               library=library)
        return result.heat[-1] if by == "heat" else result.activity[-1]

    def finite_difference(self, change, by="activity"):
        """% per % of the result, change(factor) gives the result with the input times factor"""
        high, low = change(1.01), change(0.99)
        return (high - low)/(0.02*self.result(mini_library(), by))

    @classmethod
    def setUpClass(cls):
        cls.activity = nis.sensitivity(cls.MATERIAL, by="activity", library=mini_library(), **cls.INPUTS)

    def test_the_value_is_that_of_irradiate(self):
        lib = mini_library()
        self.assertAlmostEqual(self.activity.value/self.result(lib), 1.0, places=10)
        heat = nis.sensitivity(self.MATERIAL, by="heat", library=lib, **self.INPUTS)
        self.assertAlmostEqual(heat.value/self.result(lib, "heat"), 1.0, places=10)
        self.assertEqual((self.activity.units, heat.units), ("Bq", "W"))
        co60 = nis.sensitivity(self.MATERIAL, by="atoms", nuclides="Co60", library=lib, **self.INPUTS)
        result = nis.irradiate(self.MATERIAL, library=lib, **dict(self.INPUTS, cooling=["10 d"]))
        self.assertAlmostEqual(co60.value/result[-1].by_nuclide("atoms")["Co60"], 1.0, places=10)

    def test_flux_and_times(self):
        s = self.activity
        self.assertAlmostEqual(s.flux, self.finite_difference(
            lambda f: self.result(mini_library(), flux=1e14*f)), places=4)
        self.assertAlmostEqual(s.irradiation_time, self.finite_difference(
            lambda f: self.result(mini_library(), time=seconds("30 d")*f)), places=4)
        self.assertAlmostEqual(s.cooling_time, self.finite_difference(
            lambda f: self.result(mini_library(), cooling=seconds("10 d")*f)), places=4)

    def test_cross_sections(self):
        by_name = dict(self.activity.reactions(100))
        for nuclide, reaction in (("Co59", "n,g"), ("Nb93", "n,2n")):
            def changed(factor):
                lib = mini_library().copy()
                lib.reaction(nuclide, reaction).scale(factor)
                return self.result(lib)
            self.assertAlmostEqual(by_name[f"{nuclide}({reaction})"], self.finite_difference(changed), places=4)
        # the values of the groups of one cross section sum to the sensitivity to all of it
        energies, values = self.activity.cross_section("Co59", "n,g")
        self.assertEqual(len(energies), len(values))
        self.assertAlmostEqual(float(np.sum(values)), by_name["Co59(n,g)"], places=12)

    def test_a_later_edit_of_the_library(self):
        """a sensitivity keeps the data it was made with: an edit after it changes nothing, cross_section() refuses"""
        lib = mini_library().copy()
        s = nis.sensitivity(self.MATERIAL, by="activity", library=lib, **self.INPUTS)
        reactions, half_lives = repr(s.reactions(100)), repr(s.half_lives(100))
        lib.nuclide("Co60").half_life = 2*lib.nuclide("Co60").half_life
        lib.reaction("Co59", "n,g").scale(3.0)
        self.assertEqual(repr(s.reactions(100)), reactions)
        self.assertEqual(repr(s.half_lives(100)), half_lives)
        with self.assertRaises(ValueError):
            s.cross_section("Co59", "n,g")

    def test_half_lives(self):
        by_name = dict(self.activity.half_lives(100))
        for nuclide in ("Co60", "Co58"):
            half_life = mini_library().nuclide(nuclide).half_life

            def changed(factor):
                lib = mini_library()
                lib.nuclide(nuclide).half_life = half_life*factor
                return self.result(lib)
            self.assertAlmostEqual(by_name[nuclide], self.finite_difference(changed), places=4)

    def test_atoms_and_spectrum(self):
        """J is linear in the atoms at the start, so their sensitivities sum to 1"""
        atoms = self.activity.atoms()
        self.assertEqual(sorted(name for name, _ in atoms), ["Co59", "Nb93"])
        self.assertAlmostEqual(sum(value for _, value in atoms), 1.0, places=10)
        bounds, values = self.activity.spectrum()
        self.assertEqual(len(bounds), len(values) + 1)
        self.assertIn("% per %", repr(self.activity.reactions(3)))
        self.assertIn("Bq", repr(self.activity))

    def test_schedule(self):
        """more steps: the value is that of irradiate, and all the fluxes 1 % higher against a finite difference"""
        def schedule(factor=1.0):
            return nis.Schedule().irradiate("10 d", flux=1e14*factor).cool("5 d").irradiate("5 d", flux=5e13*factor) \
                .cool("10 d")

        def activity(library, factor=1.0):
            return nis.irradiate(self.MATERIAL, spectrum="14 MeV", schedule=schedule(factor),
                                 library=library).activity[-1]
        s = nis.sensitivity(self.MATERIAL, by="activity", spectrum="14 MeV", schedule=schedule(),
                            library=mini_library())
        self.assertAlmostEqual(s.value/activity(mini_library()), 1.0, places=10)
        fd = (activity(mini_library(), 1.01) - activity(mini_library(), 0.99))/(0.02*s.value)
        self.assertAlmostEqual(s.flux, fd, places=4)
        self.assertIn("10 d after the irradiation", s.title)

    def test_spectrum(self):
        """dJ/d(flux of one group) times the total flux, in %, against a finite difference"""
        bounds, values = [1e-5, 1.0, 1e5, 2e7], [1.0, 2.0, 3.0]

        def activity(group, change):
            changed = list(values)
            changed[group] += change
            return nis.irradiate(self.MATERIAL, spectrum=nis.spectrum(bounds, changed), flux=1e14, time="30 d",
                                 cooling=["10 d"], library=mini_library()).activity[-1]
        s = nis.sensitivity(self.MATERIAL, by="activity", spectrum=nis.spectrum(bounds, values), flux=1e14,
                            time="30 d", cooling="10 d", library=mini_library())
        got_bounds, sensitivities = s.spectrum()
        np.testing.assert_allclose(got_bounds, bounds)
        step = 1e-4*sum(values)
        for group in range(len(values)):
            fd = (activity(group, step) - activity(group, -step))/(2*step)*sum(values)/s.value
            self.assertAlmostEqual(sensitivities[group], fd, places=4)

    def test_small_values(self):
        """a value that is not 0 but too small for 4 decimals is not printed as -0.0000"""
        table = nis.SensitivityTable([nis._sensitivity.SensitivityRow("Co60(n,g)", -2.3e-6),
                                      nis._sensitivity.SensitivityRow("Co59(n,g)", 0.0)])
        self.assertIn("-2.30e-06", repr(table))
        self.assertNotIn("-0.0000", repr(table))

    def test_bad_input(self):
        lib = mini_library()
        with self.assertRaises(ValueError):            # the atoms of which nuclides?
            nis.sensitivity(self.MATERIAL, by="atoms", library=lib, **self.INPUTS)
        with self.assertRaises(ValueError):            # one cooling time: the time of the result
            nis.sensitivity(self.MATERIAL, library=lib, **dict(self.INPUTS, cooling=["1 d", "2 d"]))
        with self.assertRaises(ValueError):            # no atoms of the nuclide at the end
            nis.sensitivity(self.MATERIAL, by="atoms", nuclides="Al27", library=lib, **self.INPUTS)
        with self.assertRaises(ValueError):
            self.activity.cross_section("Co59", "n,alpha", state=7)
        with self.assertRaises(ValueError):            # a product is only for (n,x)
            self.activity.cross_section("Co59", "n,g", product="Co60")


class Jeff4Test(unittest.TestCase):

    def test_tungsten(self):
        """the same as the core functions, examples/python: 1 kg W, 14 MeV, 1e14 n/cm2/s, 1 y"""
        w = nis.Material("W", mass="1 kg")
        result = nis.irradiate(w, spectrum=nis.spectrum([1.40e7, 1.42e7], [1.0]), flux=1e14, time="1 y",
                               cooling=["1 y"])
        self.assertAlmostEqual(result.activity[0]/4.7712e14, 1.0, places=3)
        self.assertAlmostEqual(result.heat[0]/10.755, 1.0, places=3)
        self.assertEqual(result.top(1, at="end of irradiation")[0].nuclide, "W185")
        self.assertEqual(result.at("1 y").top(1)[0].nuclide, "W181")

    def test_sensitivity_of_anything_reaction(self):
        """(n,x) has one cross section for each product: one row in reactions(), and cross_section needs a product"""
        # the (n,x) data of JEFF-4.0 starts at 20 MeV
        s = nis.sensitivity(nis.Material("In115", mass="1 g"), by="activity", spectrum="30 MeV", flux=1e14,
                            time="1 d", cooling="1 h")
        row = dict(s.reactions(1000))["In115(n,x)"]
        # the ZAI of each product (a neutron, ZAI 10, has no name)
        products = [nis._reactions.branch_key(5, xs) for xs in s.library.core_data("reactions").find(491150, 5)
                    if xs.product_za > 1]
        self.assertGreater(len(products), 1)
        self.assertNotEqual(row, 0.0)
        with self.assertRaises(ValueError):
            s.cross_section("In115", "n,x")
        total = sum(float(np.sum(s.cross_section("In115", "n,x", product=product)[1])) for product in products)
        self.assertAlmostEqual(total, row, places=12)

    def test_anything_reaction(self):
        """MT=5 (n,x) has more than one product: states are final states, the products are all of them"""
        lib = nis.Library("jeff4")
        nx = lib.reaction("Fe56", "n,x")
        self.assertIn(0, nx.states)
        self.assertTrue(all(isinstance(p, str) for p in nx.products))
        self.assertAlmostEqual(sum(nx.branching("14 MeV").values()), 1.0)
        parts = sum(lib.reaction("Fe56", "n,x", state=s).average("14 MeV") for s in nx.states)
        self.assertAlmostEqual(parts/nx.average("14 MeV"), 1.0, places=9)

    def test_uranium_chain(self):
        chain = nis.Library("jeff4").decay_chain("U238", min_branching=0.01)
        for nuclide in ("Th234", "U234", "Ra226", "Rn222", "Po210", "Pb206"):
            self.assertIn(nuclide, chain)
        self.assertEqual(chain.nuclides[-1], "Pb206")

    def test_spontaneous_fission(self):
        """Cf252 decay: 3 % spontaneous fission, the products come from the sfy part"""
        cf = nis.Material(atoms={"Cf252": 1e20})
        with_yields = nis.decay(cf, ["1 d"])[0]
        without = nis.decay(cf, ["1 d"], library=nis.Library("jeff4", sf_yields=False))[0]
        self.assertGreater(with_yields.by_nuclide("atoms").get("Cs137", 0.0), 0.0)
        self.assertNotIn("Cs137", without.atoms)
        self.assertGreater(without.sink, 0.0)
        modes = nis.Library("jeff4").nuclide("Cf252").modes
        self.assertIn(("SF", "SINK"), [(b.mode, b.daughter) for b in modes])
