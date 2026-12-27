"""
The uncertainty propagation (nispy.uncertainty). These need no downloads (hand made data, and the small data of
src/tests/resources/mini), so they run in CI.

- the uncertainties are read from ENDF
- linear: the exact answer for one decay; the derivatives of each parameter against the derivative of the matrix
  exponential with 60 digits (mpmath, the block matrix of Van Loan); the sandwich rule for correlated reactions
  and for group covariances
- Monte Carlo: the exact moments of a lognormal half-life; a +h and -h pair of samples gives the same derivative as
  the linear method for every kind of parameter (so both methods change the data in the same way)
- both methods agree for small uncertainties, on the Co59 activation of the small data
"""

import math
from pathlib import Path
import unittest

import numpy as np

import nispy as nis

from .testdata import NIS_BIN, ROOT

try:
    import mpmath
except ImportError:  # mpmath is in the dev dependencies
    mpmath = None

core = nis.core
unc = nis.uncertainty
zai = nis.zai.get_from_name

MINI_DIR = ROOT / "src" / "tests" / "resources" / "mini"
EV_TO_J = 1.602176634e-19


def thorium_chain() -> core.DecayData:
    """The Th228 decay chain, with uncertainties on the half-lives, the Bi212 branching ratios and the energies"""
    data = core.DecayData()

    def add(name, half_life, modes, light=0.0, em=0.0, heavy=0.0):
        nuclide = core.DecayNuclide(half_life=half_life, modes=[core.DecayMode(r, b) for r, b in modes],
                                    light_particle=light, electromagnetic=em, heavy_particle=heavy)
        nuclide.half_life_uncertainty = 0.002 * half_life
        nuclide.light_particle_uncertainty = 0.01 * light
        nuclide.electromagnetic_uncertainty = 0.03 * em
        nuclide.heavy_particle_uncertainty = 0.005 * heavy
        data[zai(name)] = nuclide

    add("Th228", 6.0e7, [(4, 1.0)], 2.0e4, 3.0e3, 5.4e6)
    add("Ra224", 3.16e5, [(4, 1.0)], 2.0e3, 1.0e4, 5.7e6)
    add("Rn220", 55.6, [(4, 1.0)], 0.0, 0.0, 6.4e6)
    add("Po216", 0.145, [(4, 1.0)], 0.0, 0.0, 6.9e6)
    add("Pb212", 3.83e4, [(1, 1.0)], 1.0e5, 1.4e5, 0.0)
    add("Bi212", 3633.0, [(1, 0.6406), (4, 0.3594)], 4.7e5, 1.9e5, 2.2e6)
    add("Po212", 2.99e-7, [(4, 1.0)], 0.0, 0.0, 8.9e6)
    add("Tl208", 183.0, [(1, 1.0)], 5.6e5, 3.4e6, 0.0)
    bi212 = data[zai("Bi212")]
    bi212.modes[0].branching_ratio_uncertainty = 0.0006
    bi212.modes[1].branching_ratio_uncertainty = 0.0006
    return data


def thorium_model() -> core.BasicModel:
    model = core.BasicModel()
    model.nuclides = {"Th228": 1e20, "Pb212": 1e15}
    model.steps = [core.TimeStep(1e5), core.TimeStep(1e7), core.TimeStep(1e3)]
    return model


def activation_problem():
    """Co59 and U235 in a 2 group spectrum: hand made cross sections, fission yields and decay data"""
    decay = thorium_chain()

    def add(name, half_life, modes, light=1e5, em=1e6, unc=0.01):
        nuclide = core.DecayNuclide(half_life=half_life, modes=[core.DecayMode(r, b, s) for r, b, s in modes],
                                    light_particle=light, electromagnetic=em)
        nuclide.half_life_uncertainty = unc * half_life
        nuclide.light_particle_uncertainty = 0.02 * light
        nuclide.electromagnetic_uncertainty = 0.01 * em
        decay[zai(name)] = nuclide
        return nuclide

    add("Co60", 1.66e8, [(1, 1.0, 0)])
    co60m = add("Co60m", 628.0, [(3, 0.9975, 0), (1, 0.0025, 0)])
    co60m.modes[0].branching_ratio_uncertainty = 0.0003
    co60m.modes[1].branching_ratio_uncertainty = 0.0003
    add("Co58", 6.12e6, [(2, 1.0, 0)])
    add("Co61", 5940.0, [(1, 1.0, 0)])
    add("Ni61", math.inf, [])
    add("Cs137", 9.49e8, [(1, 1.0, 0)])
    add("I135", 23652.0, [(1, 1.0, 0)])
    add("Xe135", 32904.0, [(1, 1.0, 0)])
    add("Sr90", 9.1e8, [(1, 1.0, 0)])
    add("U235", 2.22e16, [(4, 1.0, 0)])

    bounds = [1e-5, 1.0, 2e7]
    reactions = core.ReactionData()
    co59 = zai("Co59")
    reactions.append(core.CrossSection(co59, 102, bounds, [30.0, 0.05, 0.0]))
    reactions.append(core.CrossSection(co59, 102, bounds, [16.0, 0.02, 0.0], final_state=1))
    reactions.append(core.CrossSection(co59, 16, bounds, [0.0, 0.4, 0.0]))
    reactions.append(core.CrossSection(zai("Co60"), 102, bounds, [2.0, 0.01, 0.0]))
    u235 = zai("U235")
    reactions.append(core.CrossSection(u235, 18, bounds, [500.0, 1.5, 0.0]))
    reactions.append(core.CrossSection(u235, 102, bounds, [90.0, 0.1, 0.0]))

    yields = core.FissionYieldData()
    products = {zai("Cs137"): 0.06, zai("I135"): 0.03, zai("Xe135"): 0.002, zai("Sr90"): 0.058}
    uncertainties = {zai("Cs137"): 0.002, zai("I135"): 0.003, zai("Sr90"): 0.004}
    fast = {k: 1.05 * v for k, v in products.items()}
    yields[u235] = core.FissionYields(u235, [0.0253, 5e5], [products, fast], [uncertainties, uncertainties])

    model = core.BasicModel()
    model.nuclides = {"Co59": 1e22, "U235": 1e18, "Th228": 1e15}
    model.spectrum = core.Spectrum(bounds, [3e12, 1e12])
    model.steps = [core.TimeStep(3e4, 4e16), core.TimeStep(1e4, 0.0), core.TimeStep(5e4, 4e16), core.TimeStep(1e5, 0.0)]

    covariances = [unc.relative_uncertainty(unc.ReactionKey(co59, 102), 0.03),
                   unc.relative_uncertainty(unc.ReactionKey(co59, 16), 0.08),
                   unc.relative_uncertainty(unc.ReactionKey(zai("Co60"), 102), 0.1),
                   unc.relative_uncertainty(unc.ReactionKey(u235, 18), 0.01),
                   unc.relative_uncertainty(unc.ReactionKey(u235, 102), 0.02)]
    return model, decay, reactions, yields, covariances


def add_spontaneous_fission(model, decay) -> core.FissionYieldData:
    """Cf252 (alpha and spontaneous fission, uncertain half-life and branching ratios) in the model, and its
    spontaneous fission yields"""
    cf252 = zai("Cf252")
    half_life = 8.34e7
    nuclide = core.DecayNuclide(half_life=half_life, modes=[core.DecayMode(4, 0.969), core.DecayMode(6, 0.031)],
                                light_particle=1e5, electromagnetic=1e6)
    nuclide.half_life_uncertainty = 0.01 * half_life
    nuclide.modes[0].branching_ratio_uncertainty = 0.002
    nuclide.modes[1].branching_ratio_uncertainty = 0.002
    decay[cf252] = nuclide
    sf_yields = core.FissionYieldData()
    products = {zai("Cs137"): 0.06, zai("I135"): 0.04, zai("Sr90"): 0.02}
    sf_yields[cf252] = core.FissionYields(cf252, [0.0], [products], [{zai("Cs137"): 0.003, zai("Sr90"): 0.002}])
    model.nuclides = dict(model.nuclides, Cf252=1e15)
    return sf_yields


def mini_problem():
    """Co59 and Al27 activation with the small data (JEFF-3.1.1 decay data and JEFF-4.0 cross sections)"""
    decay = core.decay_data_from_file(str(MINI_DIR / "decay.dec"))
    reactions = core.reaction_data_from_file(str(MINI_DIR / "reactions.reac"))
    bounds = np.geomspace(1e-5, 2e7, 30)
    flux = np.exp(-((np.log(bounds[:-1]) - np.log(1.4e7)) ** 2) / 0.02) + 1e-3
    model = core.BasicModel()
    model.nuclides = {"Co59": 1e21, "Al27": 1e21}
    model.spectrum = core.Spectrum(list(bounds), list(flux))
    model.steps = [core.TimeStep(3600.0, 1e15), core.TimeStep(600.0, 0.0), core.TimeStep(86400.0, 0.0)]
    return model, decay, reactions


class EndfUncertaintyTests(unittest.TestCase):
    def test_decay_uncertainties_are_read(self) -> None:
        decay = core.decay_data_from_file(str(MINI_DIR / "decay.dec"))
        co60 = decay[zai("Co60")]
        # JEFF-3.1.1: 1.66337e8 +- 3.15569e4 s, light particles 9.67734e4 +- 242.251 eV, gamma 2.50384e6 +- 352.186 eV
        self.assertAlmostEqual(co60.half_life_uncertainty, 3.15569e4)
        self.assertAlmostEqual(co60.light_particle_uncertainty, 242.251)
        self.assertAlmostEqual(co60.electromagnetic_uncertainty, 352.186)
        with_branching = [n for n in decay.values() if any(m.branching_ratio_uncertainty > 0 for m in n.modes)]
        self.assertGreater(len(with_branching), 5)

    def test_fission_yield_uncertainties_are_read(self) -> None:
        path = ROOT / "data" / "jeff311.nfy"
        if not path.exists():
            self.skipTest("needs data/jeff311.nfy (processing/process.py bootstrap --no-reactions)")
        yields = core.fission_yields_from_file(str(path))[zai("U235")]
        self.assertEqual(len(yields.uncertainties), len(yields.yields))
        thermal = yields.uncertainties[0]
        # the independent yields (Cs137 is mostly made by decay, so its independent yield is small)
        for name in ("Cs137", "I135", "Y95", "Zr95"):
            self.assertGreater(thermal[zai(name)], 0.0, msg=name)
            self.assertLess(thermal[zai(name)], yields.yields[0][zai(name)], msg=name)


class LinearTests(unittest.TestCase):
    def test_one_decay_is_exact(self) -> None:
        data = core.DecayData()
        half_life = 3.888e8
        h3 = core.DecayNuclide(half_life=half_life, modes=[core.DecayMode(1, 1.0)], light_particle=5700.0)
        h3.half_life_uncertainty = 0.05 * half_life
        data[zai("H3")] = h3
        model = core.BasicModel()
        model.nuclides = {"H3": 1e20}
        model.steps = [core.TimeStep(2 * half_life), core.TimeStep(3 * half_life)]
        result = unc.propagate_linear(model, data)
        for step, t in zip(result.steps, (2 * half_life, 5 * half_life)):
            atoms = 1e20 * math.exp(-math.log(2) * t / half_life)
            # N = N0 exp(-ln2 t/T): dN/d(eps) = N ln2 t/T for T(1+eps)
            self.assertAlmostEqual(step.nuclides["H3"].std / (atoms * math.log(2) * t / half_life * 0.05), 1.0, places=10)
            # A = ln2/T N: d ln A/d(eps) = -1 + ln2 t/T
            self.assertAlmostEqual(step.activity.std / step.activity.value,
                                   abs(-1 + math.log(2) * t / half_life) * 0.05, places=10)
            self.assertEqual([c.name for c in step.activity_budget], ["H3 half-life"])

    def test_nominal_is_the_same_as_compute_steps(self) -> None:
        model, decay, reactions, yields, covariances = activation_problem()
        expected = core.compute_steps(model, core.decay_mat(decay), core.reaction_mat(reactions, model.spectrum, yields))
        energy = core.decay_energy_data(decay)
        result = unc.propagate_linear(model, decay, reactions, yields, reaction_covariances=covariances)
        for step, nominal in zip(result.steps, expected):
            for name, atoms in nominal.nuclides.items():
                self.assertAlmostEqual(step.nuclides[name].value / atoms, 1.0, places=10, msg=name)
            inventory = core.vector_from_inventory(nominal.nuclides)
            self.assertAlmostEqual(step.activity.value / core.compute_activity(energy, inventory), 1.0, places=10)
            self.assertAlmostEqual(step.heat.value / core.compute_decay_heat(energy, inventory).total, 1.0, places=10)

    def test_same_on_one_and_many_threads(self) -> None:
        model, decay, reactions, yields, covariances = activation_problem()
        results = []
        for threads in (1, 4):
            options = unc.Options()
            options.threads = threads
            options.flux_uncertainty = 0.05
            results.append(unc.propagate_linear(model, decay, reactions, yields, reaction_covariances=covariances,
                                                options=options))
        def close(x, y):
            return abs(x - y) <= 1e-14 * max(abs(x), abs(y))

        for a, b in zip(results[0].steps, results[1].steps):
            self.assertEqual(a.nuclides.keys(), b.nuclides.keys())
            for name in a.nuclides:
                self.assertTrue(close(a.nuclides[name].std, b.nuclides[name].std), msg=name)
            self.assertTrue(close(a.heat.std, b.heat.std))
            self.assertTrue(close(a.activity.std, b.activity.std))

    def test_adjoint_totals_are_the_same_as_forward(self) -> None:
        """The adjoint gives the same first order uncertainties of the totals and of the budget nuclides"""
        model, decay, reactions, yields, covariances = activation_problem()
        results = {}
        for derivatives, threads in (("forward", 1), ("adjoint", 1), ("adjoint", 4)):
            options = unc.Options()
            options.derivatives = derivatives
            options.threads = threads
            options.flux_uncertainty = 0.05
            options.budget_size = 5
            options.budget_nuclides = ["Co60", "Cs137", "Pb208", "Fe56"]
            results[derivatives, threads] = unc.propagate_linear(model, decay, reactions, yields,
                                                                 reaction_covariances=covariances, options=options)
        forward = results["forward", 1]
        self.assertGreater(len(forward.parameters), 10)
        for key in (("adjoint", 1), ("adjoint", 4)):
            adjoint = results[key]
            self.assertEqual(len(adjoint.steps), len(forward.steps))
            for a, f in zip(adjoint.steps, forward.steps):
                for name in ("activity", "heat", "heat_light_particle", "heat_electromagnetic", "heat_heavy_particle"):
                    self.assertAlmostEqual(getattr(a, name).value / getattr(f, name).value, 1.0, places=10, msg=name)
                    self.assertGreater(getattr(f, name).std, 0.0, msg=name)
                    self.assertAlmostEqual(getattr(a, name).std / getattr(f, name).std, 1.0, places=8, msg=name)
                for budget_a, budget_f in ((a.activity_budget, f.activity_budget), (a.heat_budget, f.heat_budget)):
                    self.assertEqual([c.name for c in budget_a], [c.name for c in budget_f])
                    for ca, cf in zip(budget_a, budget_f):
                        self.assertAlmostEqual(ca.fraction, cf.fraction, places=8)
                self.assertEqual(a.nuclides.keys(), f.nuclides.keys())
                for name, estimate in a.nuclides.items():
                    self.assertAlmostEqual(estimate.value / f.nuclides[name].value, 1.0, places=10, msg=name)
                    if name in ("Co60", "Cs137", "Pb208"):
                        self.assertAlmostEqual(estimate.std / f.nuclides[name].std, 1.0, places=8, msg=name)
                    else:
                        self.assertTrue(math.isnan(estimate.std), msg=name)
                # Fe56 is not in the problem
                self.assertEqual(a.nuclide_budgets["Fe56"], [])
                self.assertEqual([c.name for c in a.nuclide_budgets["Co60"]],
                                 [c.name for c in f.nuclide_budgets["Co60"]])
        options = unc.Options()
        options.derivatives = "reverse"
        with self.assertRaisesRegex(ValueError, "derivatives must be forward or adjoint"):
            unc.propagate_linear(model, decay, reactions, yields, options=options)

    def test_correlated_reactions(self) -> None:
        """Co59 depletion in one short step: dN/N = -(r1 eps1 + r2 eps2) t, so the variance is
        t^2 (r1^2 s1^2 + r2^2 s2^2 + 2 rho r1 r2 s1 s2) N^2"""
        decay = core.DecayData()
        co59 = zai("Co59")
        bounds = [1e-5, 1.0, 2e7]
        reactions = core.ReactionData()
        reactions.append(core.CrossSection(co59, 102, bounds, [30.0, 0.05, 0.0]))
        reactions.append(core.CrossSection(co59, 16, bounds, [0.0, 0.4, 0.0]))
        model = core.BasicModel()
        model.nuclides = {"Co59": 1e22}
        model.spectrum = core.Spectrum(bounds, [3e12, 1e12])
        t = 1e5
        model.steps = [core.TimeStep(t)]
        r1 = 3e12 * 30.0e-24 + 1e12 * 0.05e-24
        r2 = 1e12 * 0.4e-24
        s1, s2, rho = 0.03, 0.08, -0.6
        g, n2n = unc.ReactionKey(co59, 102), unc.ReactionKey(co59, 16)
        covariances = [unc.relative_uncertainty(g, s1), unc.relative_uncertainty(n2n, s2),
                       unc.ReactionCovariance(g, n2n, [], np.array([[rho * s1 * s2]]))]
        result = unc.propagate_linear(model, decay, reactions, reaction_covariances=covariances)
        atoms = 1e22 * math.exp(-(r1 + r2) * t)
        expected = atoms * t * math.sqrt(r1 ** 2 * s1 ** 2 + r2 ** 2 * s2 ** 2 + 2 * rho * r1 * r2 * s1 * s2)
        self.assertAlmostEqual(result.steps[0].nuclides["Co59"].std / expected, 1.0, places=8)
        parameters = unc.uncertain_parameters(model, decay, reactions, reaction_covariances=covariances)
        self.assertEqual(len({p.block for p in parameters}), 1)

    def test_group_covariance_is_collapsed_with_the_spectrum(self) -> None:
        """the relative variance of a reaction rate is w^T C w, with w the fraction of the rate in each group"""
        decay = core.DecayData()
        co59 = zai("Co59")
        bounds = [1e-5, 1.0, 1e3, 2e7]
        reactions = core.ReactionData()
        reactions.append(core.CrossSection(co59, 102, bounds, [30.0, 2.0, 0.05, 0.0]))
        model = core.BasicModel()
        model.nuclides = {"Co59": 1e22}
        model.spectrum = core.Spectrum(bounds, [3e12, 2e12, 1e12])
        model.steps = [core.TimeStep(1e5)]
        rates = np.array([3e12 * 30.0, 2e12 * 2.0, 1e12 * 0.05])
        # covariance groups: [1e-5, 1e3] and [1e3, 2e7], so the first 2 groups of the data are in the first one
        w = np.array([rates[0] + rates[1], rates[2]]) / rates.sum()
        cov = np.array([[0.02 ** 2, 0.5 * 0.02 * 0.1], [0.5 * 0.02 * 0.1, 0.1 ** 2]])
        key = unc.ReactionKey(co59, 102)
        covariances = [unc.ReactionCovariance(key, key, [1e-5, 1e3, 2e7], cov)]
        parameters = unc.uncertain_parameters(model, decay, reactions, reaction_covariances=covariances)
        self.assertEqual(len(parameters), 1)
        self.assertAlmostEqual(parameters[0].relative_uncertainty, math.sqrt(w @ cov @ w), places=12)
        self.assertEqual(parameters[0].name, "Co59 (n,g)")

    def test_a_yield_set_keeps_its_sum(self) -> None:
        """the yields of a set are normalised to their sum, so a set with one product has no uncertainty"""
        model, decay, reactions, _, _ = activation_problem()
        u235 = zai("U235")
        yields = core.FissionYieldData()
        yields[u235] = core.FissionYields(u235, [0.0253], [{zai("Cs137"): 2.0}], [{zai("Cs137"): 0.2}])
        options = unc.Options()
        options.half_lives = options.branching_ratios = options.decay_energies = options.reactions = False
        result = unc.propagate_linear(model, decay, reactions, yields, options=options)
        self.assertEqual([p.kind for p in result.parameters], ["fission_yield"])
        self.assertEqual(result.steps[-1].nuclides["Cs137"].std, 0.0)

    @unittest.skipIf(mpmath is None, "needs mpmath (uv sync installs it with the dev dependencies)")
    def test_derivatives_against_matrix_exponential(self) -> None:
        """For each half-life, branching ratio and decay energy, the linear uncertainty of each nuclide, the activity
        and the decay heat in each step is |dR/d(eps)| times the relative uncertainty. The derivative of the
        inventory is the upper right block of exp([[A, E], [0, A]] t) (Van Loan), with 60 digits."""
        data = thorium_chain()
        model = thorium_model()
        names = ["Th228", "Ra224", "Rn220", "Po216", "Pb212", "Bi212", "Po212", "Tl208"]
        options = unc.Options()
        options.budget_size = 1000
        options.budget_nuclides = names
        result = unc.propagate_linear(model, data, options=options)

        decay_mat = core.decay_mat(data)
        n0 = core.vector_from_inventory(model.nuclides)
        indices = core.reachable_indices(decay_mat, n0)
        position = {i: k for k, i in enumerate(indices)}
        energy = core.decay_energy_data(data)
        lam = energy.decay_constants[indices]
        heat_per_atom = lam * (energy.light_particle + energy.electromagnetic + energy.heavy_particle)[indices] * EV_TO_J

        def reduced(mat):
            return mat.toarray()[np.ix_(indices, indices)]

        m = reduced(decay_mat)
        for parameter in result.parameters:
            nuclide_zai = parameter.zai
            index = position[nis.data.ALL_ZAIS().index(nuclide_zai)]
            nuclide = data[nuclide_zai]
            own = core.DecayData()
            own[nuclide_zai] = nuclide
            e = np.zeros_like(m)
            d_lambda = np.zeros(len(indices))
            d_heat_energy = np.zeros(len(indices))
            if parameter.kind == "half_life":
                e = -reduced(core.decay_mat(own))
                d_lambda[index] = -lam[index]
            elif parameter.kind == "branching_ratio":
                mode = next(k for k, mo in enumerate(nuclide.modes) if parameter.name.endswith(
                    ("(beta- to Po212)", "(alpha to Tl208)")[k]))
                total = nuclide.total_branching_ratio
                for k, mo in enumerate(nuclide.modes):
                    one = core.DecayData()
                    one[nuclide_zai] = core.DecayNuclide(half_life=nuclide.half_life, modes=[core.DecayMode(mo.rtyp, 1.0)])
                    g = reduced(core.decay_mat(one))
                    g[index, index] = 0.0
                    br = nuclide.modes[mode].branching_ratio
                    e += g * br * ((1.0 if k == mode else 0.0) - mo.branching_ratio / total)
            elif parameter.kind == "decay_energy":
                component = parameter.name.split("(")[1].rstrip(")")
                value = {"light particle": nuclide.light_particle, "electromagnetic": nuclide.electromagnetic,
                         "heavy particle": nuclide.heavy_particle}[component]
                d_heat_energy[index] = lam[index] * value * EV_TO_J
            else:
                self.fail(parameter.kind)

            with mpmath.workdps(60):
                n = mpmath.matrix(n0[indices].tolist())
                dn = mpmath.matrix([0] * len(indices))
                size = len(indices)
                for step, step_result in zip(model.steps, result.steps):
                    if parameter.kind == "decay_energy":
                        # the inventory does not change
                        n = mpmath.expm(mpmath.matrix((m.T * step.dt).tolist())) * n
                    else:
                        big = mpmath.zeros(2 * size, 2 * size)
                        for i in range(size):
                            for j in range(size):
                                big[i, j] = m.T[i, j] * step.dt
                                big[i + size, j + size] = m.T[i, j] * step.dt
                                big[i, j + size] = e.T[i, j] * step.dt
                        both = mpmath.expm(big) * mpmath.matrix(list(dn) + list(n))
                        dn = mpmath.matrix([both[i] for i in range(size)])
                        n = mpmath.matrix([both[i + size] for i in range(size)])
                    atoms = np.array([float(x) for x in n])
                    d_atoms = np.array([float(x) for x in dn])
                    sigma = parameter.relative_uncertainty
                    expected = {
                        "activity": abs(lam @ d_atoms + d_lambda @ atoms) * sigma,
                        "heat": abs(heat_per_atom @ d_atoms + (d_lambda / np.where(lam > 0, lam, 1)) @ (heat_per_atom * atoms)
                                    + d_heat_energy @ atoms) * sigma}
                    for name in names:
                        expected[name] = abs(d_atoms[position[nis.data.ALL_ZAIS().index(zai(name))]]) * sigma
                    budgets = {"activity": step_result.activity_budget, "heat": step_result.heat_budget}
                    budgets.update(step_result.nuclide_budgets)
                    scales = {"activity": step_result.activity.value, "heat": step_result.heat.value}
                    for response, value in expected.items():
                        got = {c.name: math.sqrt(c.variance) for c in budgets[response]}.get(parameter.name, 0.0)
                        # CRAM48 is accurate to ~1e-14 of the largest value of the solution
                        scale = scales.get(response, atoms.max())
                        self.assertLess(abs(got - value), 1e-9 * value + 1e-12 * scale * sigma,
                                        msg=f"{parameter.name}, {response}: {got} != {value}")


def _pair_samples(parameters, index: int, h: float) -> np.ndarray:
    """2 samples that change only parameter index, by the factors 1+h and 1-h"""
    s = np.log1p(np.array([p.relative_uncertainty for p in parameters]) ** 2)
    z = np.tile(np.sqrt(s) / 2, (2, 1))
    for row, factor in enumerate((1 + h, 1 - h)):
        z[row, index] = (math.log(factor) + s[index] / 2) / math.sqrt(s[index])
    return z


class MonteCarloTests(unittest.TestCase):
    def test_lognormal_half_life_is_exact(self) -> None:
        data = core.DecayData()
        half_life = 3.888e8
        h3 = core.DecayNuclide(half_life=half_life, modes=[core.DecayMode(1, 1.0)])
        h3.half_life_uncertainty = 0.2 * half_life
        data[zai("H3")] = h3
        model = core.BasicModel()
        model.nuclides = {"H3": 1e20}
        model.steps = [core.TimeStep(4 * half_life)]
        options = unc.Options()
        options.samples = 4000
        # a fixed seed, so the test always has the same samples
        options.seed = 1
        result = unc.propagate_monte_carlo(model, data, options=options)
        estimate = result.steps[0].nuclides["H3"]
        # the exact moments of N = N0 exp(-ln2 t/(T f)), f lognormal with mean 1 and relative std 0.2
        s2 = math.log1p(0.2 ** 2)
        z, weights = np.polynomial.hermite_e.hermegauss(80)
        values = 1e20 * np.exp(-math.log(2) * 4 / np.exp(math.sqrt(s2) * z - s2 / 2))
        weights = weights / weights.sum()
        mean = weights @ values
        std = math.sqrt(weights @ values ** 2 - mean ** 2)
        self.assertLess(abs(estimate.std - std), 4 * estimate.std_error)
        self.assertLess(abs(estimate.mean - mean), 4 * estimate.std / math.sqrt(options.samples))
        # far from linear: the mean is not the nominal value
        self.assertGreater(estimate.mean / estimate.value, 1.02)
        self.assertLess(estimate.lower, estimate.value)
        self.assertGreater(estimate.upper, estimate.value)

    def test_correlated_reactions(self) -> None:
        """correlated reactions: Monte Carlo gives the variance of the sandwich rule (small uncertainties)"""
        model, decay, reactions = co59_problem()
        g, n2n = unc.ReactionKey(zai("Co59"), 102), unc.ReactionKey(zai("Co59"), 16)
        for rho in (-0.6, 0.8):
            covariances = [unc.relative_uncertainty(g, 0.03), unc.relative_uncertainty(n2n, 0.08),
                           unc.ReactionCovariance(g, n2n, [], np.array([[rho * 0.03 * 0.08]]))]
            options = unc.Options()
            options.samples = 4000
            options.seed = 1
            linear = unc.propagate_linear(model, decay, reactions, reaction_covariances=covariances, options=options)
            mc = unc.propagate_monte_carlo(model, decay, reactions, reaction_covariances=covariances, options=options)
            for name in ("Co59", "Co60", "Co58"):
                lin, est = linear.steps[0].nuclides[name], mc.steps[0].nuclides[name]
                self.assertLess(abs(est.std - lin.std), 4 * est.std_error + 0.01 * lin.std, msg=f"{name} rho={rho}")

    def test_sobol_sampling(self) -> None:
        model, decay, reactions = co59_problem()
        options = unc.Options()
        options.default_reaction_uncertainty = 0.05
        options.samples = 512
        options.sampling = "sobol"
        options.seed = 1
        linear = unc.propagate_linear(model, decay, reactions, options=options)
        mc = unc.propagate_monte_carlo(model, decay, reactions, options=options)
        self.assertEqual(mc.samples, 512)
        self.assertEqual(mc.seed, 1)
        lin, est = linear.steps[0].nuclides["Co60"], mc.steps[0].nuclides["Co60"]
        self.assertLess(abs(est.std / lin.std - 1.0), 0.02)

    def test_same_derivatives_as_linear(self) -> None:
        """For each parameter of each kind, 2 samples (+h, -h) give the derivative of each result by central
        differences: the same as the linear method, so both change the data in the same way."""
        model, decay, reactions, yields, covariances = activation_problem()
        sf_yields = add_spontaneous_fission(model, decay)
        options = unc.Options()
        options.flux_uncertainty = 0.05
        options.budget_size = 10000
        options.budget_nuclides = ["Co60", "Co60m", "Co58", "Co61", "Cs137", "I135", "Sr90", "Ra224", "Bi212",
                                   "Cf252"]
        options.threads = 1
        kwargs = dict(reaction_data=reactions, fission_yields=yields, sf_yields=sf_yields,
                      reaction_covariances=covariances, options=options)
        linear = unc.propagate_linear(model, decay, **kwargs)
        kinds = {p.kind for p in linear.parameters}
        self.assertEqual(kinds, {"half_life", "branching_ratio", "decay_energy", "reaction", "fission_yield",
                                 "sf_yield", "flux"})
        h = 1e-4
        for index, parameter in enumerate(linear.parameters):
            pair = unc.propagate_monte_carlo(model, decay, normal_samples=_pair_samples(linear.parameters, index, h),
                                             **kwargs)
            for lin_step, mc_step in zip(linear.steps, pair.steps):
                largest = max(e.value for e in mc_step.nuclides.values())
                budgets = {"activity": lin_step.activity_budget, "heat": lin_step.heat_budget}
                budgets.update(lin_step.nuclide_budgets)
                results = {"activity": mc_step.activity, "heat": mc_step.heat}
                results.update({n: mc_step.nuclides[n] for n in options.budget_nuclides if n in mc_step.nuclides})
                for response, estimate in results.items():
                    got = {c.name: math.sqrt(c.variance) for c in budgets[response]}.get(parameter.name, 0.0)
                    # the 2 samples are value*(1 +- h*d): their std is sqrt(2)*h*|d|
                    expected = estimate.std / (math.sqrt(2) * h) * parameter.relative_uncertainty
                    # central differences: h^2, and the rounding of CRAM48 (of the value, and ~1e-14 of the largest
                    # value) over h
                    scale = max(abs(estimate.value), 1e-8 * largest)
                    self.assertLess(abs(got - expected), 1e-4 * expected + 1e-12 * scale / h * parameter.relative_uncertainty,
                                    msg=f"{parameter.name}, {response}: {got} != {expected}")


class AgreementTests(unittest.TestCase):
    def test_linear_and_monte_carlo_agree_for_small_uncertainties(self) -> None:
        model, decay, reactions = mini_problem()
        options = unc.Options()
        options.default_reaction_uncertainty = 0.02
        options.flux_uncertainty = 0.01
        options.threshold = 1e10
        options.samples = 1024
        linear = unc.propagate_linear(model, decay, reactions, options=options)
        parameters = unc.uncertain_parameters(model, decay, reactions, options=options)
        self.assertEqual(len(parameters), len(linear.parameters))
        samples = unc.sobol_normal_samples(1024, len(parameters), seed=1)
        mc = unc.propagate_monte_carlo(model, decay, reactions, options=options, normal_samples=samples)
        for lin_step, mc_step in zip(linear.steps, mc.steps):
            for name in ("Co60", "Co58", "Na24", "Mg27", "Al28"):
                if name not in lin_step.nuclides:
                    continue
                lin, est = lin_step.nuclides[name], mc_step.nuclides[name]
                self.assertEqual(lin.value, est.value)
                self.assertGreater(lin.relative_std, 0.01, msg=name)
                # the sampling error and a little non-linearity
                self.assertLess(abs(est.std - lin.std), 4 * est.std_error + 0.01 * lin.std, msg=name)
            for quantity in ("activity", "heat"):
                lin, est = getattr(lin_step, quantity), getattr(mc_step, quantity)
                self.assertLess(abs(est.std - lin.std), 4 * est.std_error + 0.01 * lin.std, msg=quantity)


def co59_problem(mts=(102, 16)):
    """Co59 with (n,g), (n,2n) and (n,a) in a 2 group spectrum, one short step"""
    co59 = zai("Co59")
    bounds = [1e-5, 1.0, 2e7]
    values = {102: [30.0, 0.05, 0.0], 16: [0.0, 0.4, 0.0], 107: [0.0, 0.03, 0.0]}
    reactions = core.ReactionData()
    for mt in mts:
        reactions.append(core.CrossSection(co59, mt, bounds, values[mt]))
    model = core.BasicModel()
    model.nuclides = {"Co59": 1e22}
    model.spectrum = core.Spectrum(bounds, [3e12, 1e12])
    model.steps = [core.TimeStep(1e5)]
    return model, core.DecayData(), reactions


class SeedTests(unittest.TestCase):
    def test_a_random_seed_by_default(self) -> None:
        """with no seed each run has other samples, and the seed of the result repeats a run"""
        model, data = thorium_model(), thorium_chain()
        options = unc.Options()
        options.samples = 8
        self.assertIsNone(options.seed)
        for sampling in ("lhs", "random"):
            options.sampling = sampling
            first, second = (unc.propagate_monte_carlo(model, data, options=options) for _ in range(2))
            self.assertIsNotNone(first.seed)
            self.assertNotEqual(first.seed, second.seed)
            self.assertNotEqual(first.steps[-1].activity.std, second.steps[-1].activity.std)
            options.seed = first.seed
            again = unc.propagate_monte_carlo(model, data, options=options)
            self.assertEqual(again.seed, first.seed)
            self.assertEqual(again.steps[-1].activity.std, first.steps[-1].activity.std)
            options.seed = None
        # no seed for the linear method and for samples that are given
        self.assertIsNone(unc.propagate_linear(model, data, options=options).seed)
        n_params = len(unc.uncertain_parameters(model, data, options=options))
        given = unc.propagate_monte_carlo(model, data, options=options, normal_samples=np.zeros((2, n_params)))
        self.assertIsNone(given.seed)


class ThresholdTests(unittest.TestCase):
    def test_a_nuclide_at_the_threshold_is_in_the_results(self) -> None:
        # as core.filter_nuclides (the values only results): the nuclides with the threshold or more atoms
        model, data = thorium_model(), thorium_chain()
        for propagate in (unc.propagate_linear, unc.propagate_monte_carlo):
            options = unc.Options()
            options.samples = 4
            # the same samples in each run
            options.seed = 1
            name, estimate = next(iter(propagate(model, data, options=options).steps[-1].nuclides.items()))
            options.threshold = estimate.value
            self.assertIn(name, propagate(model, data, options=options).steps[-1].nuclides, msg=propagate.__name__)
            options.threshold = math.nextafter(estimate.value, math.inf)
            self.assertNotIn(name, propagate(model, data, options=options).steps[-1].nuclides, msg=propagate.__name__)


class ValidationTests(unittest.TestCase):
    """covariance data that is not correct stops with ValueError, data that is not used gives a warning"""

    def parameters(self, covariances, mts=(102, 16)):
        model, decay, reactions = co59_problem(mts)
        return unc.uncertain_parameters(model, decay, reactions, reaction_covariances=covariances)

    def test_a_pair_given_2_times(self) -> None:
        g, n2n = unc.ReactionKey(zai("Co59"), 102), unc.ReactionKey(zai("Co59"), 16)
        with self.assertRaisesRegex(ValueError, "2 times"):
            self.parameters([unc.relative_uncertainty(g, 0.03), unc.relative_uncertainty(g, 0.04)])
        with self.assertRaisesRegex(ValueError, "2 times"):
            self.parameters([unc.relative_uncertainty(g, 0.03), unc.relative_uncertainty(n2n, 0.08),
                             unc.ReactionCovariance(g, n2n, [], np.array([[0.0001]])),
                             unc.ReactionCovariance(n2n, g, [], np.array([[0.0001]]))])

    def test_a_correlation_larger_than_1(self) -> None:
        g, n2n = unc.ReactionKey(zai("Co59"), 102), unc.ReactionKey(zai("Co59"), 16)
        with self.assertRaisesRegex(ValueError, "correlation"):
            self.parameters([unc.relative_uncertainty(g, 0.03), unc.relative_uncertainty(n2n, 0.08),
                             unc.ReactionCovariance(g, n2n, [], np.array([[1.5 * 0.03 * 0.08]]))])

    def test_a_covariance_that_is_not_positive_semi_definite(self) -> None:
        keys = [unc.ReactionKey(zai("Co59"), mt) for mt in (102, 16, 107)]
        covariances = [unc.relative_uncertainty(k, 0.1) for k in keys]
        for (a, b), rho in {(0, 1): 0.9, (0, 2): 0.9, (1, 2): -0.9}.items():
            covariances.append(unc.ReactionCovariance(keys[a], keys[b], [], np.array([[rho * 0.01]])))
        with self.assertRaisesRegex(ValueError, "positive semi-definite"):
            self.parameters(covariances, mts=(102, 16, 107))

    def test_a_negative_variance(self) -> None:
        g = unc.ReactionKey(zai("Co59"), 102)
        with self.assertRaises(ValueError):
            self.parameters([unc.ReactionCovariance(g, g, [], np.array([[-0.01]]))])

    def test_a_covariance_that_is_not_symmetric(self) -> None:
        g = unc.ReactionKey(zai("Co59"), 102)
        with self.assertRaises(ValueError):
            self.parameters([unc.ReactionCovariance(g, g, [1e-5, 1.0, 2e7], np.array([[0.01, 0.002], [0.001, 0.01]]))])

    def test_data_that_is_not_used_gives_a_warning(self) -> None:
        model, decay, reactions = co59_problem()
        covariances = [unc.relative_uncertainty(unc.ReactionKey(zai("Co59"), 102), 0.03),
                       unc.relative_uncertainty(unc.ReactionKey(zai("Fe56"), 102), 0.03)]
        result = unc.propagate_linear(model, decay, reactions, reaction_covariances=covariances)
        self.assertEqual(len(result.parameters), 1)
        self.assertEqual(len(result.warnings), 1)
        self.assertIn("Fe56 (n,g)", result.warnings[0])

    def test_an_empty_covariance(self) -> None:
        # an error, not an abort of the process
        g = unc.ReactionKey(zai("Co59"), 102)
        with self.assertRaisesRegex(ValueError, "no values"):
            self.parameters([unc.ReactionCovariance(g, g, [], np.zeros((0, 0)))])

    def test_a_group_covariance_that_is_not_positive_semi_definite(self) -> None:
        # its group combination can have a negative variance
        g = unc.ReactionKey(zai("Co59"), 102)
        with self.assertRaisesRegex(ValueError, "positive semi-definite"):
            self.parameters([unc.ReactionCovariance(g, g, [1e-5, 0.01, 2e7], np.array([[0.01, -0.5], [-0.5, 1.0]]))])

    def test_option_uncertainties_that_are_not_correct(self) -> None:
        model, decay, reactions = co59_problem()
        for name in ("flux_uncertainty", "default_reaction_uncertainty"):
            for value in (-0.1, math.nan, math.inf):
                options = unc.Options()
                setattr(options, name, value)
                with self.assertRaisesRegex(ValueError, name, msg=f"{name} {value}"):
                    unc.uncertain_parameters(model, decay, reactions, options=options)

    def test_an_unused_covariance_gives_one_warning(self) -> None:
        model, decay, reactions = co59_problem()
        g, n2n = unc.ReactionKey(zai("Co59"), 102), unc.ReactionKey(zai("Co59"), 16)
        covariances = [unc.relative_uncertainty(g, 0.03), unc.ReactionCovariance(g, n2n, [], np.array([[0.0001]]))]
        result = unc.propagate_linear(model, decay, reactions, reaction_covariances=covariances)
        self.assertEqual(len([w for w in result.warnings if "is not used" in w]), 1, msg=result.warnings)

    def test_monte_carlo_with_a_strong_negative_correlation(self) -> None:
        """log(1 + C) of a correct C can be not positive semi-definite: the nearest one, with a warning"""
        model, decay, reactions = co59_problem()
        g, n2n = unc.ReactionKey(zai("Co59"), 102), unc.ReactionKey(zai("Co59"), 16)
        covariances = [unc.relative_uncertainty(g, 0.1), unc.relative_uncertainty(n2n, 0.1),
                       unc.ReactionCovariance(g, n2n, [], np.array([[-0.01]]))]
        linear = unc.propagate_linear(model, decay, reactions, reaction_covariances=covariances)
        options = unc.Options()
        options.samples = 50
        options.seed = 1
        mc = unc.propagate_monte_carlo(model, decay, reactions, reaction_covariances=covariances, options=options)
        self.assertEqual(linear.warnings, [])
        self.assertEqual(len(mc.warnings), 1)
        self.assertIn("(log) is not positive semi-definite", mc.warnings[0])
        self.assertEqual(mc.method, "monte-carlo")

    def test_normal_samples_that_are_not_finite(self) -> None:
        model, data = thorium_model(), thorium_chain()
        n_params = len(unc.uncertain_parameters(model, data))
        z = np.zeros((2, n_params))
        z[1, 0] = math.nan
        with self.assertRaisesRegex(ValueError, "finite"):
            unc.propagate_monte_carlo(model, data, normal_samples=z)

    def test_covariance_groups_that_split_a_cross_section_group(self) -> None:
        """a covariance group bound inside a cross section group takes the part of the rate by lethargy"""
        model, decay, reactions = co59_problem(mts=(102,))
        rates = np.array([3e12 * 30.0, 1e12 * 0.05])
        # 1e-3 eV is 2/5 of the lethargy of the group [1e-5, 1]
        w = np.array([0.4 * rates[0], 0.6 * rates[0] + rates[1]]) / rates.sum()
        cov = np.array([[0.05 ** 2, 0.3 * 0.05 * 0.02], [0.3 * 0.05 * 0.02, 0.02 ** 2]])
        key = unc.ReactionKey(zai("Co59"), 102)
        parameters = unc.uncertain_parameters(model, decay, reactions,
                                              reaction_covariances=[unc.ReactionCovariance(key, key, [1e-5, 1e-3, 2e7], cov)])
        self.assertAlmostEqual(parameters[0].relative_uncertainty, math.sqrt(w @ cov @ w), places=12)


class ReactionFileTests(unittest.TestCase):
    """the CSV file of reaction uncertainties (the same reader as the nis program)"""

    def read(self, text: str):
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            path = f"{directory}/reactions.csv"
            with open(path, "w") as f:
                f.write(text)
            return unc.read_reaction_uncertainties(path)

    def test_a_directory(self) -> None:
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "Can not read"):
                unc.read_reaction_uncertainties(directory)

    def test_a_reaction_key_does_not_change(self) -> None:
        # it has a hash, so it is read only
        key = unc.ReactionKey(zai("Co59"), 102)
        with self.assertRaises(AttributeError):
            key.mt_number = 16
        self.assertEqual(len({key, unc.ReactionKey(zai("Co59"), 102)}), 1)

    def test_a_correct_file(self) -> None:
        covariances = self.read("target,mt,relative_uncertainty\n# a comment\n\nCo59,102,0.05\n Fe56 , 5 , 0.2 , Mn54 \n"
                                "Co59,4,0.1,Co59m\n")
        self.assertEqual([(c.first.parent_zai, c.first.mt_number, c.first.product_zai) for c in covariances],
                         [(zai("Co59"), 102, 0), (zai("Fe56"), 5, zai("Mn54")), (zai("Co59"), 4, zai("Co59m"))])
        self.assertAlmostEqual(covariances[1].relative_covariance[0][0], 0.04)

    def test_lines_that_are_not_correct(self) -> None:
        cases = {"Co59,102": "give target", "Xx59,102,0.1": "unknown target", "Co59,999,0.1": "not a reaction",
                 "Co59,1e2,0.1": "whole number", "Co59,5,0.1": "need the product", "Co59,102,0.1,Co60": "only MT=4",
                 "Co59,4,0.1,Co60": "isomer of the target", "Co59,102,abc": "must be a number",
                 "Co59,102,0.1x": "must be a number", "Co59,102,nan": "must be a number",
                 "Co59,102,-0.1": "not be negative", "Fe56,5,0.1,Xx1": "unknown product"}
        for line, message in cases.items():
            with self.assertRaisesRegex(ValueError, f"line 2: .*{message}", msg=line):
                self.read(f"Co58,102,0.1\n{line}\n")

    def test_a_reaction_2_times(self) -> None:
        with self.assertRaisesRegex(ValueError, "line 3: Co59 \\(n,g\\) is also on line 1"):
            self.read("Co59,102,0.1\nCo59,16,0.1\nCo59,102,0.2\n")


class ProgramTests(unittest.TestCase):
    """the nis program and the benchmark engines give the same uncertainties as nispy"""

    DECK = ROOT / "benchmarks" / "fns" / "Co" / "2000exp_5min.inp"

    @staticmethod
    def run_deck(section: str = ""):
        """runs the nis program on DECK with this uncertainty section (none: the deck as it is)"""
        import subprocess
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / "deck.inp"
            text = ProgramTests.DECK.read_text()
            deck.write_text(text.rstrip("\n") + "\n\nuncertainty\n" + section if section else text)
            command = [str(NIS_BIN), "-d", MINI_DIR / "decay.dec", "-r", MINI_DIR / "reactions.reac", "-i", deck]
            return subprocess.run([str(c) for c in command], capture_output=True, text=True)

    @unittest.skipUnless(NIS_BIN.exists(), f"needs the nis program ({NIS_BIN}), build it with CMake or give NIS_BIN")
    def test_nis_program_and_engines(self) -> None:
        import tempfile
        from nisbench import load_benchmark
        from nisbench.engines import NuclearData, Uncertainty, parse_nis_output, run

        result = self.run_deck("    method linear\n    flux 0.02\n    default_reaction 0.05\n    # a comment\n"
                               "    reaction Co59 107 0.1\n    reaction Co59 16 0.03\n    budget 3\n")
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        output = result.stdout
        self.assertIn("activity_budget\n    ", output)
        self.assertIn(" Co59 (n,a)\n", output)

        with tempfile.TemporaryDirectory() as directory:
            reactions_csv = Path(directory) / "reactions.csv"
            reactions_csv.write_text("target,mt,relative_uncertainty\nCo59,107,0.1\n# a comment\nCo59,16,0.03\n")
            uncertainty = Uncertainty(method="linear", flux=0.02, default_reaction=0.05, reaction_file=reactions_csv)
            case = next(c for c in load_benchmark(ROOT / "benchmarks" / "fns").cases if c.name == "Co/2000exp_5min")
            data = NuclearData(decay=MINI_DIR / "decay.dec", reaction=MINI_DIR / "reactions.reac")
            by_engine = {engine: list(run([case], data, engine, NIS_BIN, 1, uncertainty))[0]
                         for engine in ("nispy", "nis")}
            # with no uncertainty, the nis engine gives the values only
            plain = list(run([case], data, "nis", NIS_BIN, 1, None))[0]
        from_output = parse_nis_output(output)
        self.assertEqual(len(from_output), len(case.steps))
        for program, nispy_step, nis_step, plain_step in zip(from_output, by_engine["nispy"], by_engine["nis"], plain):
            self.assertFalse(any(key.endswith("_std") for key in plain_step))
            for quantity in ("decay_heat", "activity", "gamma_heat"):
                self.assertGreater(program[quantity + "_std"], 0.0)
                self.assertEqual(plain_step[quantity], program[quantity])
                for other in (nispy_step, nis_step):
                    # the program prints 6 digits
                    self.assertAlmostEqual(other[quantity + "_std"] / program[quantity + "_std"], 1.0, places=5)

    @unittest.skipUnless(NIS_BIN.exists(), f"needs the nis program ({NIS_BIN}), build it with CMake or give NIS_BIN")
    def test_nis_program_default_and_none(self) -> None:
        import re
        # no section: the values only, the same output as before the uncertainties
        plain = self.run_deck()
        self.assertEqual(plain.returncode, 0, msg=plain.stderr)
        self.assertNotIn("uncertainty", plain.stdout)
        # a section with no method: the linear method, the standard deviation after each value
        linear = self.run_deck("    flux 0.0\n")
        self.assertEqual(linear.returncode, 0, msg=linear.stderr)
        self.assertTrue(linear.stdout.startswith("uncertainty\n    method linear\n"))
        # method none: the values only, the same values
        none = self.run_deck("    method none\n")
        self.assertEqual(none.returncode, 0, msg=none.stderr)
        self.assertEqual(none.stdout, plain.stdout)
        values = re.compile(r"^    (\S+) (\S+)(?: \S+)?$", re.MULTILINE)
        self.assertEqual(values.findall(linear.stdout.split("step 1", 1)[1]),
                         values.findall(none.stdout.split("step 1", 1)[1]))
        self.assertTrue(all(len(line.split()) == 2 for line in none.stdout.splitlines() if line.startswith("    ")))

    @unittest.skipUnless(NIS_BIN.exists(), f"needs the nis program ({NIS_BIN}), build it with CMake or give NIS_BIN")
    def test_nis_program_adjoint(self) -> None:
        from nisbench.engines import parse_nis_output
        section = "    reaction Co59 102 0.1\n    flux 0.05\n"
        forward = self.run_deck(section)
        adjoint = self.run_deck(section + "    derivatives adjoint\n")
        self.assertEqual(adjoint.returncode, 0, msg=adjoint.stderr)
        self.assertIn("    derivatives adjoint\n", adjoint.stdout)
        # the nuclides have the values only, the totals have the same standard deviation
        nuclides = adjoint.stdout.split("step 1", 1)[1].split("activity", 1)[0]
        self.assertTrue(all(len(line.split()) == 2 for line in nuclides.splitlines() if line.startswith("    ")))
        for a, f in zip(parse_nis_output(adjoint.stdout), parse_nis_output(forward.stdout)):
            self.assertEqual(a.keys(), f.keys())
            for key in a:
                self.assertAlmostEqual(a[key], f[key], delta=1e-5 * abs(f[key]), msg=key)
        self.assertIn("warning: derivatives is only for the uncertainty method linear",
                      self.run_deck("    method monte-carlo\n    samples 4\n    derivatives adjoint\n").stderr)
        bad = self.run_deck("    derivatives reverse\n")
        self.assertEqual(bad.returncode, 2)
        self.assertRegex(bad.stderr, "derivatives must be one of forward, adjoint, not reverse")

    @unittest.skipUnless(NIS_BIN.exists(), f"needs the nis program ({NIS_BIN}), build it with CMake or give NIS_BIN")
    def test_nis_program_seed(self) -> None:
        import re
        section = "    method monte-carlo\n    samples 4\n    reaction Co59 107 0.1\n"
        # no seed: a random seed, which the output gives, and the same seed gives the same results
        first = self.run_deck(section)
        self.assertEqual(first.returncode, 0, msg=first.stderr)
        seed = re.search(r"^    samples 4\n    seed (\d+)$", first.stdout, re.MULTILINE).group(1)
        again = self.run_deck(section + f"    seed {seed}\n")
        self.assertEqual(again.returncode, 0, msg=again.stderr)
        self.assertEqual(again.stdout, first.stdout)
        self.assertNotEqual(self.run_deck(section).stdout, first.stdout)

    def test_engine_reaction_csv(self) -> None:
        import tempfile
        from nisbench.engines import _csv_reactions, _deck_error
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "reactions.csv"
            # a comma at the end gives no empty field, as the CSV reader of nispy
            path.write_text("target,mt,relative_uncertainty,product\nCo59,102,0.05,\nFe56, 5, 0.2, Mn54\n")
            self.assertEqual(_csv_reactions(path), [["Co59", "102", "0.05"], ["Fe56", "5", "0.2", "Mn54"]])
            # a field that is empty or has a space would be read differently on a reaction line of the deck
            for line in ("Co59,,102,0.05", "Co 59,102,0.05"):
                path.write_text(line + "\n")
                with self.assertRaisesRegex(ValueError, "line 1: a field is empty or has a space"):
                    _csv_reactions(path)
        # the seed only if it is given (no seed: the nis program uses a random seed)
        from nisbench.engines import Uncertainty, uncertainty_section
        self.assertNotIn("seed", uncertainty_section(Uncertainty(method="monte-carlo")))
        self.assertIn("    seed 7\n", uncertainty_section(Uncertainty(method="monte-carlo", seed=7)))
        # the deck of the engine is temporary, so the error has the text of the line
        self.assertEqual(_deck_error("input line 2: give reaction", "dt 1\n    reaction Co59 102\n"),
                         "input line 2 (reaction Co59 102): give reaction")

    @unittest.skipUnless(NIS_BIN.exists(), f"needs the nis program ({NIS_BIN}), build it with CMake or give NIS_BIN")
    def test_nis_program_errors_and_warnings(self) -> None:
        errors = {"    reaction Co59 107 0.1\n    reaction Co59 107 0.2\n":
                      r"input line \d+: Co59 \(n,a\) is also on line \d+",
                  "    reaction Co59 107\n": r"input line \d+: give reaction <target>",
                  "    metod linear\n": "unknown uncertainty setting metod",
                  "    method quick\n": "method must be one of linear, monte-carlo, none, not quick",
                  "    samples 1\n": "samples must be a whole number from 2 to 1000000",
                  "    flux -0.1\n": "flux must be a number that is not negative",
                  "    flux 0.1\n    flux 0.2\n": "flux is given two times",
                  "    budget\n": "budget needs one value"}
        for section, message in errors.items():
            bad = self.run_deck(section)
            self.assertEqual(bad.returncode, 2, msg=section)
            self.assertRegex(bad.stderr, message)

        ignored = self.run_deck("    method monte-carlo\n    samples 4\n    budget 3\n"
                                "    reaction Co59 107 0.1\n    reaction Fe56 102 0.1\n")
        self.assertEqual(ignored.returncode, 0, msg=ignored.stderr)
        self.assertIn("warning: budget is only for the uncertainty method linear", ignored.stderr)
        self.assertIn("warning: The uncertainty of Fe56 (n,g) is not used", ignored.stderr)
        linear = self.run_deck("    reaction Co59 107 0.1\n    samples 4\n")
        self.assertIn("warning: samples, seed and sampling are only for the uncertainty method monte-carlo",
                      linear.stderr)
        none = self.run_deck("    method none\n    flux 0.1\n")
        self.assertIn("warning: the uncertainty method is none", none.stderr)


if __name__ == "__main__":
    unittest.main()
