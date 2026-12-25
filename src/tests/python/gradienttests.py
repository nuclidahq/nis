"""
Tests for the gradients in python (compute_model_gradient, compute_steps_gradient, solver_cram48_gradient),
with data made by hand. Each gradient is compared with a finite difference. No data files are needed.
"""

import math
import unittest

import numpy as np
import scipy.sparse

import nispy as nis

core = nis.core

CO59 = 270590
CO60 = 270600
HG196 = 801960
HG198 = 801980
HG197 = 801970
AU197 = 791970

HG197_HALF_LIFE = 64.14*3600.0
CO60_HALF_LIFE = 1.663415e8

BOUNDS = [1e-5, 1.0, 1e5, 2e7]


def decay_data():
    d = core.DecayData()
    # Hg197 -> Au197 by electron capture (beta+/EC)
    d[HG197] = core.DecayNuclide(half_life=HG197_HALF_LIFE, modes=[core.DecayMode(2.0, 1.0)])
    d[CO60] = core.DecayNuclide(half_life=CO60_HALF_LIFE, modes=[core.DecayMode(1.0, 1.0)])
    return d


def reaction_data():
    """the two routes to gold: Hg196 (n,g) Hg197 (slow neutrons), Hg198 (n,2n) Hg197 (fast neutrons)"""
    r = core.ReactionData()
    r.append(core.CrossSection(HG196, 102, [1e-5, 0.5, 1e4, 1e6, 2e7], [3000.0, 100.0, 0.5, 0.05, 0.05]))
    r.append(core.CrossSection(HG198, 16, [1e-5, 1e6, 1e7, 2e7], [0.0, 0.0, 2.0, 2.0]))
    r.append(core.CrossSection(CO59, 102, [1e-5, 1e5, 2e7], [20.0, 0.1, 0.1]))
    return r


def model(spectrum_values, steps, nuclides=None):
    m = core.BasicModel()
    m.nuclides = nuclides or {"Hg196": 1.5e19, "Hg198": 1e21, "Co59": 1e20}
    m.spectrum = core.Spectrum(BOUNDS, spectrum_values)
    m.steps = steps
    m.dt = steps[0].dt
    return m


def J(m, weights, data=None, total=None):
    data = data if data is not None else reaction_data()
    mat = core.reaction_mat(data, m.spectrum)
    results = core.compute_steps(m, core.decay_mat(decay_data()), mat, total)
    return float(np.dot(weights, core.vector_from_inventory(results[-1].nuclides)))


SPECTRUM = [1e12, 1e12, 5e12]
STEPS = [core.TimeStep(5*86400.0, 1e17), core.TimeStep(30*86400.0, 0.0)]


class GradientTest(unittest.TestCase):

    def setUp(self):
        self.weights = core.vector_from_inventory({"Au197": 1.0})

    def test_cram48_gradient(self):
        decay = core.decay_mat(decay_data())
        n0 = core.vector_from_inventory({"Hg197": 1e20})
        g = core.solver_cram48_gradient(decay, n0, HG197_HALF_LIFE, self.weights)
        # half of the Hg197 is gold after one half-life
        self.assertAlmostEqual(g.value/1e20, 0.5, delta=1e-12)
        # the same steps as solver_cram48, but another order of the nuclides in the LU, so not the same rounding
        np.testing.assert_allclose(g.nt, core.solver_cram48(decay, n0, HG197_HALF_LIFE), rtol=1e-13, atol=0)
        # dJ/ddt = lambda Hg197(t)
        lam = math.log(2.0)/HG197_HALF_LIFE
        self.assertAlmostEqual(g.d_dt/(lam*0.5e20), 1.0, delta=1e-10)
        # the gradient matrix is a scipy sparse matrix with the pattern of the decay matrix
        self.assertEqual(g.d_mat.nnz, decay.nnz)

    def test_model_gradient_is_the_same_as_compute_steps(self):
        m = model(SPECTRUM, STEPS)
        g = core.compute_model_gradient(m, core.decay_mat(decay_data()), reaction_data(), self.weights)
        self.assertAlmostEqual(g.steps.value/J(m, self.weights), 1.0, delta=1e-12)
        self.assertEqual(len(g.d_spectrum), len(SPECTRUM))
        self.assertEqual(len(g.d_xs_values), len(reaction_data()))
        self.assertEqual(len(g.steps.nt), len(STEPS))

    def test_forward_is_backward(self):
        # the inventory is linear in the start atoms, so the forward result w . n(end) and the backward (adjoint)
        # result dJ/dn0 . n0 are the same number, for any weights: the dot-product test of an adjoint
        m = model(SPECTRUM, STEPS + [core.TimeStep(1e7, 1e17)])
        n0 = np.asarray(core.vector_from_inventory(m.nuclides))
        for seed in range(3):
            weights = np.random.default_rng(seed).random(len(n0))
            # the sink too: it is set to 0 between the steps, and the adjoint must do the same
            g = core.compute_model_gradient(m, core.decay_mat(decay_data()), reaction_data(), weights)
            self.assertAlmostEqual(np.dot(g.steps.d_n0, n0)/g.steps.value, 1.0, delta=1e-13)
            self.assertAlmostEqual(g.steps.value/J(m, weights), 1.0, delta=1e-12)

    def test_the_sink_between_the_steps(self):
        # The sink is set to 0 between the steps, so J = the atoms in the sink at the end counts only the decays of
        # the last step: n0 exp(-lambda t1) (1 - exp(-lambda t2)). The adjoint must set it to 0 too.
        size = len(core.vector_from_inventory({}))
        co60, sink = core.vector_from_inventory({"Co60": 1.0}).argmax(), size - 1
        lam, t1, t2 = 1e-8, 2e7, 3e7
        decay_mat = scipy.sparse.csc_matrix(([-lam, lam], ([co60, co60], [co60, sink])), shape=(size, size))
        m = core.BasicModel()
        m.nuclides = {"Co60": 1e20}
        m.steps = [core.TimeStep(t1), core.TimeStep(t2)]
        m.dt = t1
        weights = np.zeros(size)
        weights[sink] = 1.0
        for reachable_only in (False, True):
            g = core.compute_steps_gradient(m, decay_mat, weights, reachable_only=reachable_only)
            expected = math.exp(-lam*t1)*(1 - math.exp(-lam*t2))
            self.assertAlmostEqual(g.value/(1e20*expected), 1.0, delta=1e-12)
            self.assertAlmostEqual(g.d_n0[co60]/expected, 1.0, delta=1e-12)
            self.assertEqual(g.d_n0[sink], 0.0)
            # the decays to the sink in the first step are not in J
            self.assertAlmostEqual(g.d_dt[0]/(-lam*1e20*expected), 1.0, delta=1e-10)

    def test_reaction_pattern(self):
        # a given reaction pattern gives the same results as the pattern made in the call
        m = model(SPECTRUM, STEPS)
        decay_mat = core.decay_mat(decay_data())
        made_here = core.compute_model_gradient(m, decay_mat, reaction_data(), self.weights)
        given = core.compute_model_gradient(m, decay_mat, reaction_data(), self.weights,
                                            reaction_pattern=core.reaction_mat_pattern(reaction_data()))
        self.assertEqual(given.steps.value, made_here.steps.value)
        np.testing.assert_array_equal(given.d_spectrum, made_here.d_spectrum)
        for a, b in zip(given.d_xs_values, made_here.d_xs_values):
            np.testing.assert_array_equal(a, b)

    def test_reachable_only(self):
        # only the nuclides that are needed are solved: the same results, and dJ/dn0 is the same for the start atoms
        m = model(SPECTRUM, STEPS)
        decay_mat = core.decay_mat(decay_data())
        full = core.compute_model_gradient(m, decay_mat, reaction_data(), self.weights)
        reduced = core.compute_model_gradient(m, decay_mat, reaction_data(), self.weights, reachable_only=True)
        self.assertAlmostEqual(reduced.steps.value/full.steps.value, 1.0, delta=1e-13)
        np.testing.assert_allclose(reduced.steps.d_dt, full.steps.d_dt, rtol=1e-10)
        np.testing.assert_allclose(reduced.steps.d_flux, full.steps.d_flux, rtol=1e-10)
        np.testing.assert_allclose(reduced.d_spectrum, full.d_spectrum, rtol=1e-10)
        for a, b in zip(reduced.d_xs_values, full.d_xs_values):
            np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-12*abs(full.steps.value))
        start = np.flatnonzero(np.asarray(core.vector_from_inventory(m.nuclides)))
        np.testing.assert_allclose(np.asarray(reduced.steps.d_n0)[start], np.asarray(full.steps.d_n0)[start],
                                   rtol=1e-10)

    def test_fields_are_converted_once(self):
        # a full library has about 90000 cross sections: a new conversion at each read makes a loop take hours
        m = model(SPECTRUM, STEPS)
        g = core.compute_model_gradient(m, core.decay_mat(decay_data()), reaction_data(), self.weights)
        self.assertIs(g.d_xs_values, g.d_xs_values)
        self.assertIsInstance(g.d_xs_values[0], np.ndarray)
        self.assertIs(g.d_xs_scale, g.d_xs_scale)
        np.testing.assert_allclose(g.d_xs_scale, [np.dot(d, xs.values) for d, xs in zip(g.d_xs_values, reaction_data())],
                                   rtol=1e-14, atol=0)
        self.assertIs(g.d_spectrum, g.d_spectrum)
        self.assertIs(g.steps, g.steps)
        self.assertIs(g.steps.d_reaction_mat, g.steps.d_reaction_mat)
        self.assertIs(g.steps.d_flux, g.steps.d_flux)

    def test_spectrum_gradient(self):
        m = model(SPECTRUM, STEPS)
        g = core.compute_model_gradient(m, core.decay_mat(decay_data()), reaction_data(), self.weights)
        for k in range(len(SPECTRUM)):
            h = 1e-5*SPECTRUM[k]
            up, down = list(SPECTRUM), list(SPECTRUM)
            up[k] += h
            down[k] -= h
            fd = (J(model(up, STEPS), self.weights) - J(model(down, STEPS), self.weights))/(2*h)
            self.assertAlmostEqual(g.d_spectrum[k]/fd, 1.0, delta=1e-5, msg=f"group {k}")
        # with a flux, the spectrum is normalised: no change along the spectrum itself
        along = sum(d*s for d, s in zip(g.d_spectrum, SPECTRUM))
        self.assertLess(abs(along), 1e-8*g.steps.value)

    def test_cross_section_gradient(self):
        m = model(SPECTRUM, STEPS)
        data = reaction_data()
        g = core.compute_model_gradient(m, core.decay_mat(decay_data()), data, self.weights)
        # Hg198 (n,2n) above 10 MeV
        values = list(data[1].values)
        h = 1e-3*values[2]
        data[1].values = values[:2] + [values[2] + h] + values[3:]
        up = J(m, self.weights, data)
        data[1].values = values[:2] + [values[2] - h] + values[3:]
        down = J(m, self.weights, data)
        self.assertAlmostEqual(g.d_xs_values[1][2]/((up - down)/(2*h)), 1.0, delta=1e-5)
        # Co59 does not make gold
        self.assertTrue(all(v == 0.0 for v in g.d_xs_values[2]))

    def test_flux_and_time_gradient(self):
        m = model(SPECTRUM, STEPS)
        g = core.compute_model_gradient(m, core.decay_mat(decay_data()), reaction_data(), self.weights)
        # more flux in the irradiation makes more gold
        self.assertGreater(g.steps.d_flux[0], 0.0)
        flux = STEPS[0].flux
        h = 1e-5*flux
        up = model(SPECTRUM, [core.TimeStep(STEPS[0].dt, flux + h), STEPS[1]])
        down = model(SPECTRUM, [core.TimeStep(STEPS[0].dt, flux - h), STEPS[1]])
        fd = (J(up, self.weights) - J(down, self.weights))/(2*h)
        self.assertAlmostEqual(g.steps.d_flux[0]/fd, 1.0, delta=1e-5)
        # a longer cooling makes more gold, at the decay rate of the Hg197 left
        lam = math.log(2.0)/HG197_HALF_LIFE
        hg197 = g.steps.nt[-1][core.vector_from_inventory({"Hg197": 1.0}).argmax()]
        self.assertAlmostEqual(g.steps.d_dt[1]/(lam*hg197), 1.0, delta=1e-8)

    def test_steps_gradient_with_a_reaction_matrix(self):
        m = model(SPECTRUM, STEPS)
        mat = core.reaction_mat(reaction_data(), m.spectrum)
        g = core.compute_steps_gradient(m, core.decay_mat(decay_data()), self.weights, mat)
        full = core.compute_model_gradient(m, core.decay_mat(decay_data()), reaction_data(), self.weights)
        self.assertAlmostEqual(g.value/full.steps.value, 1.0, delta=1e-12)
        self.assertAlmostEqual(g.d_flux[0]/full.steps.d_flux[0], 1.0, delta=1e-10)

    def test_reaction_mat_gradient_and_pattern(self):
        m = model(SPECTRUM, STEPS)
        full = core.compute_model_gradient(m, core.decay_mat(decay_data()), reaction_data(), self.weights)
        rg = core.reaction_mat_gradient(reaction_data(), m.spectrum, full.steps.d_reaction_mat)
        self.assertEqual(len(rg.d_xs_values), len(reaction_data()))
        pattern = core.reaction_mat_pattern(reaction_data())
        self.assertGreater(pattern.nnz, 0)
        self.assertEqual(abs(pattern).sum(), 0.0)

    def test_decay_only(self):
        m = core.BasicModel()
        m.nuclides = {"Hg197": 1e20}
        m.steps = [core.TimeStep(HG197_HALF_LIFE)]
        m.dt = HG197_HALF_LIFE
        g = core.compute_model_gradient(m, core.decay_mat(decay_data()), reaction_data(), self.weights)
        self.assertEqual(len(g.d_spectrum), 0)
        self.assertAlmostEqual(g.steps.value/1e20, 0.5, delta=1e-12)


if __name__ == "__main__":
    unittest.main()


def load_gold_example():
    """examples/python/gold.py as a module"""
    import importlib.util
    import pathlib
    path = pathlib.Path(__file__).resolve().parents[3]/"examples"/"python"/"gold.py"
    spec = importlib.util.spec_from_file_location("gold_example", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class GoldExampleTest(unittest.TestCase):
    """the gold example (examples/python/gold.py) with the hand-made data above"""

    def setUp(self):
        self.gold = load_gold_example()
        self.problem = self.gold.GoldProblem(core.decay_mat(decay_data()), reaction_data(), mass_g=1000.0,
                                             flux=1e18, irradiation=5*86400.0, cooling=30*86400.0)
        bounds = np.array(self.gold.BOUNDS)
        flat = np.log(bounds[1:]/bounds[:-1])
        self.flat = flat/flat.sum()

    def test_spectrum_gradient(self):
        g = self.problem.gradient(self.flat)
        self.assertAlmostEqual(g.steps.value, self.problem.value(self.flat), delta=1e-10*g.steps.value)
        h = 1e-6
        for k in [0, 10, self.gold.N_GROUPS - 1]:
            up, down = self.flat.copy(), self.flat.copy()
            up[k] += h
            down[k] -= h
            fd = (self.problem.value(up) - self.problem.value(down))/(2*h)
            self.assertAlmostEqual(g.d_spectrum[k]/fd, 1.0, delta=1e-5)

    def test_optimise(self):
        # L-BFGS-B never returns a point worse than its start, so these do not depend on how far it gets
        start = self.problem.value(self.flat)
        best = self.gold.optimise(self.problem, self.flat)
        self.assertAlmostEqual(best.x.sum(), 1.0, delta=1e-12)
        self.assertTrue(np.all(best.x >= 0.0))
        self.assertGreater(self.problem.value(best.x), start)
        # from each standard spectrum (D-T has groups with no flux)
        for shape in [self.gold.group_flux(self.gold.thermal), self.gold.dt_peak()]:
            best = self.gold.optimise(self.problem, shape)
            self.assertGreaterEqual(self.problem.value(best.x), self.problem.value(shape)*(1.0 - 1e-12))

    def test_optimise_from_no_gold(self):
        # no Hg196, and all the flux below the Hg198 (n,2n) threshold: no gold at the start, J = 0
        problem = self.gold.GoldProblem(core.decay_mat(decay_data()), reaction_data(), mass_g=1000.0,
                                        flux=1e18, irradiation=5*86400.0, cooling=30*86400.0)
        problem.nuclides = {"Hg198": problem.nuclides["Hg198"]}
        start = self.gold.group_flux(self.gold.thermal)
        self.assertEqual(problem.value(start), 0.0)
        # the gradient check and the sensitivities do not divide by 0
        import contextlib
        import io
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.gold.check_gradient(problem, start)
            self.gold.sensitivities(problem, start)
        self.assertIn("no gold is made", out.getvalue())
        best = self.gold.optimise(problem, start)
        # with J / 0 the objective was NaN
        self.assertTrue(np.isfinite(best.fun))
        self.assertTrue(np.all(np.isfinite(best.jac)))
        self.assertTrue(np.all(np.isfinite(best.x)))
        self.assertAlmostEqual(best.x.sum(), 1.0, delta=1e-12)
