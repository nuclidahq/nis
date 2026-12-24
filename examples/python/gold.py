"""
How to make gold from mercury: an inverse design with the gradients of NIS.

Stable gold (Au197) can be made from mercury by neutrons:
    Hg196 (n,g) Hg197 --EC, 64 h--> Au197                (slow neutrons, but Hg196 is only 0.15 % of natural Hg)
    Hg198 (n,2n) Hg197 --EC--> Au197                     (fast neutrons above ~9 MeV, Hg198 is 10 %)
    Hg198 (n,d), (n,np) Au197                            (fast neutrons, small)
and lost again by Au197 (n,g) Au198 and Au197 (n,2n) Au196.

Given 1 kg of natural mercury, a total flux and an irradiation and cooling time, which neutron spectrum makes
the most stable gold? The spectrum has one flux value for each of the groups below. compute_model_gradient
gives dAu197/d(flux of each group) from one forward and one adjoint solve, so a gradient-based optimiser can
search all the spectra at the cost of a few model runs per step.

The script:
    1. checks the gradient against a finite difference,
    2. compares standard spectra (thermal, fission, D-T 14 MeV),
    3. finds the best spectrum (L-BFGS-B on the softmax weights of the groups, so the fractions sum to 1),
    4. gives the sensitivity of the gold made to each cross section of the data (from the same gradient).

The data: the JEFF-4.0 decay data and cross sections, from nis.data.download (once, about 110 MB). Only the
cross sections of the Hg, Au and Pt isotopes are used, so that each model run is fast. Then:
    uv run python examples/python/gold.py --plot results/gold.png

--decay-data and --reaction-data give other files (all their cross sections are used).
"""

import argparse
import math
import time

import numpy as np
from scipy import integrate, optimize

import nispy as nis

core = nis.core

AVOGADRO = 6.02214076e23
DAY = 86400.0

# natural mercury, atom fractions (IUPAC)
NATURAL_HG = {
    "Hg196": 0.0015, "Hg198": 0.0997, "Hg199": 0.1687, "Hg200": 0.2310,
    "Hg201": 0.1318, "Hg202": 0.2986, "Hg204": 0.0687,
}
HG_MOLAR_MASS = 200.592  # g/mol
# the nuclides whose cross sections are used (the paths from Hg to Au, and the losses of Au)
GOLD_NUCLIDES = ["Hg196", "Hg197", "Hg197m", "Hg198", "Hg199", "Hg200", "Hg201", "Hg202", "Hg204",
                 "Au196", "Au197", "Au198", "Au199", "Pt196", "Pt197", "Pt198"]
AU197_MOLAR_MASS = 196.966570  # g/mol

# the groups of the spectrum to design: 2 per decade from 1e-5 eV to 1e7 eV, then 10, 14 and 20 MeV
BOUNDS = list(np.logspace(-5, 7, 25)) + [1.4e7, 2.0e7]
N_GROUPS = len(BOUNDS) - 1


def group_flux(shape, bounds=BOUNDS):
    """the flux in each group of a spectrum shape phi(E) (per eV), normalised to a sum of 1"""
    values = []
    for low, high in zip(bounds[:-1], bounds[1:]):
        # integrate in ln(E): phi(E) dE = phi(E) E dlnE
        v, _ = integrate.quad(lambda u: shape(math.exp(u))*math.exp(u), math.log(low), math.log(high), limit=200)
        values.append(max(v, 0.0))
    values = np.array(values)
    return values/values.sum()


def thermal(energy, kT=0.0253):
    """a Maxwellian flux at room temperature"""
    return energy*math.exp(-energy/kT)


def fission(energy, a=0.988e6, b=2.249e-6):
    """the Watt fission spectrum of U235"""
    return math.exp(-energy/a)*math.sinh(math.sqrt(b*energy))


def dt_peak():
    """all the neutrons at 14.1 MeV (D-T fusion)"""
    values = np.zeros(N_GROUPS)
    values[np.searchsorted(BOUNDS, 14.1e6) - 1] = 1.0
    return values


class GoldProblem:
    """J = atoms of Au197 at the end of the irradiation and the cooling, as a function of the group fluxes"""

    def __init__(self, decay_mat, reaction_data, mass_g, flux, irradiation, cooling):
        self.decay_mat = decay_mat
        self.reaction_data = reaction_data
        atoms = mass_g/HG_MOLAR_MASS*AVOGADRO
        self.nuclides = {name: fraction*atoms for name, fraction in NATURAL_HG.items()}
        self.steps = [core.TimeStep(irradiation, flux), core.TimeStep(cooling, 0.0)]
        self.weights = core.vector_from_inventory({"Au197": 1.0})
        self.runs = 0

    def model(self, spectrum_values):
        m = core.BasicModel()
        m.nuclides = self.nuclides
        # the spectrum is normalised to the flux of the step, so only its shape matters
        m.spectrum = core.Spectrum(BOUNDS, list(np.maximum(spectrum_values, 0.0)))
        m.steps = self.steps
        m.dt = self.steps[0].dt
        return m

    def gradient(self, spectrum_values):
        self.runs += 1
        return core.compute_model_gradient(self.model(spectrum_values), self.decay_mat, self.reaction_data, self.weights)

    def value(self, spectrum_values):
        self.runs += 1
        m = self.model(spectrum_values)
        mat = core.reaction_mat(self.reaction_data, m.spectrum)
        result = core.compute_steps(m, self.decay_mat, mat)[-1]
        return result.nuclides.get("Au197", 0.0)


def check_gradient(problem, spectrum):
    """the adjoint gradient against a finite difference, for the 3 groups with the largest gradient"""
    g = problem.gradient(spectrum)
    print("Gradient check (adjoint against a finite difference):")
    for k in np.argsort(-np.abs(g.d_spectrum))[:3]:
        # the fractions sum to 1, so a fixed step (a group can have almost no flux). A flux below 0 is set to 0, so
        # for a group with less flux than the step, use a forward difference.
        h = 1e-6
        up, down = spectrum.copy(), spectrum.copy()
        up[k] += h
        if spectrum[k] > h:
            down[k] -= h
            fd = (problem.value(up) - problem.value(down))/(2*h)
        else:
            fd = (problem.value(up) - problem.value(down))/h
        ratio = f"ratio {g.d_spectrum[k]/fd:.8f}" if fd != 0.0 else "(the finite difference is 0)"
        print(f"  group {k:2d} ({BOUNDS[k]:.2e} - {BOUNDS[k+1]:.2e} eV): adjoint {g.d_spectrum[k]: .6e}, "
              f"finite difference {fd: .6e}, {ratio}")


def gold_mg(atoms):
    return atoms/AVOGADRO*AU197_MOLAR_MASS*1e3


def softmax(theta):
    x = np.exp(theta - theta.max())
    return x/x.sum()


def optimise(problem, start):
    """The group fractions that make the most Au197. The fractions are x = softmax(theta), so they are >= 0 and
    sum to 1 for any theta. NIS normalises the spectrum to the step flux, so dJ/dx (d_spectrum) has no part along x,
    and dJ/dtheta = x * dJ/dx."""
    # scale J to about 1 for the optimiser; a start with no gold (J = 0) is scaled by 1 atom
    scale = max(problem.value(start), 1.0)
    cache = {}

    def evaluate(theta):
        key = theta.tobytes()
        if key not in cache:
            x = softmax(theta)
            g = problem.gradient(x)
            d_x = np.array(g.d_spectrum)
            cache[key] = (-g.steps.value/scale, -(x*(d_x - np.dot(x, d_x)))/scale)
        return cache[key]

    # a group with no flux has theta = log(1e-300): it can still get flux, as its gradient is not 0 for theta
    theta0 = np.log(np.maximum(np.asarray(start, dtype=float), 1e-300))
    result = optimize.minimize(lambda t: evaluate(t)[0], theta0, jac=lambda t: evaluate(t)[1],
                               method="L-BFGS-B", options={"maxiter": 200, "gtol": 1e-9})
    result.x = softmax(result.x)
    return result


def sensitivities(problem, spectrum, top=10):
    """(dJ/J)/(dsigma/sigma) for each cross section, all groups together: the % change of the gold for 1 % more
    of that cross section"""
    g = problem.gradient(spectrum)
    if g.steps.value == 0.0:
        print("Sensitivity of the gold made to each cross section: no gold is made, so there is no relative change.")
        return
    rows = []
    for xs, d in zip(problem.reaction_data, g.d_xs_values):
        s = float(np.dot(d, xs.values))/g.steps.value
        if abs(s) > 1e-6:
            state = "" if xs.final_state == core.ALL_STATES else f" (MF10 state {xs.final_state})"
            rows.append((s, f"{nis.zai.get_name_from(xs.parent_zai)} MT={xs.mt_number}{state}"))
    rows.sort(key=lambda r: -abs(r[0]))
    print("Sensitivity of the gold made to each cross section (% per %):")
    for s, name in rows[:top]:
        print(f"  {name:36s} {s:+.4f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--decay-data", default=None, help="default: the JEFF-4.0 decay data (nis.data.download)")
    parser.add_argument("--reaction-data", default=None,
                        help="default: the JEFF-4.0 cross sections of the Hg, Au and Pt isotopes (nis.data.download)")
    parser.add_argument("--mass", type=float, default=1000.0, help="g of natural mercury")
    parser.add_argument("--flux", type=float, default=1e18, help="total flux in n/m^2/s (1e18 is 1e14 n/cm^2/s)")
    parser.add_argument("--irradiation", type=float, default=30.0, help="days")
    parser.add_argument("--cooling", type=float, default=30.0, help="days")
    parser.add_argument("--plot", default=None, help="save a plot of the spectra to this file")
    args = parser.parse_args()

    start = time.time()
    if args.decay_data is None or args.reaction_data is None:
        files = nis.data.download("jeff4", parts=["decay", "reactions"])
    decay_data_file = args.decay_data or files["decay"]
    decay_mat = core.decay_mat_from_file(decay_data_file)
    if args.reaction_data is None:
        keep = {nis.zai.get_from_name(name) for name in GOLD_NUCLIDES}
        reaction_data = core.ReactionData()
        reaction_data.extend([xs for xs in core.reaction_data_from_file(files["reactions"]) if xs.parent_zai in keep])
        reaction_file = "JEFF-4.0, the Hg, Au and Pt isotopes"
    else:
        reaction_data = core.reaction_data_from_file(args.reaction_data)
        reaction_file = args.reaction_data
    print(f"Data: {decay_data_file}, {reaction_file} ({len(reaction_data)} cross sections), "
          f"read in {time.time() - start:.1f} s")
    print(f"{args.mass:g} g of natural Hg, {args.flux:g} n/m^2/s for {args.irradiation:g} days, "
          f"then {args.cooling:g} days of cooling\n")
    problem = GoldProblem(decay_mat, reaction_data, args.mass, args.flux, args.irradiation*DAY, args.cooling*DAY)

    spectra = {"thermal": group_flux(thermal), "fission": group_flux(fission), "D-T 14 MeV": dt_peak()}
    check_gradient(problem, spectra["fission"])
    check_gradient(problem, spectra["thermal"])
    print()

    print("Stable gold made by standard spectra:")
    for name, values in spectra.items():
        print(f"  {name:12s} {gold_mg(problem.value(values)):12.4f} mg Au197")
    print()

    runs_before = problem.runs
    t0 = time.time()
    # start from a flat spectrum in lethargy (1/E), so that no group is favoured at the start
    flat = np.log(np.array(BOUNDS[1:])/np.array(BOUNDS[:-1]))
    best = optimise(problem, flat/flat.sum())
    best_values = np.maximum(best.x, 0.0)
    spectra["optimised"] = best_values/best_values.sum()
    print(f"Optimised spectrum: {gold_mg(problem.value(spectra['optimised'])):.4f} mg Au197 "
          f"({best.nit} iterations, {problem.runs - runs_before} model runs with gradient, {time.time() - t0:.0f} s, "
          f"{best.message})")
    print("  groups with more than 1 % of the flux:")
    for k in np.argsort(-spectra["optimised"]):
        if spectra["optimised"][k] < 0.01:
            break
        print(f"    {BOUNDS[k]:.2e} - {BOUNDS[k+1]:.2e} eV: {100*spectra['optimised'][k]:.1f} %")
    print()

    sensitivities(problem, spectra["optimised"])

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(8, 4.5), dpi=150)
        widths = np.log(np.array(BOUNDS[1:])/np.array(BOUNDS[:-1]))
        for name, values in spectra.items():
            per_lethargy = values/widths
            ax.stairs(per_lethargy/per_lethargy.max(), BOUNDS, label=f"{name}: {gold_mg(problem.value(values)):.3g} mg",
                      linewidth=2.5 if name == "optimised" else 1.2)
        ax.set_xscale("log")
        ax.set_xlabel("Neutron energy (eV)")
        ax.set_ylabel("Flux per unit lethargy (max = 1)")
        ax.set_title(f"Au197 from {args.mass:g} g natural Hg, {args.flux:g} n/m$^2$/s, "
                     f"{args.irradiation:g} d + {args.cooling:g} d cooling")
        ax.legend()
        fig.tight_layout()
        fig.savefig(args.plot)
        print(f"\nPlot: {args.plot}")


if __name__ == "__main__":
    main()
