"""
Sensitivities by the adjoint method: how much one result changes with each input, from one forward and one backward
(adjoint) calculation, for all the cross sections, half-lives, start atoms, groups of the spectrum, the flux and the
times together. It takes about as long as 30 irradiations (each step is solved twice forward and once backward, with
the daughters of all the reactions), but a finite difference needs 2 irradiations for each input.

    w = nis.Material("W", mass="1 kg")
    s = nis.sensitivity(w, by="heat", spectrum="14 MeV", flux=1e14, time="1 y", cooling="30 d")
    s.reactions(5)      # the cross sections that change the heat most, in % per %
    s.half_lives(5)

A sensitivity in % per % is (dJ/J) / (dx/x): +0.5 means that 1 % more of x gives 0.5 % more of J.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ._inventory import CM2_TO_M2, Schedule, Step, _describe_time, _library, _material, _positive_duration, \
    _positive_flux
from ._names import mt_of, name_of, nuclide_names, nuclide_positions, reaction_name, zai_of
from ._nispy import core
from ._reactions import ANYTHING_MT, branch_key
from ._results import EV, QUANTITY_UNITS, check_quantity
from ._spectra import describe_spectrum, spectrum as make_spectrum

TOTAL_STATE = -1        # the final state of a cross section that is not split by state


@dataclass(frozen=True)
class SensitivityRow:
    name: str
    sensitivity: float

    def __iter__(self):
        return iter((self.name, self.sensitivity))


class SensitivityTable(list):
    """rows of SensitivityRow(name, sensitivity in % per %), printed as a table"""

    def __init__(self, rows, title: str = ""):
        super().__init__(rows)
        self.title = title

    def __repr__(self) -> str:
        lines = [self.title] if self.title else []
        lines.append(f"  {'':28s} {'% per %':>10s}")
        lines += [f"  {row.name:28s} {_format(row.sensitivity)}" for row in self]
        return "\n".join(lines)


def _format(value: float) -> str:
    """4 decimals, or 3 digits for a value that is not 0 but too small for 4 decimals (not -0.0000)"""
    return f"{value:+10.4f}" if value == 0 or abs(value) >= 5e-5 else f"{value:+10.2e}"


def _when(steps: list) -> str:
    """the time of the result, as the results of irradiate give it: the time after the end of the irradiation"""
    if not any(step.flux > 0 for step in steps):
        return f"after {_describe_time(sum(step.duration for step in steps))}"
    cooling = 0.0
    for step in reversed(steps):
        if step.flux > 0:
            break
        cooling += step.duration
    return f"{_describe_time(cooling)} after the irradiation" if cooling > 0 else "at the end of the irradiation"


# ---------------------------------------------------------------------------------------------------------------
# the input

def _steps(spectrum, flux, time, cooling, schedule) -> tuple:
    """(the steps, the one spectrum of the irradiation steps, or None if there is no irradiation)"""
    if schedule is not None:
        if flux is not None or time is not None or cooling is not None:
            raise ValueError("give a schedule, or flux, time and cooling: not both (a schedule has its own steps)")
        if not isinstance(schedule, Schedule) or not schedule.steps:
            raise ValueError("the schedule has no steps")
        steps = list(schedule.steps)
    else:
        if time is None or flux is None or spectrum is None:
            raise ValueError("give spectrum, flux and time (or a schedule)")
        steps = [Step(_positive_duration(time), _positive_flux(flux), None, "irradiation")]
        if cooling is not None:
            if not isinstance(cooling, (str, int, float)):
                raise ValueError("the cooling is one time after the end of the irradiation (the time of the result), "
                                 "e.g. cooling='30 d'")
            steps.append(Step(_positive_duration(cooling), 0.0, None, f"cool {_describe_time(cooling)}"))
    # the adjoint uses one spectrum for all the irradiation steps
    spectra = {_spectrum_key(step.spectrum if step.spectrum is not None else spectrum)
               for step in steps if step.flux > 0}
    if len(spectra) > 1:
        raise ValueError("the irradiation steps of a sensitivity must have the same spectrum")
    if any(step.flux > 0 and step.spectrum is None and spectrum is None for step in steps):
        raise ValueError("an irradiation step needs a spectrum (give spectrum=...)")
    chosen = next((step.spectrum for step in steps if step.flux > 0 and step.spectrum is not None), spectrum)
    return steps, (chosen if spectra else None)


def _spectrum_key(kind):
    groups = make_spectrum(kind)
    return tuple(groups.x), tuple(groups.y)


def _weights(by: str, nuclides, energy) -> tuple:
    """(the weights w of J = w . n(end), True if they are the decay constants times a value)"""
    decay_constants = np.asarray(energy.decay_constants)
    size = len(core.vector_from_inventory({}))          # the nuclides and the sink
    per_atom = {"atoms": np.ones(len(decay_constants)),
                "activity": decay_constants,
                "heat": decay_constants*EV*(np.asarray(energy.light_particle) + np.asarray(energy.electromagnetic)
                                            + np.asarray(energy.heavy_particle))}[by]
    weights = np.zeros(size)
    if nuclides is None:
        if by == "atoms":
            raise ValueError("by='atoms' needs the nuclides, e.g. nuclides='Co60' (the total atoms hardly change)")
        weights[:len(per_atom)] = per_atom
    else:
        names = [nuclides] if isinstance(nuclides, (str, int)) else list(nuclides)
        if not names:
            raise ValueError("give one or more nuclides, e.g. nuclides='Co60' or nuclides=['Co60', 'Co58']")
        positions = nuclide_positions()
        for nuclide in names:
            name = name_of(zai_of(nuclide))
            if name not in positions:
                raise ValueError(f"NIS does not follow {name}")
            weights[positions[name]] = per_atom[positions[name]]
    return weights, by != "atoms"


def _model(material, steps: list, groups) -> core.BasicModel:
    model = core.BasicModel()
    model.nuclides = dict(material.atoms)
    model.spectrum = groups
    # a cooling step has a flux of 0 (no flux would be the spectrum as it is given)
    model.steps = [core.TimeStep(step.duration, step.flux*CM2_TO_M2) for step in steps]
    model.dt = model.steps[0].dt
    return model


# ---------------------------------------------------------------------------------------------------------------
# the calculation

def sensitivity(material, by: str = "heat", nuclides=None, spectrum=None, flux: float = None, time=None,
                cooling=None, *, library="jeff4", schedule: Schedule = None) -> "Sensitivity":
    """
    The sensitivity of one result to all the inputs, by the adjoint method.

        s = nis.sensitivity(nis.Material("W", mass="1 kg"), by="heat", spectrum="14 MeV", flux=1e14, time="1 y",
                            cooling="30 d")
        s.reactions(10), s.half_lives(10), s.atoms(), s.flux, s.irradiation_time, s.cooling_time

    by:       "activity" (Bq), "heat" (W), or "atoms" (then give nuclides).
    nuclides: the nuclides of the result, e.g. "Co60" or ["Co60", "Co58"]. None is all the nuclides.
    cooling:  one time after the end of the irradiation: the time of the result. None is the end of the irradiation.
    The other arguments are those of irradiate. A schedule can have more steps, with one spectrum.
    """
    material, library = _material(material), _library(library)
    by = check_quantity(by)
    steps, chosen_spectrum = _steps(spectrum, flux, time, cooling, schedule)
    groups = make_spectrum(chosen_spectrum) if chosen_spectrum is not None else None
    weights, weights_are_rates = _weights(by, nuclides, library.energy_data())
    reactions = library.core_data("reactions") if groups is not None else core.ReactionData()
    yields = library.core_data("yields") if groups is not None and library.has_yields else None
    # only the nuclides that are needed are solved: the same results, much faster for a full library
    pattern = library.reaction_pattern() if groups is not None else None
    decay_mat = library.decay_mat()
    gradient = core.compute_model_gradient(_model(material, steps, groups), decay_mat, reactions, weights,
                                           yields, reachable_only=True, reaction_pattern=pattern)
    if not gradient.steps.value > 0:
        raise ValueError(f"the {by} is 0 at the end, so there is no sensitivity in % per %")
    what = describe_spectrum(chosen_spectrum) if chosen_spectrum is not None else "decay"
    of = "" if nuclides is None else " of " + ", ".join(
        name_of(zai_of(n)) for n in ([nuclides] if isinstance(nuclides, (str, int)) else nuclides))
    title = f"{material.name}: {by}{of} {_when(steps)}, {what}, {library.title}"
    return Sensitivity(gradient, material, library, steps, groups, reactions, decay_mat, by, weights,
                       weights_are_rates, title)


def _sum_by_reaction(reactions, by_xs) -> dict:
    """the % per % of each row of reactions(): the sum of the cross sections of the row, by_xs for each of them"""
    by_reaction = {}
    for k in np.flatnonzero(by_xs):
        xs = reactions[int(k)]
        # (n,x) has one cross section for each product: one row for all of them, as scale() changes them
        split = xs.final_state != TOTAL_STATE and xs.mt_number != ANYTHING_MT
        state = f" state {xs.final_state}" if split else ""
        name = f"{name_of(xs.parent_zai)}({reaction_name(xs.mt_number)}){state}"
        by_reaction[name] = by_reaction.get(name, 0.0) + float(by_xs[k])
    return by_reaction


class Sensitivity:
    """
    The sensitivities of one result J (value, in units) to the inputs, in % per %: (dJ/J) / (dx/x).

    reactions(n), half_lives(n), atoms(n): the largest first. flux, irradiation_time, cooling_time: one number each.
    spectrum(): for each group, the % change of J when 1 % of the flux moves into the group.
    cross_section(nuclide, reaction): the sensitivity to the value of each group of one cross section.
    """

    def __init__(self, gradient, material, library, steps, groups, reactions, decay_mat, by, weights,
                 weights_are_rates, title):
        self.material, self.library, self.by, self.title = material, library, by, title
        self.value = float(gradient.steps.value)
        self.units = QUANTITY_UNITS[by]
        self._gradient, self._steps, self._groups = gradient, steps, groups
        self._weights, self._weights_are_rates = weights, weights_are_rates
        # the data of the result: a later edit() of the library changes the reaction data in place, and gives a new
        # decay matrix. The rows of reactions() and the decay matrix are kept now; cross_section() needs the data.
        self._reactions, self._decay_mat = reactions, decay_mat
        self._library_title, self._change_count = library.title, library._change_count()
        self._by_reaction = _sum_by_reaction(reactions, np.asarray(gradient.d_xs_scale)/self.value)

    # one number each ---------------------------------------------------------------------------------------------

    def _of_steps(self, values, irradiated: bool) -> float:
        return sum(float(value) for value, step in zip(values, self._steps) if (step.flux > 0) == irradiated)

    @property
    def flux(self) -> float:
        """% per %: all the irradiation fluxes 1 % higher (the spectrum shape is the same)"""
        d_flux = self._gradient.steps.d_flux
        return self._of_steps([d*step.flux*CM2_TO_M2 for d, step in zip(d_flux, self._steps)], True)/self.value

    @property
    def irradiation_time(self) -> float:
        """% per %: all the irradiation steps 1 % longer"""
        d_dt = self._gradient.steps.d_dt
        return self._of_steps([d*step.duration for d, step in zip(d_dt, self._steps)], True)/self.value

    @property
    def cooling_time(self) -> float:
        """% per %: all the cooling steps 1 % longer (0 if there is no cooling)"""
        d_dt = self._gradient.steps.d_dt
        return self._of_steps([d*step.duration for d, step in zip(d_dt, self._steps)], False)/self.value

    # tables ------------------------------------------------------------------------------------------------------

    def reactions(self, n: int = 10) -> SensitivityTable:
        """
        the n cross sections with the largest sensitivity: all the values of a cross section 1 % higher, the same as
        library.reaction(nuclide, reaction, state).scale(1.01). A row of (n,x) (MT=5) is all its products.
        """
        rows = sorted(self._by_reaction.items(), key=lambda item: -abs(item[1]))
        return SensitivityTable([SensitivityRow(name, value) for name, value in rows[:n]],
                                f"{self.title}: the cross sections")

    def half_lives(self, n: int = 10) -> SensitivityTable:
        """the n nuclides whose half-life changes the result most: one half-life 1 % longer"""
        values = self._half_life_sensitivities()
        order = np.argsort(-np.abs(values))[:n]
        names = nuclide_names()
        return SensitivityTable([SensitivityRow(names[k], float(values[k])) for k in order if values[k] != 0],
                                f"{self.title}: the half-lives")

    def atoms(self, n: int = 10) -> SensitivityTable:
        """the nuclides at the start: their atoms 1 % higher. The sum of all of them is 1 (J is linear in them)."""
        d_n0, positions = np.asarray(self._gradient.steps.d_n0), nuclide_positions()
        values = {name: float(d_n0[positions[name]]*atoms)/self.value for name, atoms in self.material.atoms.items()
                  if name in positions}
        rows = sorted(values.items(), key=lambda item: -abs(item[1]))[:n]
        return SensitivityTable([SensitivityRow(name, value) for name, value in rows],
                                f"{self.title}: the atoms at the start")

    def spectrum(self) -> tuple:
        """
        (the group bounds in eV, the sensitivity of each group): the % change of J when 1 % of the flux moves into
        the group (the total flux is the same). Use it to see the energies that make more or less of J.
        """
        if self._groups is None:
            raise ValueError("there is no irradiation, so there is no spectrum")
        total = float(np.sum(self._groups.y))
        return np.asarray(self._groups.x), np.asarray(self._gradient.d_spectrum)*total/self.value

    def cross_section(self, nuclide, reaction, state: int = None, product=None) -> tuple:
        """
        (the energies in eV, the sensitivity to the value at each energy) of one cross section: the value at
        energies[h] is the value of the group from energies[h] to energies[h+1]. The last value has no group (0).
        state: the final state of a cross section that the data splits by state (None is the total).
        product: for (n,x) (MT=5), the product of the cross section, e.g. "H3" or "Hf180m", or its ZAI.
        """
        if self.library._change_count() != self._change_count:
            raise ValueError(f"{self._library_title} changed (edit()) after this sensitivity was made: make it again")
        zai, mt = zai_of(nuclide), mt_of(reaction)
        name = f"{name_of(zai)}({reaction_name(mt)})"
        found = [(k, xs) for k, xs in enumerate(self._reactions) if (xs.parent_zai, xs.mt_number) == (zai, mt)]
        if mt == ANYTHING_MT:
            if state is not None:
                raise ValueError(f"{name} has one cross section for each product: give the state in the product, "
                                 "e.g. product='Hf180m'")
            if product is None:
                if len(found) > 1:
                    named = [name_of(branch_key(mt, xs)) for _, xs in found if xs.product_za > 1]
                    products = ", ".join(named[:5])
                    raise ValueError(f"{name} has {len(found)} cross sections, one for each product: give "
                                     f"product=..., e.g. {products}")
            else:
                # a ZAI number also works for a product that NIS does not follow (it goes to the ground state)
                product_zai = int(product) if isinstance(product, (int, np.integer)) else zai_of(product)
                found = [(k, xs) for k, xs in found if branch_key(mt, xs) == product_zai]
        else:
            if product is not None:
                raise ValueError("product is only for (n,x) (MT=5): give the state of the product with state=...")
            final_state = TOTAL_STATE if state is None else state
            found = [(k, xs) for k, xs in found if xs.final_state == final_state]
        if not found:
            what = f" state {state}" if state is not None else (f" to {product}" if product is not None else "")
            raise ValueError(f"{self._library_title} has no {name}{what}")
        k, xs = found[0]
        values = np.asarray(xs.values)
        return np.asarray(xs.energies), self._gradient.d_xs_values[k]*values/self.value

    # the sums --------------------------------------------------------------------------------------------------

    def _half_life_sensitivities(self) -> np.ndarray:
        """% per % for the half-life of each nuclide, in the order of the core vectors"""
        decay_mat, d_decay_mat = self._decay_mat, self._gradient.steps.d_decay_mat
        # all the entries of the row of a parent are its decay constant times a fraction: x d/dx of the row
        by_decay_constant = np.asarray(decay_mat.multiply(d_decay_mat).sum(axis=1)).ravel()
        if self._weights_are_rates:
            # the activity and the heat of a nuclide are its decay constant times its atoms (times an energy)
            n_end = np.asarray(self._gradient.steps.nt[-1])
            by_decay_constant = by_decay_constant + self._weights*n_end
        # a half-life 1 % longer is a decay constant 1 % lower
        return -by_decay_constant[:len(nuclide_names())]/self.value

    def __repr__(self) -> str:
        lines = [f"{self.title}: {self.value:.4e} {self.units}",
                 f"  flux {self.flux:+.4f}, irradiation time {self.irradiation_time:+.4f}, "
                 f"cooling time {self.cooling_time:+.4f} (% per %)"]
        if self._groups is not None:
            lines += [repr(self.reactions(5))]
        lines += [repr(self.half_lives(5))]
        return "\n".join(lines)
