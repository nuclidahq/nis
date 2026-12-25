"""
A neutron reaction of a nuclide in a library, as NIS uses it.

The data of a reaction can have a total cross section and a cross section for each final state of the product
(MF=10). NIS uses the total for the rate, and the states only for the fractions. Two reactions are special:
(n,n') (MT=4) uses only the cross sections of the excited states, and (n,x) (MT=5) has a cross section for each
product.
"""

from __future__ import annotations

import math

import numpy as np

from ._names import SINK, name_of, reaction_name, tracked_zais
from ._nispy import core
from ._spectra import spectrum as make_spectrum
from ._units import electronvolts

INELASTIC_MT, ANYTHING_MT = 4, 5
TOTAL_STATE = -1            # the final state of a total cross section in the core
BARN = 1e-24                # cm²


# ---------------------------------------------------------------------------------------------------------------
# the rules of the core for the cross sections of one reaction

def gives_the_rate(mt: int, xs) -> bool:
    """if NIS uses this cross section for the rate (the others give only the fractions of the states)"""
    if mt == INELASTIC_MT:
        return xs.final_state > 0
    if mt == ANYTHING_MT:
        return xs.product_za > 0
    return xs.final_state == TOTAL_STATE


def final_state(mt: int, xs) -> int:
    """the final state of the product (for MT=5, the total of a product is its ground state)"""
    return max(xs.final_state, 0) if mt == ANYTHING_MT else xs.final_state


def branch_key(mt: int, xs) -> int:
    """what a cross section makes: its final state, or for MT=5 the ZAI of the product"""
    if mt == ANYTHING_MT:
        return xs.product_za*10 + max(xs.final_state, 0)
    return xs.final_state


def split_by_state(total: float, state_rates: dict) -> dict:
    """the rate of each final state from the total and the rates of the states: the same as the core"""
    states_sum = sum(state_rates.values())
    if states_sum <= 0:
        return {0: total}
    if 0 not in state_rates and states_sum <= total:
        split = dict(state_rates)
        split[0] = total - states_sum        # the rest goes to the ground state
        return split
    return {state: total*rate/states_sum for state, rate in state_rates.items()}


def check_cross_section_values(values) -> list:
    values = [float(v) for v in values]
    if any(not math.isfinite(v) or v < 0 for v in values):
        raise ValueError("the values of a cross section must be 0 or more")
    return values


# ---------------------------------------------------------------------------------------------------------------
# the reaction

class Reaction:
    """
    A neutron reaction of a nuclide in a library, as NIS uses it: the values are in barns, the energies in eV.

    The data of a reaction can have a total cross section and a cross section for each final state of the product
    (MF=10). NIS uses the total, and the states only for the fractions. at(), average() and branching() give the
    values that NIS uses. scale(), values = ... and remove() change the data of that library only.
    """

    def __init__(self, library, zai: int, mt: int, state: int = None):
        self.library, self.zai, self.mt, self.state = library, zai, mt, state

    def __eq__(self, other) -> bool:
        """the same reaction (and state) of the same nuclide in the same library"""
        return isinstance(other, Reaction) and other.library is self.library and \
            (other.zai, other.mt, other.state) == (self.zai, self.mt, self.state)

    def __hash__(self) -> int:
        return hash((id(self.library), self.zai, self.mt, self.state))

    # the cross sections in the data ---------------------------------------------------------------------------

    def _all_cross_sections(self) -> list:
        return list(self.library.core_data("reactions").find(self.zai, self.mt))

    def _cross_sections_of_state(self) -> list:
        """all the cross sections of the reaction (of the state, if one is given)"""
        return cross_sections_of_state(self.library.core_data("reactions"), self.zai, self.mt, self.state)

    def _rate_by_branch(self, rate_of) -> dict:
        """{branch: rate} as NIS splits the rate (see branch_key), where rate_of(xs) is the rate of one cross section"""
        found = self._all_cross_sections()
        if self.mt in (INELASTIC_MT, ANYTHING_MT):
            rates = {}
            for xs in found:
                if gives_the_rate(self.mt, xs):
                    key = branch_key(self.mt, xs)
                    rates[key] = rates.get(key, 0.0) + rate_of(xs)
            return rates
        total = sum(rate_of(xs) for xs in found if xs.final_state == TOTAL_STATE)
        state_rates = {}
        for xs in found:
            if xs.final_state != TOTAL_STATE:
                state_rates[xs.final_state] = state_rates.get(xs.final_state, 0.0) + rate_of(xs)
        return split_by_state(total, state_rates)

    def _rate_of_this_state(self, rates: dict) -> float:
        """the rate of the state of this reaction, or of all the states if it has none"""
        if self.state is None:
            return sum(rates.values())
        if self.mt == ANYTHING_MT:
            # the keys are the ZAIs of the products: the final state is the last digit
            return sum(rate for key, rate in rates.items() if key % 10 == self.state)
        return rates.get(self.state, 0.0)

    def _flux_weighted_rates(self, spectrum) -> dict:
        """{branch: the cross section (b) averaged over the spectrum}"""
        groups = make_spectrum(spectrum)
        total_flux = float(np.sum(groups.y))
        # the core gives the sum of the flux times the cross section, in cm²
        return self._rate_by_branch(
            lambda xs: core.collapse_cross_section(groups, list(xs.energies), list(xs.values))/total_flux/BARN)

    def _product_name(self, branch: int) -> str:
        """the nuclide that a branch makes ("SINK" if NIS does not follow it)"""
        if self.mt == ANYTHING_MT:
            product = branch
        elif self.mt == INELASTIC_MT:
            product = self.zai - self.zai % 10 + branch         # the isomer of the same nuclide
        else:
            try:
                product, _ = core.reaction_products(self.zai, self.mt, max(branch, 0))
            except ValueError:
                return SINK
        if product not in tracked_zais():
            product -= product % 10        # NIS makes the ground state if it does not follow the isomer
        return name_of(product) if product in tracked_zais() else SINK

    def _editable_cross_section(self):
        """the cross section that values and energies give: the total, or the one of the state"""
        found = [xs for xs in self._cross_sections_of_state()
                 if self.state is not None or gives_the_rate(self.mt, xs)]
        if len(found) != 1:
            raise ValueError(f"{self.name} has {len(found)} cross sections here (final states "
                             f"{[xs.final_state for xs in self._all_cross_sections()]}): give the state, "
                             "e.g. lib.reaction(nuclide, reaction, state=0)")
        return found[0]

    # what the reaction is -------------------------------------------------------------------------------------

    @property
    def name(self) -> str:
        state = f" state {self.state}" if self.state is not None else ""
        return f"{name_of(self.zai)}({reaction_name(self.mt)}){state}"

    @property
    def states(self) -> list:
        """the final states of the product that NIS makes (0: the ground state, 1: the first isomer, ...)"""
        branches = self._rate_by_branch(lambda xs: 1.0)
        if self.mt == ANYTHING_MT:
            return sorted({key % 10 for key in branches})
        return sorted(branches)

    @property
    def products(self) -> list:
        """
        The product of each final state (in the order of states), "SINK" if NIS does not follow it. For MT=5 (n,x),
        which has more than one product, all the products.
        """
        if self.mt == ANYTHING_MT:
            branches = sorted(self._rate_by_branch(lambda xs: 1.0))
            if self.state is not None:
                branches = [key for key in branches if key % 10 == self.state]
            return list(dict.fromkeys(self._product_name(key) for key in branches))
        return [self._product_name(state) for state in ([self.state] if self.state is not None else self.states)]

    @property
    def energies(self) -> np.ndarray:
        """the group bounds (eV): one more than the values"""
        return np.asarray(self._editable_cross_section().energies)

    @property
    def values(self) -> np.ndarray:
        """
        The cross section (b) of each group: values[g] is for the group from energies[g] to energies[g+1]. It is the
        total, or the cross section of the state (MF=10, for the fraction). Set it to change the library.
        """
        return np.asarray(self._editable_cross_section().values)[:-1]

    @values.setter
    def values(self, values):
        target = self._editable_cross_section()
        values = check_cross_section_values(values)
        groups = len(target.energies) - 1
        if len(values) != groups:
            raise ValueError(f"{len(values)} values for a cross section with {groups} groups: give one for each group")
        values.append(0.0)      # the core keeps a value at each bound, the last one is not used
        zai, mt = self.zai, self.mt

        def identity(xs):
            return xs.final_state, gives_the_rate(mt, xs), branch_key(mt, xs)
        target_identity = identity(target)

        def set_values(data):
            for xs in data.find(zai, mt):
                if identity(xs) == target_identity:
                    xs.values = values
        self.library.edit("reactions", set_values)

    # values -------------------------------------------------------------------------------------------------

    def at(self, energy) -> float:
        """the cross section (b) at an energy (eV, or a text like "14 MeV") that NIS uses: the total, or the part of
        the state"""
        energy = electronvolts(energy)

        def value_at(xs):
            bounds = np.asarray(xs.energies)
            group = int(np.searchsorted(bounds, energy, side="right")) - 1
            return float(xs.values[group]) if 0 <= group < len(bounds) - 1 else 0.0
        return self._rate_of_this_state(self._rate_by_branch(value_at))

    def average(self, spectrum) -> float:
        """the cross section (b) averaged over a spectrum (see nis.spectrum): the total, or the part of the state"""
        return self._rate_of_this_state(self._flux_weighted_rates(spectrum))

    def branching(self, spectrum) -> dict:
        """{product: fraction} in a spectrum, for example the fraction of Ag110m from Ag109(n,g)"""
        whole = Reaction(self.library, self.zai, self.mt)         # all the states, also for a reaction of one state
        rates = whole._flux_weighted_rates(spectrum)
        total = sum(rates.values())
        fractions = {}
        for branch, rate in sorted(rates.items()):
            product = whole._product_name(branch)
            fractions[product] = fractions.get(product, 0.0) + (rate/total if total > 0 else 0.0)
        return fractions

    # changes ------------------------------------------------------------------------------------------------

    def scale(self, factor: float) -> "Reaction":
        """
        Multiply the reaction by a factor: all its cross sections, so the fractions of the states stay the same.
        With a state, only the cross section of that state: this changes the fractions.
        """
        zai, mt, state, factor = self.zai, self.mt, self.state, float(factor)
        if not math.isfinite(factor) or factor < 0:
            raise ValueError("the factor must be 0 or more (0 is the same as remove())")

        def multiply(data):
            for xs in cross_sections_of_state(data, zai, mt, state):
                xs.values = np.asarray(xs.values)*factor
        self.library.edit("reactions", multiply)
        return self

    def remove(self) -> None:
        """take the reaction out of the library (all its states)"""
        zai, mt = self.zai, self.mt
        self.library.edit("reactions", lambda data: data.remove_reactions(zai, mt))

    # output -------------------------------------------------------------------------------------------------

    def plot(self, ax=None, **kwargs):
        """the cross sections against energy, on log-log axes (needs matplotlib)"""
        import matplotlib.pyplot as plt
        ax = ax or plt.subplots(figsize=(7, 4))[1]
        for xs in self._cross_sections_of_state():
            is_total = xs.final_state == TOTAL_STATE or \
                (self.mt in (INELASTIC_MT, ANYTHING_MT) and not gives_the_rate(self.mt, xs))
            label = f"{self.name}, total" if is_total else \
                f"{self.name} -> {self._product_name(branch_key(self.mt, xs))}"
            ax.step(np.asarray(xs.energies), np.asarray(xs.values), where="post", label=label, **kwargs)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Neutron energy (eV)")
        ax.set_ylabel("Cross section (b)")
        ax.set_title(self.library.title)
        ax.grid(True, which="major", alpha=0.3)
        ax.legend()
        ax.figure.tight_layout()
        return ax

    def __repr__(self) -> str:
        products = list(dict.fromkeys(self.products))
        if len(products) > 4:
            products = products[:3] + [f"... ({len(products)} products)"]
        return f"{self.name} -> {', '.join(products)}: {self.at(1.41e7):.4g} b at 14.1 MeV, " \
               f"{self.at(0.0253):.4g} b at 0.0253 eV ({self.library.title})"


def cross_sections_of_state(data, zai: int, mt: int, state: int = None) -> list:
    """the cross sections of a reaction in core reaction data (of one final state, if one is given)"""
    return [xs for xs in data.find(zai, mt) if state is None or final_state(mt, xs) == state]


class ReactionList(list):
    """the reactions of a nuclide, printed one on each line"""

    def __repr__(self) -> str:
        return "\n".join(repr(reaction) for reaction in self)
