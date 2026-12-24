"""
Materials: the atoms of each nuclide, from a composition and a mass, or as they are.

    Material("W", mass="1 kg")
    Material({"Fe": 0.70, "Cr": 0.18, "Ni": 0.12}, mass="1 kg")
    Material(atoms={"Co59": 1e20})
"""

from __future__ import annotations

import math
from functools import lru_cache

from ._names import ELEMENTS, mass_number, name_of, nuclide_names, zai_of
from ._nispy import data as _core_data
from ._units import grams

AVOGADRO = 6.02214076e23

# a long-lived nuclide of the elements that have no natural isotopes, for the messages
_LONG_LIVED = {"Tc": 99, "Pm": 147, "Po": 210, "At": 211, "Rn": 222, "Fr": 223, "Ra": 226, "Ac": 227, "Pa": 231,
               "Np": 237, "Pu": 239, "Am": 241, "Cm": 244, "Bk": 247, "Cf": 251, "Es": 252, "Fm": 257}


@lru_cache(maxsize=None)
def natural_abundances() -> dict:
    """{element: {nuclide: atom fraction}}: the natural isotopes of the elements (from the core)"""
    symbols = _core_data.Z_ELEMENT_MAP()
    return {symbols[z]: {name_of(zai): fraction for zai, fraction in isotopes.items()}
            for z, isotopes in _core_data.NATURAL_ABUNDANCES().items()}


@lru_cache(maxsize=None)
def isotope_masses() -> dict:
    """{nuclide: mass in g/mol} of the natural isotopes (from the core)"""
    return {name_of(zai): mass for zai, mass in _core_data.ISOTOPE_MASSES().items()}


def molar_mass(nuclide: str) -> float:
    """g/mol: the mass of the isotope (AME2020), or its mass number"""
    return isotope_masses().get(nuclide, float(mass_number(zai_of(nuclide))))


def _element_symbol(part) -> str:
    key = str(part).strip()
    return key[:1].upper() + key[1:].lower()


def _isotope_fractions(part: str) -> dict:
    """{nuclide: atom fraction} of an element ("W": its natural isotopes) or of one nuclide ("W184")"""
    symbol = _element_symbol(part)
    if symbol in natural_abundances():
        return dict(natural_abundances()[symbol])
    if symbol in ELEMENTS:
        raise ValueError(f"{symbol} has no natural isotopes: give a nuclide, e.g. {symbol}{_example_mass(symbol)}")
    return {name_of(zai_of(part)): 1.0}


def _display_name(part: str) -> str:
    """an element ("Fe") or a nuclide ("Fe56") as NIS writes it"""
    symbol = _element_symbol(part)
    return symbol if symbol in natural_abundances() else name_of(zai_of(part))


def _example_mass(symbol: str) -> int:
    """the mass number of a nuclide of an element, for an example in a message"""
    if symbol in _LONG_LIVED:
        return _LONG_LIVED[symbol]
    masses = sorted(int(name[len(symbol):]) for name in nuclide_names()
                    if name[:len(symbol)] == symbol and name[len(symbol):].isdigit())
    return masses[len(masses)//2] if masses else 1


class Material:
    """
    A material as atoms of each nuclide.

        Material("W", mass="1 kg")                                  # natural tungsten
        Material({"Fe": 0.70, "Cr": 0.18, "Ni": 0.12}, mass="1 kg")  # mass fractions of elements or nuclides
        Material({"Li6": 0.9, "Li7": 0.1}, mass="10 g", fractions="atom")
        Material(atoms={"Co59": 1e20})                              # the atoms, as they are

    An element has its natural isotopes (CIAAW 2024, NIST for the elements with a range). The fractions are
    normalised to a sum of 1.
    """

    def __init__(self, composition=None, mass=None, *, fractions: str = "mass", atoms: dict = None,
                 name: str = None):
        if atoms is not None:
            if composition is not None or mass is not None:
                raise ValueError("give atoms, or a composition and a mass, not both")
            self.atoms = _checked_atoms(atoms)
            self.mass = sum(count*molar_mass(nuclide) for nuclide, count in self.atoms.items())/AVOGADRO
            self.name = name or ", ".join(self.atoms)
            return
        if composition is None or mass is None:
            raise ValueError("a material needs a composition and a mass, e.g. Material('W', mass='1 kg')")
        parts = {composition: 1.0} if isinstance(composition, str) else dict(composition)
        self.mass = grams(mass)
        self.atoms = _atoms_of_composition(parts, self.mass, fractions)
        self.name = name or ", ".join(_display_name(part) for part in parts)

    def __repr__(self) -> str:
        count = len(self.atoms)
        return f"Material({self.name}, {self.mass:.4g} g, {count} nuclide{'' if count == 1 else 's'})"


def _checked_atoms(atoms: dict) -> dict:
    checked = {name_of(zai_of(nuclide)): float(count) for nuclide, count in atoms.items()}
    if any(not math.isfinite(count) or count < 0 for count in checked.values()):
        raise ValueError("the atoms must be 0 or more")
    if not checked:
        raise ValueError("a material needs atoms, e.g. Material(atoms={'Co59': 1e20})")
    return checked


def _atoms_of_composition(parts: dict, mass: float, fractions: str) -> dict:
    """the atoms of each nuclide in `mass` grams of the parts (elements or nuclides) with their fractions"""
    if fractions not in ("mass", "atom"):
        raise ValueError("fractions is 'mass' or 'atom'")
    total = sum(parts.values())
    if total <= 0 or any(f < 0 for f in parts.values()):
        raise ValueError("the fractions must be 0 or more, with a sum above 0")
    isotopes = {part: _isotope_fractions(part) for part in parts}
    part_molar_mass = {part: sum(f*molar_mass(n) for n, f in iso.items()) for part, iso in isotopes.items()}
    if fractions == "mass":
        moles = {part: mass*f/total/part_molar_mass[part] for part, f in parts.items()}
    else:
        mean_molar_mass = sum(f/total*part_molar_mass[part] for part, f in parts.items())
        moles = {part: mass/mean_molar_mass*f/total for part, f in parts.items()}
    atoms = {}
    for part, iso in isotopes.items():
        for nuclide, atom_fraction in iso.items():
            atoms[nuclide] = atoms.get(nuclide, 0.0) + moles[part]*atom_fraction*AVOGADRO
    return atoms
