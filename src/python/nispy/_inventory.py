"""
Materials, spectra and irradiations, with the results as tables.

    w = nis.Material("W", mass="1 kg")
    result = nis.irradiate(w, spectrum="14 MeV", flux=1e14, time="1 y", cooling=["1 h", "1 d", "1 y"])
    print(result)
    result.top(5)
"""

from __future__ import annotations

import math
from collections import namedtuple

import numpy as np

from ._abundances import ABUNDANCES, ISOTOPE_MASSES
from ._library import _ELEMENTS, Library, name_of, zai_of
from ._nispy import core, data as _cdata, zai as _zai
from ._units import electronvolts, format_time, grams, seconds

AVOGADRO = 6.02214076e23
EV = 1.602176634e-19    # J


# ---------------------------------------------------------------------------------------------------------------
# materials

def _molar_mass(nuclide: str) -> float:
    return ISOTOPE_MASSES.get(nuclide, float(_zai.get_a(zai_of(nuclide))))


def _element_or_nuclide(name: str):
    """{nuclide: atom fraction} of an element ("W", natural) or a nuclide ("W184")"""
    key = name.strip()
    symbol = key[:1].upper() + key[1:].lower()
    if symbol in ABUNDANCES:
        return dict(ABUNDANCES[symbol])
    if symbol in _ELEMENTS:
        raise ValueError(f"{symbol} has no natural isotopes: give a nuclide, e.g. {symbol}{_example_a(symbol)}")
    return {name_of(zai_of(key)): 1.0}


# a long-lived nuclide of the elements that have no natural isotopes, for the messages
_LONG_LIVED = {"Tc": 99, "Pm": 147, "Po": 210, "At": 211, "Rn": 222, "Fr": 223, "Ra": 226, "Ac": 227, "Pa": 231,
               "Np": 237, "Pu": 239, "Am": 241, "Cm": 244, "Bk": 247, "Cf": 251, "Es": 252, "Fm": 257}


def _display(part: str) -> str:
    """the name of an element ("Fe") or a nuclide ("Fe56") as NIS writes it"""
    key = part.strip()
    symbol = key[:1].upper() + key[1:].lower()
    return symbol if symbol in ABUNDANCES else name_of(zai_of(key))


def _example_a(symbol: str) -> int:
    """the mass number of a nuclide of an element that NIS follows, for an example in a message"""
    if symbol in _LONG_LIVED:
        return _LONG_LIVED[symbol]
    z = _ELEMENTS[symbol]
    found = sorted(int(n) % 10000 // 10 for n in _cdata.ALL_ZAIS() if int(n) // 10000 == z and int(n) % 10 == 0)
    return found[len(found)//2] if found else 1


class Material:
    """
    A material as atoms of each nuclide.

        Material("W", mass="1 kg")                                  # natural tungsten
        Material({"Fe": 0.70, "Cr": 0.18, "Ni": 0.12}, mass="1 kg")  # mass fractions of elements or nuclides
        Material({"Li6": 0.9, "Li7": 0.1}, mass="10 g", fractions="atom")
        Material(atoms={"Co59": 1e20})                              # the atoms, as they are

    An element has its natural isotopes (NIST). The fractions are normalised to a sum of 1.
    """

    def __init__(self, composition=None, mass=None, *, fractions: str = "mass", atoms: dict = None,
                 name: str = None):
        if atoms is not None:
            if composition is not None or mass is not None:
                raise ValueError("give atoms, or a composition and a mass, not both")
            self.atoms = {name_of(zai_of(n)): float(a) for n, a in atoms.items()}
            if any(not math.isfinite(a) or a < 0 for a in self.atoms.values()):
                raise ValueError("the atoms must be 0 or more")
            if not self.atoms:
                raise ValueError("a material needs atoms, e.g. Material(atoms={'Co59': 1e20})")
            self.mass = sum(a*_molar_mass(n) for n, a in self.atoms.items())/AVOGADRO
            self.name = name or ", ".join(self.atoms)
            return
        if composition is None or mass is None:
            raise ValueError("a material needs a composition and a mass, e.g. Material('W', mass='1 kg')")
        if fractions not in ("mass", "atom"):
            raise ValueError("fractions is 'mass' or 'atom'")
        parts = {composition: 1.0} if isinstance(composition, str) else dict(composition)
        total = sum(parts.values())
        if total <= 0 or any(f < 0 for f in parts.values()):
            raise ValueError("the fractions must be 0 or more, with a sum above 0")
        self.mass = grams(mass)
        isotopes = {part: _element_or_nuclide(part) for part in parts}
        molar = {part: sum(f*_molar_mass(n) for n, f in iso.items()) for part, iso in isotopes.items()}
        if fractions == "mass":
            moles = {part: self.mass*f/total/molar[part] for part, f in parts.items()}
        else:
            per_mole = sum(f/total*molar[part] for part, f in parts.items())
            moles = {part: self.mass/per_mole*f/total for part, f in parts.items()}
        self.atoms = {}
        for part, iso in isotopes.items():
            for nuclide, f in iso.items():
                self.atoms[nuclide] = self.atoms.get(nuclide, 0.0) + moles[part]*f*AVOGADRO
        self.name = name or ", ".join(_display(part) for part in parts)

    def __repr__(self) -> str:
        n = len(self.atoms)
        return f"Material({self.name}, {self.mass:.4g} g, {n} nuclide{'' if n == 1 else 's'})"


# ---------------------------------------------------------------------------------------------------------------
# spectra

_GRID = np.logspace(-5, math.log10(2e7), 601)


def _shape(phi) -> core.Spectrum:
    mid = np.sqrt(_GRID[1:]*_GRID[:-1])
    values = np.array([phi(e) for e in mid])*np.diff(_GRID)
    return core.Spectrum(list(_GRID), list(values/values.sum()))


_NAMED = {
    "thermal": lambda: _shape(lambda e: e*math.exp(-e/0.0253)),
    "maxwellian": lambda: _shape(lambda e: e*math.exp(-e/0.0253)),
    "fission": lambda: _shape(lambda e: math.exp(-e/0.988e6)*math.sinh(math.sqrt(2.249e-6*e))),
    "watt": lambda: _shape(lambda e: math.exp(-e/0.988e6)*math.sinh(math.sqrt(2.249e-6*e))),
}
_FUSION = {"dt": 14.1e6, "d-t": 14.1e6, "fusion": 14.1e6, "dd": 2.45e6, "d-d": 2.45e6}


def spectrum(kind, values=None) -> core.Spectrum:
    """
    A neutron spectrum (only its shape matters, the flux of a step sets the total):

        spectrum("14 MeV"), spectrum("2.5 MeV")   # all the neutrons at one energy
        spectrum("dt")                            # D-T fusion, 14.1 MeV ("dd": 2.45 MeV)
        spectrum("thermal")                       # a Maxwellian at room temperature
        spectrum("fission")                       # the Watt spectrum of U235
        spectrum(bounds, values)                  # bounds in eV (one more than values), the flux in each group
    """
    if isinstance(kind, core.Spectrum):
        return kind
    if values is not None:
        bounds, values = [float(b) for b in kind], [float(v) for v in values]
        if len(bounds) != len(values) + 1:
            raise ValueError(f"a spectrum has one more bound than values: {len(bounds)} bounds, {len(values)} values")
        if any(b <= a for a, b in zip(bounds, bounds[1:])) or bounds[0] < 0:
            raise ValueError("the bounds of a spectrum (eV) must go up, from 0 or more")
        if any(not math.isfinite(v) or v < 0 for v in values) or sum(values) <= 0:
            raise ValueError("the values of a spectrum must be 0 or more, with a sum above 0")
        return core.Spectrum(bounds, values)
    if isinstance(kind, (tuple, list)) and len(kind) == 2:
        return spectrum(kind[0], kind[1])
    key = str(kind).strip().lower().replace(" ", "")
    if key in _NAMED:
        return _NAMED[key]()
    energy = _FUSION.get(key)
    if energy is None:
        try:
            energy = electronvolts(kind)
        except ValueError:
            energy = None
    if energy is None or energy <= 0:
        raise ValueError(f"cannot make a spectrum from {kind!r}: give e.g. '14 MeV', 'dt', 'thermal', 'fission' "
                         "or (bounds, values)")
    return core.Spectrum([0.995*energy, 1.005*energy], [1.0])


def _time_text(time) -> str:
    """the text of a time for a label: as given if it is a text, else a short time ("1 h" for 3600)"""
    return time.strip() if isinstance(time, str) else format_time(seconds(time))


def _spectrum_text(s) -> str:
    if isinstance(s, str):
        return s.strip()
    s = spectrum(s)
    groups = len(s.y)
    return f"{groups} group{'' if groups == 1 else 's'} {s.x[0]:.3g}-{s.x[-1]:.3g} eV"


def _flux(flux) -> float:
    try:
        value = float(flux)
    except (TypeError, ValueError):
        raise ValueError(f"cannot read the flux {flux!r}: give a number in n/cm²/s, e.g. 1e14") from None
    if not math.isfinite(value) or value <= 0:
        raise ValueError("the flux must be above 0 (use cool() for no flux)")
    return value


def _step_time(time) -> float:
    value = seconds(time)
    if value <= 0:
        raise ValueError(f"the time of a step must be above 0, not {time!r}")
    return value


def _times(times) -> list:
    """a list of times: one time ("1 d", 3600) is a list of one"""
    return [times] if isinstance(times, (str, int, float)) else list(times)


# ---------------------------------------------------------------------------------------------------------------
# schedules

Step = namedtuple("Step", "dt flux spectrum label")


class Schedule:
    """
    The steps of an irradiation, one after the other. The flux is in n/cm²/s.

        nis.Schedule().irradiate("1 y", flux=1e14).cool("1 d").irradiate("1 w", flux=5e13).cool("1 y")
    """

    def __init__(self):
        self.steps = []

    def irradiate(self, time, flux: float, spectrum=None, label: str = None) -> "Schedule":
        """an irradiation for a length of time (a step of "1 d" is 1 day long), with a flux in n/cm²/s"""
        flux = _flux(flux)
        self.steps.append(Step(_step_time(time), flux, spectrum, label or f"irradiate {_time_text(time)}"))
        return self

    def cool(self, time, label: str = None) -> "Schedule":
        """no flux for a length of time: cool("1 d") then cool("1 d") gives 2 days of cooling"""
        self.steps.append(Step(_step_time(time), 0.0, None, label or f"cool {_time_text(time)}"))
        return self

    def __repr__(self) -> str:
        return "Schedule(" + ", ".join(s.label for s in self.steps) + ")"


# ---------------------------------------------------------------------------------------------------------------
# results

_NAMES = None


def _names() -> list:
    global _NAMES
    if _NAMES is None:
        _NAMES = [name_of(z) for z in _cdata.ALL_ZAIS()]
    return _NAMES


_INDEX = None


def _index() -> dict:
    global _INDEX
    if _INDEX is None:
        _INDEX = {name: k for k, name in enumerate(_names())}
    return _INDEX


Row = namedtuple("Row", "nuclide value fraction half_life")
_UNITS = {"activity": "Bq", "heat": "W", "atoms": "atoms"}


class Table(list):
    """rows of (nuclide, value, fraction of the total, half-life in s), printed as a table"""

    def __init__(self, rows, by: str, title: str = ""):
        super().__init__(rows)
        self.by, self.title = by, title

    def __repr__(self) -> str:
        lines = [self.title] if self.title else []
        lines.append(f"  {'nuclide':10s} {_UNITS[self.by]:>12s} {'%':>7s}  half-life")
        for r in self:
            lines.append(f"  {r.nuclide:10s} {r.value:12.4e} {100*r.fraction:7.2f}  {format_time(r.half_life)}")
        return "\n".join(lines)


class Snapshot:
    """
    The inventory at one time: atoms, activity (Bq) and decay heat (W), in total and of each nuclide.

    label: the name of the time ("end of irradiation", "1 d"), time: from the start (s), cooling: from the end of the
    last irradiation, or from the start if there was no irradiation (s, None during an irradiation), atoms:
    {nuclide: atoms}, sink: the atoms of the products that NIS does not follow, from the start.
    """

    def __init__(self, label: str, time: float, atoms: dict, library: Library, energy=None):
        self.label, self.time, self.atoms, self.library = label, time, atoms, library
        self.cooling, self.sink = None, 0.0
        self._per = None
        # the decay data of the calculation: a later change to the library does not change this result
        self._energy = energy if energy is not None else library.energy_data()

    def _half_life(self, name: str) -> float:
        lam = self._energy.decay_constants[_index()[name]]
        return math.log(2)/lam if lam > 0 else float("inf")

    def _values(self):
        if self._per is None:
            energy = self._energy
            vector = np.asarray(core.vector_from_inventory(self.atoms))
            lam = np.asarray(energy.decay_constants)
            n = vector[:len(lam)]
            joules = (np.asarray(energy.light_particle) + np.asarray(energy.electromagnetic)
                      + np.asarray(energy.heavy_particle))*EV
            self._per = {"atoms": n, "activity": lam*n, "heat": lam*n*joules}
        return self._per

    @property
    def activity(self) -> float:
        """the total activity in Bq"""
        return float(self._values()["activity"].sum())

    @property
    def heat(self) -> float:
        """the total decay heat in W"""
        return float(self._values()["heat"].sum())

    def of(self, nuclide, by: str = "activity") -> float:
        """the activity (Bq), heat (W) or atoms of one nuclide: 0 if there is none"""
        if by not in _UNITS:
            raise ValueError(f"by is one of {', '.join(_UNITS)}")
        k = _index().get(name_of(zai_of(nuclide)))
        values = self._values()[by]
        return float(values[k]) if k is not None and k < len(values) else 0.0

    def by_nuclide(self, by: str = "activity") -> dict:
        """{nuclide: value} for "activity" (Bq), "heat" (W) or "atoms", only the nuclides above 0, largest first"""
        if by not in _UNITS:
            raise ValueError(f"by is one of {', '.join(_UNITS)}")
        values, names = self._values()[by], _names()
        order = np.argsort(-values)
        return {names[k]: float(values[k]) for k in order if values[k] > 0}

    def top(self, n: int = 10, by: str = "activity") -> Table:
        """the n nuclides with the most activity (or "heat", "atoms")"""
        values = self.by_nuclide(by)
        total = sum(values.values())
        rows = [Row(name, v, v/total if total > 0 else 0.0, self._half_life(name))
                for name, v in list(values.items())[:n]]
        return Table(rows, by, f"{self.label}: {by} {total:.4e} {_UNITS[by]}")

    def __repr__(self) -> str:
        return f"Snapshot({self.label}: {self.activity:.4e} Bq, {self.heat:.4e} W)"


class Result:
    """
    The results of an irradiation, one Snapshot for each time. print(result) gives a table.

        result.activity, result.heat    # NumPy arrays, one value for each time
        result[-1], result.at("1 d")    # one time: by its index, or by its label or time
        result.top(5)                   # the last time
        result.to_pandas()              # nuclides x times (needs pandas)
        result.plot()                   # activity and heat (needs matplotlib)
    """

    def __init__(self, snapshots: list, material: Material, library: Library, description: str):
        self.snapshots, self.material, self.library, self.description = snapshots, material, library, description

    def __len__(self) -> int:
        return len(self.snapshots)

    def __iter__(self):
        return iter(self.snapshots)

    def __getitem__(self, index) -> Snapshot:
        return self.snapshots[index]

    @property
    def labels(self) -> list:
        return [s.label for s in self.snapshots]

    @property
    def times(self) -> np.ndarray:
        """the time of each result from the start, in s"""
        return np.array([s.time for s in self.snapshots])

    @property
    def activity(self) -> np.ndarray:
        return np.array([s.activity for s in self.snapshots])

    @property
    def heat(self) -> np.ndarray:
        return np.array([s.heat for s in self.snapshots])

    def at(self, when) -> Snapshot:
        """
        A Snapshot by its label ("end of irradiation", "1 d") or by a time: a text ("24 h") or seconds (86400). A time
        is the cooling time, else the time from the start. For an index, use result[-1].
        """
        if isinstance(when, str):
            for s in self.snapshots:
                if s.label == when.strip():
                    return s
        try:
            t = seconds(when)
        except ValueError:
            raise KeyError(f"no result {when!r}, the results are: {', '.join(self.labels)}") from None
        for key in ("cooling", "time"):
            found = [s for s in self.snapshots if getattr(s, key) is not None
                     and math.isclose(getattr(s, key), t, rel_tol=1e-9, abs_tol=1e-9)]
            if len(found) > 1:
                raise KeyError(f"more than one result at {when!r} ({', '.join(s.label for s in found)}): "
                               "give the label, or use result[i]")
            if found:
                return found[0]
        raise KeyError(f"no result at {when!r}, the results are: {', '.join(self.labels)} "
                       "(for an index, use result[i])")

    def _at(self, when) -> Snapshot:
        return self.snapshots[-1] if when is None else self.at(when)

    def of(self, nuclide, by: str = "activity") -> np.ndarray:
        """the activity (Bq), heat (W) or atoms of one nuclide at each time: result.of("Co60")"""
        return np.array([s.of(nuclide, by) for s in self.snapshots])

    def top(self, n: int = 10, by: str = "activity", at=None) -> Table:
        """the n main nuclides at one time (see at()), the last time if at is None"""
        return self._at(at).top(n, by)

    def to_pandas(self, by: str = "activity"):
        """a DataFrame: one row for each nuclide, one column for each time ("activity", "heat" or "atoms")"""
        import pandas as pd
        columns = {s.label: s.by_nuclide(by) for s in self.snapshots}
        return pd.DataFrame(columns).fillna(0.0)

    def plot(self, axes=None):
        """the activity and the decay heat at each time, in two panels (needs matplotlib). Returns the 2 axes."""
        import matplotlib.pyplot as plt
        if axes is None:
            fig, axes = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True)
        x = np.arange(len(self))
        for ax, values, label, color in ((axes[0], self.activity, "Activity (Bq)", "C0"),
                                         (axes[1], self.heat, "Decay heat (W)", "C1")):
            ax.plot(x, values, "o-", color=color)
            ax.set_yscale("log")
            ax.set_ylabel(label)
            ax.grid(True, which="major", alpha=0.3)
        axes[1].set_xticks(x)
        axes[1].set_xticklabels(self.labels, rotation=30, ha="right")
        axes[0].set_title(self.description, fontsize=10)
        axes[0].figure.tight_layout()
        return axes

    def __repr__(self) -> str:
        start = getattr(self, "_show_start", False)
        lines = [self.description, f"  {'time':22s}" + (f" {'from start':>10s}" if start else "")
                 + f" {'activity (Bq)':>14s} {'heat (W)':>12s}  main nuclide (activity)"]
        for s in self.snapshots:
            top = s.top(1)
            main = f"{top[0].nuclide} ({100*top[0].fraction:.0f} %)" if top else "-"
            lines.append(f"  {s.label:22s}" + (f" {format_time(s.time):>10s}" if start else "")
                         + f" {s.activity:14.4e} {s.heat:12.4e}  {main}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------------------------------------------
# irradiate and compare

def _library(library) -> Library:
    return library if isinstance(library, Library) else Library(library)


def _material(material) -> Material:
    if isinstance(material, Material):
        return material
    raise TypeError("give a nis.Material, e.g. nis.Material('Co59', mass='1 g') or nis.Material(atoms={'Co59': 1e20})")


def irradiate(material, spectrum=None, flux: float = None, time=None, cooling=(), *, library="jeff4",
              schedule: Schedule = None) -> Result:
    """
    Irradiate a material, then let it cool.

        nis.irradiate(nis.Material("W", mass="1 kg"), spectrum="14 MeV", flux=1e14, time="1 y",
                      cooling=["1 h", "1 d", "30 d", "1 y"])

    flux:     the total neutron flux in n/cm²/s (only the shape of the spectrum matters).
    time:     the irradiation time, e.g. "1 y" or a number of seconds.
    cooling:  the times after the end of the irradiation for the results, e.g. ["1 h", "1 d"], or one time.
    library:  a library name ("jeff4") or a nis.Library, e.g. one with changed data.
    schedule: a nis.Schedule in place of time and cooling, for more steps (then spectrum is the default spectrum
              of its steps, and flux is not used).
    """
    material, library, cooling = _material(material), _library(library), _times(cooling)
    if schedule is not None and (flux is not None or time is not None or len(cooling) > 0):
        raise ValueError("give a schedule, or flux, time and cooling: not both (a schedule has its own steps)")
    if schedule is None:
        if time is None or flux is None or spectrum is None:
            raise ValueError("give spectrum, flux and time (or a schedule)")
        times = [seconds(c) for c in cooling]
        if any(b <= a for a, b in zip(times, times[1:])) or (times and times[0] <= 0):
            raise ValueError("the cooling times are the times after the end of the irradiation: above 0, "
                             "each one longer than the one before")
        flux = _flux(flux)
        steps = [Step(_step_time(time), flux, None, "end of irradiation")]
        steps += [Step(b - a, 0.0, None, _time_text(c)) for a, b, c in zip([0.0] + times, times, cooling)]
        description = (f"{material.name} ({material.mass:.4g} g), {_spectrum_text(spectrum)} at {flux:g} n/cm²/s "
                       f"for {_time_text(time)}, {library.title}")
    else:
        steps = schedule.steps
        description = f"{material.name} ({material.mass:.4g} g), {schedule}, {library.title}"
    if not steps:
        raise ValueError("the schedule has no steps")
    labels = _unique([step.label for step in steps])

    # the cooling time is from the end of the last irradiation, or from the start before any irradiation
    atoms, t, snapshots, end_of_irradiation, sink = dict(material.atoms), 0.0, [], 0.0, 0.0
    energy = library.energy_data()
    for step, label in zip(steps, labels):
        model = core.BasicModel()
        model.nuclides = atoms
        if step.flux > 0:
            s = step.spectrum if step.spectrum is not None else spectrum
            if s is None:
                raise ValueError("an irradiation step needs a spectrum (give spectrum=...)")
            core_spectrum = globals()["spectrum"](s)
            model.spectrum = core_spectrum
            model.steps = [core.TimeStep(step.dt, step.flux*1e4)]      # n/cm²/s to n/m²/s
            results = core.compute_steps(model, library.decay_mat(), library.reaction_mat(core_spectrum))
        else:
            model.steps = [core.TimeStep(step.dt)]
            results = core.compute_steps(model, library.decay_mat())
        atoms, t = dict(results[-1].nuclides), t + step.dt
        # the products that NIS does not follow (the sink): a total, they do not go to the next step
        sink += atoms.pop("SINK", 0.0)
        snapshot = Snapshot(label, t, atoms, library, energy)
        snapshot.sink = sink
        if step.flux > 0:
            end_of_irradiation = t
        snapshot.cooling = None if step.flux > 0 else t - end_of_irradiation
        snapshots.append(snapshot)
    result = Result(snapshots, material, library, description)
    result._show_start = schedule is not None
    return result


def _unique(labels: list) -> list:
    """the labels, with (2), (3), ... after a label that is there already: each result has its own label"""
    seen, unique = {}, []
    for label in labels:
        seen[label] = seen.get(label, 0) + 1
        unique.append(label if seen[label] == 1 else f"{label} ({seen[label]})")
    return unique


def decay(material, times, *, library="jeff4") -> Result:
    """
    Let a material decay, with no neutrons: the results at each time from the start (a list, or one time).

        nis.decay(nis.Material("Co60", mass="1 g"), ["1 y", "5 y", "10 y"])
    """
    material, library, times = _material(material), _library(library), _times(times)
    values = [seconds(x) for x in times]
    if not values or values[0] <= 0 or any(b <= a for a, b in zip(values, values[1:])):
        raise ValueError("the times are from the start: above 0, each one longer than the one before")
    schedule = Schedule()
    for start, end, label in zip([0.0] + values, values, times):
        schedule.cool(end - start, label=_time_text(label))
    result = irradiate(material, library=library, schedule=schedule)
    result._show_start = False
    result.description = f"{material.name} ({material.mass:.4g} g), decay, {library.title}"
    return result


class Comparison:
    """
    The same irradiation with more than one library. print(comparison) gives the activity and the heat of each
    library at each time, with the ratio to the first library.
    """

    def __init__(self, results: dict):
        self.results = results

    def __getitem__(self, name) -> Result:
        return self.results[name]

    def __len__(self) -> int:
        return len(self.results)

    def __iter__(self):
        """the names of the libraries, as for a dict"""
        return iter(self.results)

    def __contains__(self, name) -> bool:
        return name in self.results

    @property
    def names(self) -> list:
        """the names of the libraries: the first one is the base of the ratios"""
        return list(self.results)

    def items(self):
        """(name, Result) for each library"""
        return self.results.items()

    def top(self, n: int = 10, by: str = "activity", at=None) -> "ComparisonTable":
        """the main nuclides (of all the libraries) at one time, with the value of each library and the ratios"""
        tables = {name: r._at(at).by_nuclide(by) for name, r in self.results.items()}
        nuclides = []
        for values in tables.values():
            for nuclide in list(values)[:n]:
                if nuclide not in nuclides:
                    nuclides.append(nuclide)
        names = list(tables)
        rows = []
        for nuclide in nuclides:
            values = {name: tables[name].get(nuclide) for name in names}
            first = values[names[0]]
            ratios = {name: (values[name]/first if values[name] is not None and first else None) for name in names[1:]}
            rows.append(ComparisonRow(nuclide, values, ratios))
        label = self.results[names[0]]._at(at).label
        return ComparisonTable(rows, names, by, f"{label}: {by} ({_UNITS[by]})")

    def plot(self, by: str = "activity", axes=None):
        """the activity (or "heat") of each library, and the ratio to the first one below (needs matplotlib)"""
        if by not in ("activity", "heat"):
            raise ValueError("by is activity or heat")
        import matplotlib.pyplot as plt
        if axes is None:
            fig, axes = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
        names = list(self.results)
        first = getattr(self.results[names[0]], by)
        for k, (name, r) in enumerate(self.results.items()):
            x, values = np.arange(len(r)), getattr(r, by)
            axes[0].plot(x, values, "o-", color=f"C{k}", label=name)
            ratio = np.divide(values, first, out=np.full(len(values), np.nan), where=first > 0)
            axes[1].plot(x, ratio, "o-", color=f"C{k}")
        r = self.results[names[0]]
        axes[0].set_yscale("log")
        axes[0].set_ylabel("Activity (Bq)" if by == "activity" else "Decay heat (W)")
        axes[0].legend()
        axes[1].set_ylabel(f"Ratio to {names[0]}")
        axes[1].set_xticks(np.arange(len(r)))
        axes[1].set_xticklabels(r.labels, rotation=30, ha="right")
        for ax in axes:
            ax.grid(True, which="major", alpha=0.3)
        axes[0].figure.tight_layout()
        return axes

    def __repr__(self) -> str:
        names = list(self.results)
        first = self.results[names[0]]
        lines = [first.description.rsplit(", ", 1)[0]]
        for by, unit in (("activity", "Bq"), ("heat", "W")):
            lines.append(f"  {by + ' (' + unit + ')':24s}" + "".join(f" {name[:20]:>20s}" for name in names)
                         + "".join(f" {ratio:>9s}" for ratio in _ratio_names(names)))
            for k, label in enumerate(first.labels):
                values = [getattr(self.results[name], by)[k] for name in names]
                lines.append(f"  {label:24s}" + "".join(f" {v:20.4e}" for v in values)
                             + "".join(f" {v/values[0]:9.4f}" if values[0] else f" {'-':>9s}" for v in values[1:]))
        lines.append(f"  ratio: to {names[0]}")
        return "\n".join(lines)


def _ratio_names(names: list) -> list:
    return ["ratio"] if len(names) == 2 else [f"ratio {k + 2}" for k in range(len(names) - 1)]


ComparisonRow = namedtuple("ComparisonRow", "nuclide values ratios")


class ComparisonTable(list):
    """
    Rows of ComparisonRow(nuclide, values, ratios): values is {library: value or None}, ratios is {library: value /
    value of the first library, or None} for the other libraries. Printed as a table.
    """

    def __init__(self, rows, names: list, by: str, title: str = ""):
        super().__init__(rows)
        self.names, self.by, self.title = names, by, title

    def __repr__(self) -> str:
        names = self.names
        lines = [self.title] if self.title else []
        lines.append("  " + f"{'nuclide':10s}" + "".join(f" {name[:20]:>20s}" for name in names)
                     + "".join(f" {ratio:>9s}" for ratio in _ratio_names(names)))
        for row in self:
            cells = "".join(f" {row.values[name]:20.4e}" if row.values[name] is not None else f" {'-':>20s}"
                            for name in names)
            ratios = "".join(f" {row.ratios[name]:9.4f}" if row.ratios[name] is not None else f" {'-':>9s}"
                             for name in names[1:])
            lines.append(f"  {row.nuclide:10s}{cells}{ratios}")
        return "\n".join(lines)


def compare(material, libraries, **kwargs) -> Comparison:
    """
    The same irradiation with more than one library (the arguments of irradiate).

        nis.compare(w, {"JEFF-4.0": "jeff4", "changed": changed_library}, spectrum="14 MeV", flux=1e14,
                    time="1 y", cooling=["1 d", "1 y"])

    libraries: {name: library name or nis.Library}, or a list of them (then the titles are the names).
    """
    if "library" in kwargs:
        raise ValueError("give the libraries in `libraries`, not library=: compare(material, {'a': lib1, 'b': lib2}, "
                         "...)")
    if not isinstance(libraries, dict):
        libraries = [_library(lib) for lib in libraries]
        titles = [lib.title for lib in libraries]
        for title in titles:
            if titles.count(title) > 1:
                raise ValueError(f"two libraries have the title {title!r}: give a dict {{name: library}}, or a "
                                 "title, e.g. lib.copy('changed')")
        libraries = dict(zip(titles, libraries))
    if len(libraries) < 2:
        raise ValueError("compare needs 2 libraries or more")
    return Comparison({name: irradiate(material, library=lib, **kwargs) for name, lib in libraries.items()})
