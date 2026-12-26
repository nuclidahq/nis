"""
Calculations: irradiate a material, let it decay, or compare libraries.

    w = nis.Material("W", mass="1 kg")
    result = nis.irradiate(w, spectrum="14 MeV", flux=1e14, time="1 y", cooling=["1 h", "1 d", "1 y"])
    print(result)
    result.top(5)
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

from ._library import Library
from ._materials import Material
from ._names import SINK
from ._nispy import core
from ._results import Comparison, Result, Snapshot
from ._spectra import describe_spectrum, spectrum as make_spectrum
from ._units import format_time, seconds

CM2_TO_M2 = 1e4         # the simple API flux is in n/cm²/s, the core flux in n/m²/s


# ---------------------------------------------------------------------------------------------------------------
# the input

def _describe_time(time) -> str:
    """the text of a time for a label: as given if it is a text, else a short time ("1 h" for 3600)"""
    return time.strip() if isinstance(time, str) else format_time(seconds(time))


def _positive_flux(flux) -> float:
    try:
        value = float(flux)
    except (TypeError, ValueError):
        raise ValueError(f"cannot read the flux {flux!r}: give a number in n/cm²/s, e.g. 1e14") from None
    if not math.isfinite(value) or value <= 0:
        raise ValueError("the flux must be above 0 (use cool() for no flux)")
    return value


def _positive_duration(time) -> float:
    duration = seconds(time)
    if duration <= 0:
        raise ValueError(f"the time of a step must be above 0, not {time!r}")
    return duration


def _increasing_times(times, what: str):
    """(the times as given, in seconds) for one time or a list: above 0, each one longer than the one before"""
    if times is None:
        times = []
    times = [times] if isinstance(times, (str, int, float)) else list(times)
    values = [seconds(time) for time in times]
    if (values and values[0] <= 0) or any(later <= earlier for earlier, later in zip(values, values[1:])):
        raise ValueError(f"the {what}: above 0, each one longer than the one before")
    return times, values


def _material(material) -> Material:
    if isinstance(material, Material):
        return material
    raise TypeError("give a nis.Material, e.g. nis.Material('Co59', mass='1 g') or nis.Material(atoms={'Co59': 1e20})")


def _library(library) -> Library:
    return library if isinstance(library, Library) else Library(library)


# ---------------------------------------------------------------------------------------------------------------
# schedules

@dataclass(frozen=True)
class Step:
    duration: float
    flux: float
    spectrum: Any
    label: str

    def __iter__(self):
        return iter((self.duration, self.flux, self.spectrum, self.label))


class Schedule:
    """
    The steps of an irradiation, one after the other. The flux is in n/cm²/s.

        nis.Schedule().irradiate("1 y", flux=1e14).cool("1 d").irradiate("1 w", flux=5e13).cool("1 y")
    """

    def __init__(self) -> None:
        self.steps: list[Step] = []

    def irradiate(self, time, flux: float, spectrum=None, label: str | None = None) -> Schedule:
        """an irradiation for a length of time (a step of "1 d" is 1 day long), with a flux in n/cm²/s"""
        label = label or f"irradiate {_describe_time(time)}"
        self.steps.append(Step(_positive_duration(time), _positive_flux(flux), spectrum, label))
        return self

    def cool(self, time, label: str | None = None) -> Schedule:
        """no flux for a length of time: cool("1 d") then cool("1 d") gives 2 days of cooling"""
        self.steps.append(Step(_positive_duration(time), 0.0, None, label or f"cool {_describe_time(time)}"))
        return self

    def __repr__(self) -> str:
        return "Schedule(" + ", ".join(step.label for step in self.steps) + ")"


def _unique_labels(labels: list) -> list:
    """the labels, with (2), (3), ... after a label that is there already: each result has its own label"""
    count, unique = {}, []
    for label in labels:
        count[label] = count.get(label, 0) + 1
        unique.append(label if count[label] == 1 else f"{label} ({count[label]})")
    return unique


# ---------------------------------------------------------------------------------------------------------------
# the calculation

def _run(material: Material, library: Library, steps: list, default_spectrum) -> list:
    """do the steps one after the other: a Snapshot at the end of each step"""
    atoms, time, sink, end_of_irradiation = dict(material.atoms), 0.0, 0.0, 0.0
    energy = library.energy_data()      # the snapshots keep the decay data of the calculation
    snapshots = []
    for step, label in zip(steps, _unique_labels([step.label for step in steps])):
        atoms = _atoms_after(step, atoms, library, default_spectrum)
        time += step.duration
        # the products that NIS does not follow (the sink): a total, they do not go to the next step
        sink += atoms.pop(SINK, 0.0)
        irradiated = step.flux > 0
        if irradiated:
            end_of_irradiation = time
        # the cooling time is from the end of the last irradiation, or from the start before any irradiation
        cooling = None if irradiated else time - end_of_irradiation
        snapshots.append(Snapshot(label, time, atoms, library, energy, cooling=cooling, sink=sink))
    return snapshots


def _atoms_after(step: Step, atoms: dict, library: Library, default_spectrum) -> dict:
    """the atoms at the end of one step"""
    model = core.BasicModel()
    model.nuclides = atoms
    if step.flux > 0:
        chosen = step.spectrum if step.spectrum is not None else default_spectrum
        if chosen is None:
            raise ValueError("an irradiation step needs a spectrum (give spectrum=...)")
        groups = make_spectrum(chosen)
        model.spectrum = groups
        model.steps = [core.TimeStep(step.duration, step.flux*CM2_TO_M2)]
        results = core.compute_steps(model, library.decay_mat(), library.reaction_mat(groups))
    else:
        model.steps = [core.TimeStep(step.duration)]
        results = core.compute_steps(model, library.decay_mat())
    return dict(results[-1].nuclides)


def _describe(material: Material, what: str, library: Library) -> str:
    return f"{material.name} ({material.mass:.4g} g), {what}, {library.title}"


def irradiate(material, spectrum=None, flux: float | None = None, time=None, cooling=(), *, library="jeff4",
              schedule: Schedule | None = None) -> Result:
    """
    Irradiate a material, then let it cool.

        nis.irradiate(nis.Material("W", mass="1 kg"), spectrum="14 MeV", flux=1e14, time="1 y",
                      cooling=["1 h", "1 d", "30 d", "1 y"])

    flux:     the total neutron flux in n/cm²/s (only the shape of the spectrum matters).
    time:     the irradiation time, e.g. "1 y" or a number of seconds.
    cooling:  the times after the end of the irradiation for the results, e.g. ["1 h", "1 d"], or one time.
    library:  a library name ("jeff4") or a nis.Library, e.g. one with changed data.
    schedule: a nis.Schedule in place of flux, time and cooling, for more steps (then spectrum is the spectrum of
              the steps that have none).
    """
    material, library = _material(material), _library(library)
    if schedule is not None:
        return _irradiate_schedule(material, library, schedule, spectrum, flux, time, cooling)
    if time is None or flux is None or spectrum is None:
        raise ValueError("give spectrum, flux and time (or a schedule)")
    flux = _positive_flux(flux)
    cooling, cooling_seconds = _increasing_times(
        cooling, "cooling times are the times after the end of the irradiation")
    steps = [Step(_positive_duration(time), flux, None, "end of irradiation")]
    steps += [Step(end - start, 0.0, None, _describe_time(given))
              for start, end, given in zip([0.0] + cooling_seconds[:-1], cooling_seconds, cooling)]
    what = f"{describe_spectrum(spectrum)} at {flux:g} n/cm²/s for {_describe_time(time)}"
    return Result(_run(material, library, steps, spectrum), material, library, _describe(material, what, library))


def _irradiate_schedule(material, library, schedule: Schedule, spectrum, flux, time, cooling) -> Result:
    cooling_given = cooling is not None and len([cooling] if isinstance(cooling, (str, int, float)) else cooling) > 0
    if flux is not None or time is not None or cooling_given:
        raise ValueError("give a schedule, or flux, time and cooling: not both (a schedule has its own steps)")
    if not schedule.steps:
        raise ValueError("the schedule has no steps")
    snapshots = _run(material, library, schedule.steps, spectrum)
    return Result(snapshots, material, library, _describe(material, repr(schedule), library), show_start_time=True)


def decay(material, times, *, library="jeff4") -> Result:
    """
    Let a material decay, with no neutrons: the results at each time from the start (a list, or one time).

        nis.decay(nis.Material("Co60", mass="1 g"), ["1 y", "5 y", "10 y"])
    """
    material, library = _material(material), _library(library)
    times, values = _increasing_times(times, "times are from the start")
    if not values:
        raise ValueError("the times are from the start: give one or more, e.g. ['1 d', '1 y']")
    steps = [Step(end - start, 0.0, None, _describe_time(given))
             for start, end, given in zip([0.0] + values[:-1], values, times)]
    return Result(_run(material, library, steps, None), material, library, _describe(material, "decay", library))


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
    libraries = _named_libraries(libraries)
    if len(libraries) < 2:
        raise ValueError("compare needs 2 libraries or more")
    return Comparison({name: irradiate(material, library=library, **kwargs) for name, library in libraries.items()})


def _named_libraries(libraries) -> dict:
    """{name: library}: a dict as it is, or a list named by the titles"""
    if isinstance(libraries, dict):
        return dict(libraries)
    libraries = [_library(library) for library in libraries]
    titles = [library.title for library in libraries]
    for title in titles:
        if titles.count(title) > 1:
            raise ValueError(f"two libraries have the title {title!r}: give a dict {{name: library}}, or a "
                             "title, e.g. lib.copy('changed')")
    return dict(zip(titles, libraries))
