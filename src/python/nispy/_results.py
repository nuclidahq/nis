"""
The results of a calculation: a Snapshot for each time, in a Result, and the same for more libraries (Comparison).

    result.activity, result.heat        # one value for each time
    result.at("1 d").top(5)             # the main nuclides at one time
    result.of("Co60")                   # one nuclide at each time
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from ._nispy import core
from ._names import name_of, nuclide_names, nuclide_positions, zai_of
from ._units import format_time, seconds

EV = 1.602176634e-19    # J

QUANTITY_UNITS = {"activity": "Bq", "heat": "W", "atoms": "atoms"}


def check_quantity(by: str, allowed=tuple(QUANTITY_UNITS)) -> str:
    if by not in allowed:
        raise ValueError(f"by is one of {', '.join(allowed)}")
    return by


# ---------------------------------------------------------------------------------------------------------------
# tables

@dataclass(frozen=True)
class Row:
    nuclide: str
    value: float
    fraction: float
    half_life: float

    def __iter__(self):
        return iter((self.nuclide, self.value, self.fraction, self.half_life))


class Table(list):
    """rows of (nuclide, value, fraction of the total, half-life in s), printed as a table"""

    def __init__(self, rows, by: str, title: str = ""):
        super().__init__(rows)
        self.by, self.title = by, title

    def __repr__(self) -> str:
        lines = [self.title] if self.title else []
        lines.append(f"  {'nuclide':10s} {QUANTITY_UNITS[self.by]:>12s} {'%':>7s}  half-life")
        for row in self:
            lines.append(f"  {row.nuclide:10s} {row.value:12.4e} {100*row.fraction:7.2f}  {format_time(row.half_life)}")
        return "\n".join(lines)


@dataclass(frozen=True)
class ComparisonRow:
    nuclide: str
    values: dict[str, float | None]
    ratios: dict[str, float | None]

    def __iter__(self):
        return iter((self.nuclide, self.values, self.ratios))


class ComparisonTable(list):
    """
    Rows of ComparisonRow(nuclide, values, ratios): values is {library: value or None}, ratios is {library: value /
    value of the first library, or None} for the other libraries. Printed as a table.
    """

    def __init__(self, rows, names: list, by: str, title: str = ""):
        super().__init__(rows)
        self.names, self.by, self.title = names, by, title

    def __repr__(self) -> str:
        lines = [self.title] if self.title else []
        lines.append(f"  {'nuclide':10s}" + _library_columns(self.names))
        for row in self:
            values = "".join(_cell(row.values[name], 20, "e") for name in self.names)
            ratios = "".join(_cell(row.ratios[name], 9, "f") for name in self.names[1:])
            lines.append(f"  {row.nuclide:10s}{values}{ratios}")
        return "\n".join(lines)


def _cell(value, width: int, kind: str) -> str:
    """a value, or "-" if there is none: 'e' for 1.2345e+06, 'f' for 1.2345"""
    if value is None:
        return f" {'-':>{width}s}"
    return f" {value:{width}.4e}" if kind == "e" else f" {value:{width}.4f}"


def _library_columns(names: list) -> str:
    """the headers of a column for each library, then a column for each ratio to the first library"""
    ratio_names = ["ratio"] if len(names) == 2 else [f"ratio {k + 2}" for k in range(len(names) - 1)]
    return "".join(f" {name[:20]:>20s}" for name in names) + "".join(f" {ratio:>9s}" for ratio in ratio_names)


# ---------------------------------------------------------------------------------------------------------------
# one time

class Snapshot:
    """
    The inventory at one time: atoms, activity (Bq) and decay heat (W), in total and of each nuclide.

    label: the name of the time ("end of irradiation", "1 d"), time: from the start (s), cooling: from the end of the
    last irradiation, or from the start if there was no irradiation (s, None during an irradiation), atoms:
    {nuclide: atoms}, sink: the atoms of the products that NIS does not follow, from the start.
    """

    def __init__(self, label: str, time: float, atoms: dict, library, energy=None, cooling: float | None = None,
                 sink: float = 0.0):
        self.label, self.time, self.atoms, self.library = label, time, atoms, library
        self.cooling, self.sink = cooling, sink
        # the decay data of the calculation: a later change to the library does not change this result
        self._energy = energy if energy is not None else library.energy_data()
        self._values = None          # {quantity: the value of each nuclide}, made when first needed

    def _values_of(self, by: str) -> np.ndarray:
        """the activity, heat or atoms of each nuclide, in the order of the core vectors"""
        if self._values is None:
            # the core vector can have more entries than nuclides (the sink): only the nuclides
            decay_constants = np.asarray(self._energy.decay_constants)
            atoms = np.asarray(core.vector_from_inventory(self.atoms))[:len(decay_constants)]
            joules_per_decay = EV*(np.asarray(self._energy.light_particle) + np.asarray(self._energy.electromagnetic)
                                   + np.asarray(self._energy.heavy_particle))
            activity = decay_constants*atoms
            self._values = {"atoms": atoms, "activity": activity, "heat": activity*joules_per_decay}
        return self._values[by]

    def _half_life(self, name: str) -> float:
        decay_constant = self._energy.decay_constants[nuclide_positions()[name]]
        return math.log(2)/decay_constant if decay_constant > 0 else float("inf")

    @property
    def activity(self) -> float:
        """the total activity in Bq"""
        return float(self._values_of("activity").sum())

    @property
    def heat(self) -> float:
        """the total decay heat in W"""
        return float(self._values_of("heat").sum())

    def of(self, nuclide, by: str = "activity") -> float:
        """the activity (Bq), heat (W) or atoms of one nuclide: 0 if there is none"""
        values = self._values_of(check_quantity(by))
        position = nuclide_positions().get(name_of(zai_of(nuclide)))
        return float(values[position]) if position is not None and position < len(values) else 0.0

    def by_nuclide(self, by: str = "activity") -> dict:
        """{nuclide: value} for "activity" (Bq), "heat" (W) or "atoms", only the nuclides above 0, largest first"""
        values, names = self._values_of(check_quantity(by)), nuclide_names()
        return {names[k]: float(values[k]) for k in np.argsort(-values) if values[k] > 0}

    def top(self, n: int = 10, by: str = "activity") -> Table:
        """the n nuclides with the most activity (or "heat", "atoms")"""
        values = self.by_nuclide(by)
        total = sum(values.values())
        rows = [Row(name, value, value/total if total > 0 else 0.0, self._half_life(name))
                for name, value in list(values.items())[:n]]
        return Table(rows, by, f"{self.label}: {by} {total:.4e} {QUANTITY_UNITS[by]}")

    def _main_nuclide(self, by: str = "activity"):
        """(nuclide, fraction of the total) of the largest nuclide, or None if there is nothing"""
        values = self._values_of(check_quantity(by))
        position = int(np.argmax(values)) if len(values) else 0
        if not len(values) or values[position] <= 0:
            return None
        return nuclide_names()[position], float(values[position]/values.sum())

    def __repr__(self) -> str:
        return f"Snapshot({self.label}: {self.activity:.4e} Bq, {self.heat:.4e} W)"


# ---------------------------------------------------------------------------------------------------------------
# all the times

def _close(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-9)


class Result:
    """
    The results of an irradiation, one Snapshot for each time. print(result) gives a table.

        result.activity, result.heat    # NumPy arrays, one value for each time
        result[-1], result.at("1 d")    # one time: by its index, or by its label or time
        result.of("Co60")               # one nuclide at each time
        result.top(5)                   # the last time
        result.to_pandas()              # nuclides x times (needs pandas)
        result.plot()                   # activity and heat (needs matplotlib)
    """

    def __init__(self, snapshots: list, material, library, description: str, show_start_time: bool = False):
        self.snapshots, self.material, self.library, self.description = snapshots, material, library, description
        self.show_start_time = show_start_time      # print the time from the start (for a schedule)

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

    def of(self, nuclide, by: str = "activity") -> np.ndarray:
        """the activity (Bq), heat (W) or atoms of one nuclide at each time: result.of("Co60")"""
        return np.array([s.of(nuclide, by) for s in self.snapshots])

    def at(self, when) -> Snapshot:
        """
        A Snapshot by its label ("end of irradiation", "1 d") or by a time: a text ("24 h") or seconds (86400). A time
        is the cooling time, else the time from the start. For an index, use result[-1].
        """
        if isinstance(when, str):
            for snapshot in self.snapshots:
                if snapshot.label == when.strip():
                    return snapshot
        try:
            time = seconds(when)
        except ValueError:
            raise KeyError(f"no result {when!r}, the results are: {', '.join(self.labels)}") from None
        for kind in ("cooling", "time"):
            found = [s for s in self.snapshots if getattr(s, kind) is not None and _close(getattr(s, kind), time)]
            if len(found) > 1:
                raise KeyError(f"more than one result at {when!r} ({', '.join(s.label for s in found)}): "
                               "give the label, or use result[i]")
            if found:
                return found[0]
        raise KeyError(f"no result at {when!r}, the results are: {', '.join(self.labels)} "
                       "(for an index, use result[i])")

    def _at_or_last(self, when) -> Snapshot:
        """at(when), or the last time if when is None"""
        return self.snapshots[-1] if when is None else self.at(when)

    def top(self, n: int = 10, by: str = "activity", at=None) -> Table:
        """the n main nuclides at one time (see at()), the last time if at is None"""
        return self._at_or_last(at).top(n, by)

    def to_pandas(self, by: str = "activity"):
        """a DataFrame: one row for each nuclide, one column for each time ("activity", "heat" or "atoms")"""
        import pandas as pd
        columns = {s.label: s.by_nuclide(by) for s in self.snapshots}
        return pd.DataFrame(columns).fillna(0.0)

    def plot(self, axes=None):
        """the activity and the decay heat at each time, in two panels (needs matplotlib). Returns the 2 axes."""
        import matplotlib.pyplot as plt
        if axes is None:
            _, axes = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True)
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
        start_header = f" {'from start':>10s}" if self.show_start_time else ""
        lines = [self.description,
                 f"  {'time':22s}{start_header} {'activity (Bq)':>14s} {'heat (W)':>12s}  main nuclide (activity)"]
        for s in self.snapshots:
            main = s._main_nuclide()
            main_text = f"{main[0]} ({100*main[1]:.0f} %)" if main else "-"
            start = f" {format_time(s.time):>10s}" if self.show_start_time else ""
            lines.append(f"  {s.label:22s}{start} {s.activity:14.4e} {s.heat:12.4e}  {main_text}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------------------------------------------
# more libraries

class Comparison:
    """
    The same irradiation with more than one library. print(comparison) gives the activity and the heat of each
    library at each time, with the ratio to the first library. It works as a dict of {name: Result}.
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

    def top(self, n: int = 10, by: str = "activity", at=None) -> ComparisonTable:
        """the main nuclides (of all the libraries) at one time, with the value of each library and the ratios"""
        values_by_library = {name: r._at_or_last(at).by_nuclide(by) for name, r in self.results.items()}
        nuclides = list(dict.fromkeys(nuclide for values in values_by_library.values() for nuclide in list(values)[:n]))
        names, first = self.names, self.names[0]
        rows = []
        for nuclide in nuclides:
            values = {name: values_by_library[name].get(nuclide) for name in names}
            base = values[first]
            ratios = {name: values[name]/base if values[name] is not None and base else None for name in names[1:]}
            rows.append(ComparisonRow(nuclide, values, ratios))
        label = self.results[first]._at_or_last(at).label
        return ComparisonTable(rows, names, by, f"{label}: {by} ({QUANTITY_UNITS[by]})")

    def plot(self, by: str = "activity", axes=None):
        """the activity (or "heat") of each library, and the ratio to the first one below (needs matplotlib)"""
        check_quantity(by, ("activity", "heat"))
        import matplotlib.pyplot as plt
        if axes is None:
            _, axes = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
        names = self.names
        base = getattr(self.results[names[0]], by)
        for k, (name, result) in enumerate(self.results.items()):
            x, values = np.arange(len(result)), getattr(result, by)
            axes[0].plot(x, values, "o-", color=f"C{k}", label=name)
            ratio = np.divide(values, base, out=np.full(len(values), np.nan), where=base > 0)
            axes[1].plot(x, ratio, "o-", color=f"C{k}")
        first = self.results[names[0]]
        axes[0].set_yscale("log")
        axes[0].set_ylabel("Activity (Bq)" if by == "activity" else "Decay heat (W)")
        axes[0].legend()
        axes[1].set_ylabel(f"Ratio to {names[0]}")
        axes[1].set_xticks(np.arange(len(first)))
        axes[1].set_xticklabels(first.labels, rotation=30, ha="right")
        for ax in axes:
            ax.grid(True, which="major", alpha=0.3)
        axes[0].figure.tight_layout()
        return axes

    def __repr__(self) -> str:
        names = self.names
        first = self.results[names[0]]
        lines = [first.description.rsplit(", ", 1)[0]]       # the description, without the library
        for by in ("activity", "heat"):
            lines.append(f"  {by + ' (' + QUANTITY_UNITS[by] + ')':24s}" + _library_columns(names))
            series = [getattr(self.results[name], by) for name in names]
            for k, label in enumerate(first.labels):
                values = [values_of_library[k] for values_of_library in series]
                ratios = [value/values[0] if values[0] else None for value in values[1:]]
                lines.append(f"  {label:24s}" + "".join(_cell(v, 20, "e") for v in values)
                             + "".join(_cell(r, 9, "f") for r in ratios))
        lines.append(f"  ratio: to {names[0]}")
        return "\n".join(lines)
