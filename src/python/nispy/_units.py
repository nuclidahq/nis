"""
Times and masses as numbers or as text: 3600, "3600", "1 h", "30 d", "1.5 y"; 1000, "1 kg", "500 g".
The units are not case sensitive: "1 H" is "1 h".
"""

from __future__ import annotations

import math
import re

YEAR = 365.25*86400.0

_TIME = {
    "ns": 1e-9, "us": 1e-6, "µs": 1e-6, "ms": 1e-3,
    "s": 1.0, "sec": 1.0, "second": 1.0, "seconds": 1.0,
    "min": 60.0, "minute": 60.0, "minutes": 60.0,
    "h": 3600.0, "hr": 3600.0, "hour": 3600.0, "hours": 3600.0,
    "d": 86400.0, "day": 86400.0, "days": 86400.0,
    "w": 7*86400.0, "wk": 7*86400.0, "week": 7*86400.0, "weeks": 7*86400.0,
    "y": YEAR, "yr": YEAR, "a": YEAR, "year": YEAR, "years": YEAR,
}

_MASS = {"ug": 1e-6, "µg": 1e-6, "mg": 1e-3, "g": 1.0, "kg": 1e3, "t": 1e6, "tonne": 1e6}

_ENERGY = {"mev": 1e6, "kev": 1e3, "ev": 1.0}

_TEXT = re.compile(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*([a-zA-Zµ]+)\s*$")


def _parse(value, units: dict, what: str, default_unit: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"cannot read the {what} {value!r}")
    try:
        number = float(value)           # a number, or a number as a text ("3600"): in the default unit
    except (TypeError, ValueError):
        match = _TEXT.match(str(value))
        # the units are not case sensitive ("1 H", "1 Y", "1 KG"), except µ
        if not match or match.group(2).lower() not in units:
            raise ValueError(f"cannot read the {what} {value!r}: give a number in {default_unit} or a text like "
                             + {"time": "'30 d'", "mass": "'1 kg'", "energy": "'14 MeV'"}[what]
                             + f" (units: {', '.join(sorted(set(units)))})")
        number = float(match.group(1))*units[match.group(2).lower()]
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"the {what} {value!r} must be 0 or more")
    return number


def seconds(value) -> float:
    """A time in seconds: a number (s) or a text like "1 h", "30 d", "1.5 y" (a year is 365.25 days)."""
    return _parse(value, _TIME, "time", "s")


def grams(value) -> float:
    """A mass in grams: a number (g) or a text like "1 kg", "500 g", "2 t"."""
    return _parse(value, _MASS, "mass", "g")


def electronvolts(value) -> float:
    """An energy in eV: a number (eV) or a text like "14 MeV", "2.5 keV", "0.0253 eV"."""
    return _parse(value, _ENERGY, "energy", "eV")


def format_time(t: float) -> str:
    """A short text for a time in seconds, e.g. 5400 -> '1.5 h'."""
    if t == 0:
        return "0 s"
    if math.isinf(t):
        return "stable"
    for unit, size in (("y", YEAR), ("d", 86400.0), ("h", 3600.0), ("min", 60.0), ("s", 1.0), ("ms", 1e-3),
                       ("µs", 1e-6)):
        if t >= size:
            return f"{t/size:.4g} {unit}"
    return f"{t:.3g} s"
