"""
Neutron spectra: a named shape ("thermal", "fission"), one energy ("14 MeV", "dt"), or your own groups.

    spectrum("14 MeV"), spectrum("thermal"), spectrum([1e-5, 1.0, 2e7], [0.3, 0.7])
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from ._nispy import core
from ._units import electronvolts

# the group bounds of the named shapes: 600 groups, the same width on a log scale, from 1e-5 eV to 20 MeV
_SHAPE_BOUNDS = np.logspace(-5, math.log10(2e7), 601)
_THERMAL_KT = 0.0253                     # eV, room temperature
_WATT_A, _WATT_B = 0.988e6, 2.249e-6     # eV, 1/eV: the Watt spectrum of U235


def _maxwellian(energy: float) -> float:
    return energy*math.exp(-energy/_THERMAL_KT)


def _watt(energy: float) -> float:
    return math.exp(-energy/_WATT_A)*math.sinh(math.sqrt(_WATT_B*energy))


@lru_cache(maxsize=None)
def _shape_spectrum(name: str) -> core.Spectrum:
    """a named shape in 600 groups: the flux of each group is the shape at its centre, times its width"""
    flux_per_ev = {"thermal": _maxwellian, "fission": _watt}[name]
    centres = np.sqrt(_SHAPE_BOUNDS[1:]*_SHAPE_BOUNDS[:-1])
    group_flux = np.array([flux_per_ev(e) for e in centres])*np.diff(_SHAPE_BOUNDS)
    return core.Spectrum(list(_SHAPE_BOUNDS), list(group_flux/group_flux.sum()))


_SHAPE_NAMES = {"thermal": "thermal", "maxwellian": "thermal", "fission": "fission", "watt": "fission"}
_FUSION_ENERGIES = {"dt": 14.1e6, "d-t": 14.1e6, "fusion": 14.1e6, "dd": 2.45e6, "d-d": 2.45e6}
_ONE_ENERGY_WIDTH = 0.005      # a spectrum at one energy is one group of ±0.5 %


def spectrum(kind, values=None) -> core.Spectrum:
    """
    A neutron spectrum (only its shape matters, the flux of a step sets the total):

        spectrum("14 MeV"), spectrum("2.5 MeV")   # all the neutrons at one energy (or a number in eV)
        spectrum("dt")                            # D-T fusion, 14.1 MeV ("dd": 2.45 MeV)
        spectrum("thermal")                       # a Maxwellian at room temperature
        spectrum("fission")                       # the Watt spectrum of U235
        spectrum(bounds, values)                  # bounds in eV (one more than values), the flux in each group
    """
    if isinstance(kind, core.Spectrum):
        return kind
    if values is not None:
        return _group_spectrum(kind, values)
    if isinstance(kind, (tuple, list)) and len(kind) == 2:
        return _group_spectrum(*kind)
    key = str(kind).strip().lower().replace(" ", "")
    if key in _SHAPE_NAMES:
        # a new object each time: a change to one spectrum does not change the others
        shape = _shape_spectrum(_SHAPE_NAMES[key])
        return core.Spectrum(list(shape.x), list(shape.y))
    energy = _FUSION_ENERGIES.get(key)
    if energy is None:
        try:
            energy = electronvolts(kind)
        except ValueError:
            energy = None
    if energy is None or energy <= 0:
        raise ValueError(f"cannot make a spectrum from {kind!r}: give e.g. '14 MeV', 'dt', 'thermal', 'fission' "
                         "or (bounds, values)")
    return core.Spectrum([(1 - _ONE_ENERGY_WIDTH)*energy, (1 + _ONE_ENERGY_WIDTH)*energy], [1.0])


def _group_spectrum(bounds, values) -> core.Spectrum:
    bounds, values = [float(b) for b in bounds], [float(v) for v in values]
    if len(bounds) != len(values) + 1:
        raise ValueError(f"a spectrum has one more bound than values: {len(bounds)} bounds, {len(values)} values")
    if bounds[0] < 0 or any(upper <= lower for lower, upper in zip(bounds, bounds[1:])):
        raise ValueError("the bounds of a spectrum (eV) must go up, from 0 or more")
    if any(not math.isfinite(v) or v < 0 for v in values) or sum(values) <= 0:
        raise ValueError("the values of a spectrum must be 0 or more, with a sum above 0")
    return core.Spectrum(bounds, values)


def describe_spectrum(kind) -> str:
    """a short text for a spectrum: the name as given, or "600 groups 1e-05-2e+07 eV" """
    if isinstance(kind, str):
        return kind.strip()
    groups = spectrum(kind)
    count = len(groups.y)
    return f"{count} group{'' if count == 1 else 's'} {groups.x[0]:.3g}-{groups.x[-1]:.3g} eV"
