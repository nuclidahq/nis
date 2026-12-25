"""
The names of nuclides, reactions and decay modes, and the order of the nuclides in the core.

    zai_of("Co60") == 270600, name_of(270600) == "Co60"
    mt_of("n,g") == 102
"""

from __future__ import annotations

import re
from functools import lru_cache

import numpy as np

from ._nispy import core, data as _core_data, zai as _core_zai

SINK = "SINK"           # the name of the sink: the products that NIS does not follow

ELEMENTS = {symbol: z for z, symbol in _core_data.Z_ELEMENT_MAP().items()}
_ISOMER_LETTERS = "mnopqrstu"     # the states 1, 2, ... (0 is the ground state, no letter)
_NUCLIDE_NAME = re.compile(r"^\s*([A-Za-z]{1,2})\s*-?\s*(\d{1,3})\s*([a-z]?)\s*$")


# ---------------------------------------------------------------------------------------------------------------
# nuclides

@lru_cache(maxsize=None)
def tracked_zais() -> frozenset:
    """the ZAIs of all the nuclides that NIS follows"""
    return frozenset(_core_data.ALL_ZAIS())


@lru_cache(maxsize=None)
def nuclide_names() -> tuple:
    """the names of the nuclides, in the order of the core vectors"""
    return tuple(name_of(zai) for zai in _core_data.ALL_ZAIS())


@lru_cache(maxsize=None)
def nuclide_positions() -> dict:
    """{name: position in the core vectors}"""
    return {name: position for position, name in enumerate(nuclide_names())}


def zai_of(nuclide) -> int:
    """The ZAI of a nuclide: a ZAI (270600) or a name ("Co60", "co-60", "Am242m", "U 238")."""
    if isinstance(nuclide, (int, np.integer)):
        zai = int(nuclide)
    else:
        zai = _zai_from_name(str(nuclide))
    if zai not in tracked_zais():
        raise ValueError(f"{nuclide!r} is not one of the nuclides of NIS (nis.data.ALL_ZAIS())")
    return zai


def _zai_from_name(name: str) -> int:
    match = _NUCLIDE_NAME.match(name)
    symbol = match.group(1).capitalize() if match else None
    isomer = match.group(3) if match else ""
    if not match or symbol not in ELEMENTS or (isomer and isomer not in _ISOMER_LETTERS):
        raise ValueError(f"{name!r} is not a nuclide name: give it like 'Co60', 'U238' or 'Am242m'")
    state = _ISOMER_LETTERS.index(isomer) + 1 if isomer else 0
    return ELEMENTS[symbol]*10000 + int(match.group(2))*10 + state


def name_of(zai: int) -> str:
    """The name of a ZAI: name_of(270600) == "Co60"."""
    return _core_zai.get_name_from(int(zai))


def mass_number(zai: int) -> int:
    return int(_core_zai.get_a(int(zai)))


# ---------------------------------------------------------------------------------------------------------------
# reactions

# ENDF MT numbers of the neutron reactions, as (n,x)
MT_NAMES = {
    2: "n,el", 4: "n,n'", 5: "n,x", 11: "n,2nd", 16: "n,2n", 17: "n,3n", 18: "n,f", 22: "n,na", 23: "n,n3a",
    24: "n,2na", 25: "n,3na", 28: "n,np", 29: "n,n2a", 32: "n,nd", 33: "n,nt", 34: "n,nh", 37: "n,4n", 41: "n,2np",
    42: "n,3np", 44: "n,n2p", 45: "n,npa", 102: "n,g", 103: "n,p", 104: "n,d", 105: "n,t", 106: "n,h", 107: "n,a",
    108: "n,2a", 111: "n,2p", 112: "n,pa", 113: "n,t2a", 115: "n,pd", 116: "n,pt", 117: "n,da",
}
_MT_OF_NAME = {name: mt for mt, name in MT_NAMES.items()}
_MT_OF_NAME.update({"n,gamma": 102, "n,γ": 102, "n,alpha": 107, "n,α": 107, "n,he3": 106, "n,3he": 106, "n,inl": 4,
                    "n,fission": 18, "n,elastic": 2, "n,anything": 5})


def mt_of(reaction) -> int:
    """The MT number of a reaction: a number (102) or a name ("n,g", "(n,2n)", "n,alpha")."""
    if isinstance(reaction, (int, np.integer)):
        return int(reaction)
    key = str(reaction).strip().lower().replace(" ", "").strip("()")
    if key not in _MT_OF_NAME:
        raise ValueError(f"{reaction!r} is not a reaction name: give an MT number or a name like 'n,g', 'n,2n', "
                         f"'n,p', 'n,a' (all: {', '.join(MT_NAMES.values())})")
    return _MT_OF_NAME[key]


def reaction_name(mt: int) -> str:
    return MT_NAMES.get(mt, f"MT={mt}")


# ---------------------------------------------------------------------------------------------------------------
# decay modes

# ENDF decay types (RTYP)
_DECAY_MODE_NAMES = {0: "γ", 1: "β-", 2: "β+/EC", 3: "IT", 4: "α", 5: "n", 6: "SF", 7: "p", 10: "unknown"}


def decay_mode_name(rtyp: float) -> str:
    """the name of an ENDF decay type: 1 is "β-", 1.4 is "β- α" """
    return " ".join(_DECAY_MODE_NAMES.get(int(part), str(part)) for part in core.expand_rtypes(rtyp))
