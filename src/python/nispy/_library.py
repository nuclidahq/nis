"""
The nuclear data as a library: nuclides, decay chains and reactions, and changes to the data.

    lib = nis.Library("jeff4")
    lib.nuclide("Co60")                         # half-life, decay modes, energies
    lib.decay_chain("U238")                     # the chain as a tree
    lib.reaction("Fe56", "n,p").average("14 MeV")

    changed = lib.copy("Fe56(n,p) +10 %")
    changed.reaction("Fe56", "n,p").scale(1.1)  # only `changed` has the new values
"""

from __future__ import annotations

import re
import warnings
from collections import namedtuple
from pathlib import Path

import numpy as np

from ._nispy import core, data as _cdata, zai as _zai
from ._data import LIBRARIES, download
from ._nisdata import libraries as _libraries
from ._units import electronvolts, format_time, seconds

# ---------------------------------------------------------------------------------------------------------------
# names of nuclides and reactions

_ELEMENTS = {symbol: z for z, symbol in _cdata.Z_ELEMENT_MAP().items()}
_STATES = "mnopqrstu"     # the states 1, 2, ... (0 is the ground state, no letter)
_NAME = re.compile(r"^\s*([A-Za-z]{1,2})\s*-?\s*(\d{1,3})\s*([a-z]?)\s*$")
_TRACKED = None


def tracked() -> set:
    """the ZAIs of all the nuclides that NIS follows"""
    global _TRACKED
    if _TRACKED is None:
        _TRACKED = set(_cdata.ALL_ZAIS())
    return _TRACKED


def zai_of(nuclide) -> int:
    """The ZAI of a nuclide: a ZAI (270600) or a name ("Co60", "co-60", "Am242m", "U 238")."""
    if isinstance(nuclide, (int, np.integer)):
        zai = int(nuclide)
    else:
        match = _NAME.match(str(nuclide))
        symbol = match.group(1).capitalize() if match else None
        if not match or symbol not in _ELEMENTS or (match.group(3) and match.group(3) not in _STATES):
            raise ValueError(f"{nuclide!r} is not a nuclide name: give it like 'Co60', 'U238' or 'Am242m'")
        state = _STATES.index(match.group(3)) + 1 if match.group(3) else 0
        zai = _ELEMENTS[symbol]*10000 + int(match.group(2))*10 + state
    if zai not in tracked():
        raise ValueError(f"{nuclide!r} is not one of the nuclides of NIS (nis.data.ALL_ZAIS())")
    return zai


def name_of(zai: int) -> str:
    return _zai.get_name_from(int(zai))


# ENDF MT numbers of the neutron reactions, as (n,x)
MT_NAMES = {
    2: "n,el", 4: "n,n'", 5: "n,x", 11: "n,2nd", 16: "n,2n", 17: "n,3n", 18: "n,f", 22: "n,na", 23: "n,n3a",
    24: "n,2na", 25: "n,3na", 28: "n,np", 29: "n,n2a", 32: "n,nd", 33: "n,nt", 34: "n,nh", 37: "n,4n", 41: "n,2np",
    42: "n,3np", 44: "n,n2p", 45: "n,npa", 102: "n,g", 103: "n,p", 104: "n,d", 105: "n,t", 106: "n,h", 107: "n,a",
    108: "n,2a", 111: "n,2p", 112: "n,pa", 113: "n,t2a", 115: "n,pd", 116: "n,pt", 117: "n,da",
}
_MT = {name: mt for mt, name in MT_NAMES.items()}
_MT.update({"n,gamma": 102, "n,γ": 102, "n,alpha": 107, "n,α": 107, "n,he3": 106, "n,3he": 106, "n,inl": 4,
            "n,fission": 18, "n,elastic": 2, "n,anything": 5})


def mt_of(reaction) -> int:
    """The MT number of a reaction: a number (102) or a name ("n,g", "(n,2n)", "n,alpha")."""
    if isinstance(reaction, (int, np.integer)):
        return int(reaction)
    key = str(reaction).strip().lower().replace(" ", "").strip("()")
    if key not in _MT:
        raise ValueError(f"{reaction!r} is not a reaction name: give an MT number or a name like 'n,g', 'n,2n', "
                         f"'n,p', 'n,a' (all: {', '.join(MT_NAMES.values())})")
    return _MT[key]


# ENDF decay types (RTYP)
_MODE_NAMES = {0: "γ", 1: "β-", 2: "β+/EC", 3: "IT", 4: "α", 5: "n", 6: "SF", 7: "p", 10: "unknown"}


def mode_name(rtyp: float) -> str:
    return " ".join(_MODE_NAMES.get(int(part), str(part)) for part in core.expand_rtypes(rtyp))


# ---------------------------------------------------------------------------------------------------------------
# the library

_LOAD = {"decay": core.decay_data_from_file, "reactions": core.reaction_data_from_file,
         "yields": core.fission_yields_from_file, "sf_yields": core.fission_yields_from_file}
_PART = {"decay": "decay", "reactions": "reactions", "yields": "nfy", "sf_yields": "sfy"}
# the data read from the files, shared by all the libraries that have not changed it
_SHARED = {}
_SHARED_MATS = {}
SINK = "SINK"           # the name of the sink: the products that NIS does not follow


def _check_part(part: str) -> str:
    if part not in _LOAD:
        raise ValueError(f"no part {part!r}: the parts are {', '.join(_LOAD)}")
    return part


def _check_values(values, what: str = "values") -> list:
    values = [float(v) for v in values]
    if any(not np.isfinite(v) or v < 0 for v in values):
        raise ValueError(f"the {what} of a cross section must be 0 or more")
    return values


class Library:
    """
    Nuclear data for NIS: decay data, neutron cross sections, and fission yields (neutron induced: yields,
    spontaneous: sf_yields).

        nis.Library("jeff4")                                    # JEFF-4.0, all its parts
        nis.Library(decay="endfbviii0", reactions="jeff4")      # the parts from different libraries
        nis.Library(decay="my.dec", reactions="my.reac")        # your own files

    A library name is downloaded once (nis.data.download) and each file is read once, when it is first needed.
    The libraries: jeff4 (all the parts), jeff311 (decay data and yields), endfbvii1 and endfbviii0 (decay data).
    reactions=False, yields=False or sf_yields=False leaves a part out.
    """

    def __init__(self, name: str = None, *, decay=None, reactions=None, yields=None, sf_yields=None,
                 title: str = None):
        if name is not None and name not in LIBRARIES:
            raise ValueError(f"no library {name!r}: the libraries are {', '.join(LIBRARIES)} "
                             "(or give the files: Library(decay='file.dec', reactions='file.reac'))")
        parts = LIBRARIES.get(name, [])
        self._sources = {
            "decay": decay if decay is not None else name,
            "reactions": reactions if reactions is not None else (name if "reactions" in parts else None),
            "yields": yields if yields is not None else (name if "nfy" in parts else None),
            "sf_yields": sf_yields if sf_yields is not None else (name if "sfy" in parts else None),
        }
        for kind, source in self._sources.items():
            if source is False:
                self._sources[kind] = None
        if self._sources["decay"] is None:
            raise ValueError("a library needs decay data: Library('jeff4') or Library(decay=...)")
        for kind, source in self._sources.items():
            if isinstance(source, str) and source in LIBRARIES and _PART[kind] not in LIBRARIES[source]:
                has = LIBRARIES[source]
                raise ValueError(f"{source} has no {kind} data (it has: {', '.join(has)}). For example "
                                 f"Library(decay={source!r}, reactions='jeff4') for the JEFF-4.0 cross sections")
        self.title = title or self._title()
        self._edits = []        # (kind, function) for each change, in order: copy() does them again
        self._own = {}          # the parts that this library changed
        self._mats = {}         # the matrices made from its own parts
        self._paths = {}

    def _title(self) -> str:
        names = {}
        for kind, source in self._sources.items():
            if source is None:
                continue
            names[kind] = _libraries.get(source).title if source in LIBRARIES else Path(str(source)).name
        if len(set(names.values())) == 1:
            return next(iter(names.values()))
        return ", ".join(f"{kind} {title}" for kind, title in names.items())

    def __repr__(self) -> str:
        parts = ", ".join(f"{kind}={source!r}" for kind, source in self._sources.items() if source is not None)
        changed = f", {len(self._edits)} changes" if self._edits else ""
        return f"Library({self.title!r}: {parts}{changed})"

    @property
    def has_reactions(self) -> bool:
        return self._sources["reactions"] is not None

    @property
    def has_yields(self) -> bool:
        return self._sources["yields"] is not None

    @property
    def has_sf_yields(self) -> bool:
        return self._sources["sf_yields"] is not None

    # the data ------------------------------------------------------------------------------------------------

    def path(self, part: str) -> Path:
        """The file of a part ("decay", "reactions", "yields" or "sf_yields"), downloaded if needed."""
        kind = _check_part(part)
        source = self._sources[kind]
        if source is None:
            raise ValueError(f"{self.title} has no {kind} data")
        if kind not in self._paths:
            if isinstance(source, str) and source in LIBRARIES:
                self._paths[kind] = Path(download(source, parts=[_PART[kind]])[_PART[kind]])
            else:
                path = Path(source).expanduser()
                if not path.is_file():
                    raise FileNotFoundError(f"no {kind} file {path}")
                self._paths[kind] = path
        return self._paths[kind]

    def _changed_kinds(self) -> set:
        return {kind for kind, _ in self._edits}

    def _data(self, kind: str):
        """the core data of a part, to read (the shared data, or the own copy if this library changed it)"""
        if kind in self._changed_kinds():
            return self._own_data(kind)
        key = (kind, str(self.path(kind)))
        if key not in _SHARED:
            _SHARED[key] = _LOAD[kind](str(self.path(kind)))
        return _SHARED[key]

    def _own_data(self, kind: str):
        if kind not in self._own:
            data = _LOAD[kind](str(self.path(kind)))
            for edit_kind, edit in self._edits:
                if edit_kind == kind:
                    edit(data)
            self._own[kind] = data
        return self._own[kind]

    def edit(self, part: str, change) -> "Library":
        """
        Change the core data of a part with change(data): part is "decay" (core.DecayData), "reactions"
        (core.ReactionData), "yields" or "sf_yields" (core.FissionYieldData). Only this library changes, and copy()
        makes the change again in the copy. The methods of nuclide() and reaction() use this.
        """
        kind = _check_part(part)
        self.path(kind)             # the part is there (downloaded if needed)
        if kind in self._own:
            change(self._own[kind])
        self._edits.append((kind, change))
        self._own_data(kind)
        self._mats = {key: value for key, value in self._mats.items() if kind not in key[1]}
        return self

    def copy(self, title: str = None) -> "Library":
        """A new library with the same data and the same changes. Changes to the copy do not change this one."""
        new = Library.__new__(Library)
        new._sources, new.title = dict(self._sources), title or self.title
        new._edits, new._own, new._mats, new._paths = list(self._edits), {}, {}, dict(self._paths)
        return new

    # the matrices ------------------------------------------------------------------------------------------

    def _matrix(self, name: str, kinds: tuple, extra, make):
        own = any(kind in self._changed_kinds() for kind in kinds)
        store = self._mats if own else _SHARED_MATS
        key = (name, kinds, extra) if own else (name, tuple(str(self.path(k)) for k in kinds), extra)
        if key not in store:
            if store is _SHARED_MATS and len(store) > 32:
                store.pop(next(iter(store)))
            store[key] = make()
        return store[key]

    def decay_mat(self):
        """the decay matrix, with the spontaneous fission yields of the library if it has them"""
        if self.has_sf_yields:
            return self._matrix("decay_mat", ("decay", "sf_yields"), None,
                                lambda: core.decay_mat(self._data("decay"), self._data("sf_yields")))
        return self._matrix("decay_mat", ("decay",), None, lambda: core.decay_mat(self._data("decay")))

    def energy_data(self):
        """the decay energies and decay constants, for the activity and the decay heat"""
        return self._matrix("energy", ("decay",), None, lambda: core.decay_energy_data(self._data("decay")))

    def reaction_mat(self, spectrum):
        """the reaction matrix for a core.Spectrum, with the fission yields of the library if it has them"""
        if not self.has_reactions:
            raise ValueError(f"{self.title} has no cross sections. Give a library with them, e.g. "
                             "Library(decay=..., reactions='jeff4')")
        kinds = ("reactions", "yields") if self.has_yields else ("reactions",)
        key = (tuple(spectrum.x), tuple(spectrum.y))

        def make():
            if self.has_yields:
                return core.reaction_mat(self._data("reactions"), spectrum, self._data("yields"))
            return core.reaction_mat(self._data("reactions"), spectrum)
        return self._matrix("reaction_mat", kinds, key, make)

    # nuclides, chains and reactions --------------------------------------------------------------------------

    def nuclide(self, nuclide) -> "Nuclide":
        """The decay data of a nuclide: nuclide("Co60")."""
        return Nuclide(self, zai_of(nuclide))

    def decay_chain(self, nuclide, min_branching: float = 0.0, max_depth: int = 50) -> "DecayChain":
        """The decay chain of a nuclide, to the stable nuclides. Branches below min_branching are left out."""
        return DecayChain(self, zai_of(nuclide), min_branching, max_depth)

    def reactions(self, nuclide) -> list:
        """All the neutron reactions of a nuclide in the library, one for each MT."""
        zai = zai_of(nuclide)
        mts = sorted({xs.mt_number for xs in self._data("reactions").find(zai)})
        return _Reactions(Reaction(self, zai, mt) for mt in mts)

    def reaction(self, nuclide, reaction, state: int = None) -> "Reaction":
        """A neutron reaction: reaction("Fe56", "n,p"), reaction("Co59", 102), reaction("Ag109", "n,g", state=1)."""
        zai, mt = zai_of(nuclide), mt_of(reaction)
        found = Reaction(self, zai, mt, state)
        if not Reaction(self, zai, mt)._all():
            has = ", ".join(r.name for r in self.reactions(zai)) or "none"
            raise ValueError(f"{name_of(zai)} has no ({MT_NAMES.get(mt, mt)}) in {self.title}. It has: {has}")
        if state is not None and state not in found.states:
            states = Reaction(self, zai, mt).states
            raise ValueError(f"{found.name.rsplit(' state', 1)[0]} makes no final state {state} in {self.title}: "
                             f"its states are {states}")
        return found

    def add_reaction(self, nuclide, reaction, energies, values, state: int = None) -> "Reaction":
        """
        Add a cross section: energies in eV, the group bounds (one more than the values), values in barns: the
        value of each group. state is the final state of the product (None: the total of the reaction, as in
        reaction()).
        """
        zai, mt = zai_of(nuclide), mt_of(reaction)
        if state is not None and (int(state) != state or state < 0):
            raise ValueError("the state is 0 (the ground state), 1 (the first isomer), ..., or None for the total")
        state = -1 if state is None else int(state)     # the core: -1 is the total
        energies, values = [float(e) for e in energies], _check_values(values)
        if len(energies) != len(values) + 1 or any(b <= a for a, b in zip(energies, energies[1:])):
            raise ValueError("give the group bounds (increasing, one more than the values) and the values")
        values.append(0.0)      # the core keeps a value at each bound, the last one is not used
        if Reaction(self, zai, mt, None if state == -1 else state)._cross_sections():
            raise ValueError(f"{name_of(zai)} has the reaction ({MT_NAMES.get(mt, mt)}) already: change it with "
                             "reaction(...).values = ..., or remove() it first")
        self.edit("reactions", lambda data: data.append(core.CrossSection(zai, mt, energies, values, state)))
        return Reaction(self, zai, mt, None if state == -1 else state)


class _Reactions(list):
    def __repr__(self) -> str:
        return "\n".join(repr(r) for r in self)


DecayBranch = namedtuple("DecayBranch", "mode daughter branching")


class Nuclide:
    """The decay data of one nuclide in a library. Setting half_life changes the data of that library only."""

    def __init__(self, library: Library, zai: int):
        self.library, self.zai, self.name = library, zai, name_of(zai)

    def __eq__(self, other) -> bool:
        """the same nuclide in the same library"""
        return isinstance(other, Nuclide) and other.library is self.library and other.zai == self.zai

    def __hash__(self) -> int:
        return hash((id(self.library), self.zai))

    def _decay(self):
        data = self.library._data("decay")
        return data[self.zai] if self.zai in data else None

    @property
    def in_data(self) -> bool:
        """if the decay data has the nuclide (a nuclide that is not there is taken as stable)"""
        return self._decay() is not None

    @property
    def stable(self) -> bool:
        d = self._decay()
        return d is None or d.is_stable

    @property
    def half_life(self) -> float:
        """in seconds, inf for a stable nuclide"""
        return float("inf") if self.stable else self._decay().half_life

    @half_life.setter
    def half_life(self, value):
        zai, t = self.zai, seconds(value)
        if not self.in_data:
            raise ValueError(f"{self.name} is not in the decay data of {self.library.title}")
        if t <= 0 or t == float("inf"):
            raise ValueError("the half-life must be above 0 and finite (a stable nuclide has no half-life)")
        if self.stable or not self._decay().modes:
            warnings.warn(f"{self.name} has no decay modes in {self.library.title}: with a half-life it decays to "
                          "the sink (the products are not followed)", stacklevel=2)

        def change(data):
            data[zai].half_life = t
        self.library.edit("decay", change)

    @property
    def decay_constant(self) -> float:
        """in 1/s"""
        return 0.0 if self.stable else self._decay().decay_constant

    @property
    def modes(self) -> list:
        """the decay modes: DecayBranch(mode, daughter, branching), the daughter is "SINK" for fission or unknown"""
        if self.stable:
            return []
        branches = []
        for mode in self._decay().modes:
            daughter, _ = core.decay_products(self.zai, mode.rtyp, mode.final_state)
            branches.append(DecayBranch(mode_name(mode.rtyp), name_of(daughter) if daughter in tracked() else SINK,
                                        mode.branching_ratio))
        return branches

    @property
    def energies(self) -> dict:
        """the mean decay energies in eV: light particles (beta), electromagnetic (gamma, x-rays), heavy (alpha)"""
        d = self._decay()
        if d is None:
            return {"light": 0.0, "electromagnetic": 0.0, "heavy": 0.0}
        return {"light": d.light_particle, "electromagnetic": d.electromagnetic, "heavy": d.heavy_particle}

    def decay_chain(self, min_branching: float = 0.0, max_depth: int = 50) -> "DecayChain":
        return self.library.decay_chain(self.zai, min_branching, max_depth)

    def reactions(self) -> list:
        return self.library.reactions(self.zai)

    def __repr__(self) -> str:
        if self.stable:
            return f"{self.name}: stable" + ("" if self.in_data else " (not in the decay data)")
        modes = ", ".join(f"{b.mode} {100*b.branching:.4g} % -> {b.daughter}" for b in self.modes) \
            or "no decay modes (to the sink)"
        return f"{self.name}: half-life {format_time(self.half_life)}, {modes}"


DecayLink = namedtuple("DecayLink", "parent daughter mode branching")


class DecayChain:
    """
    The decay chain of a nuclide: print it for a tree, or use nuclides (all of them, in order) and links
    (DecayLink(parent, daughter, mode, branching)).
    """

    def __init__(self, library: Library, zai: int, min_branching: float, max_depth: int):
        self.library, self.parent = library, name_of(zai)
        self.links, self.nuclides = [], [self.parent]
        todo, depth = [self.parent], 0
        while todo and depth < max_depth:
            following = []
            for name in todo:
                for branch in library.nuclide(name).modes:
                    if branch.branching < min_branching or branch.daughter == SINK:
                        continue
                    self.links.append(DecayLink(name, branch.daughter, branch.mode, branch.branching))
                    if branch.daughter not in self.nuclides:
                        self.nuclides.append(branch.daughter)
                        following.append(branch.daughter)
            todo, depth = following, depth + 1

    def __iter__(self):
        return iter(self.nuclides)

    def __contains__(self, nuclide) -> bool:
        return name_of(zai_of(nuclide)) in self.nuclides

    def __len__(self) -> int:
        return len(self.nuclides)

    def daughters(self, nuclide) -> list:
        name = name_of(zai_of(nuclide))
        return [link for link in self.links if link.parent == name]

    def __repr__(self) -> str:
        def label(name):
            n = self.library.nuclide(name)
            return f"{name} ({format_time(n.half_life)})"
        lines, shown = [label(self.parent)], {self.parent}

        def tree(name, prefix):
            links = self.daughters(name)
            for k, link in enumerate(links):
                last = k == len(links) - 1
                seen = link.daughter in shown
                shown.add(link.daughter)
                branch = "└── " if last else "├── "
                lines.append(f"{prefix}{branch}{link.mode} {100*link.branching:.4g} % -> "
                             f"{label(link.daughter)}{' (see above)' if seen else ''}")
                if not seen:
                    tree(link.daughter, prefix + ("    " if last else "│   "))
        tree(self.parent, "")
        return "\n".join(lines)


_INELASTIC_MT, _ANYTHING_MT = 4, 5


def _split(total: float, states: dict) -> dict:
    """the rate of each final state, the same as split_rate_by_state of the core"""
    states_sum = sum(states.values())
    if states_sum <= 0:
        return {0: total}
    if 0 not in states and states_sum <= total:
        split = dict(states)
        split[0] = total - states_sum
        return split
    return {state: total*rate/states_sum for state, rate in states.items()}


class Reaction:
    """
    A neutron reaction of a nuclide in a library, as NIS uses it: the values are in barns, the energies in eV.

    The data of a reaction can have a total cross section and a cross section for each final state of the product
    (MF=10). NIS uses the total, and the states only for the fractions. at(), average() and branching() give the
    values that NIS uses. scale(), values = ... and remove() change the data of that library only.
    """

    def __init__(self, library: Library, zai: int, mt: int, state: int = None):
        self.library, self.zai, self.mt, self.state = library, zai, mt, state

    def __eq__(self, other) -> bool:
        """the same reaction (and state) of the same nuclide in the same library"""
        return isinstance(other, Reaction) and other.library is self.library and \
            (other.zai, other.mt, other.state) == (self.zai, self.mt, self.state)

    def __hash__(self) -> int:
        return hash((id(self.library), self.zai, self.mt, self.state))

    def _cross_sections(self, data=None) -> list:
        """all the cross sections of the reaction in the data (of the state, if one is given)"""
        data = data if data is not None else self.library._data("reactions")
        return [xs for xs in data.find(self.zai, self.mt) if self.state is None or self._state_of(xs) == self.state]

    def _state_of(self, xs) -> int:
        """the final state of a cross section (for MT=5, -1 is the ground state of the product)"""
        return max(xs.final_state, 0) if self.mt == _ANYTHING_MT else xs.final_state

    def _all(self) -> list:
        return [xs for xs in self.library._data("reactions").find(self.zai, self.mt)]

    def _used(self, xs) -> bool:
        """if NIS uses this cross section for the rate (the others give only the fractions of the states)"""
        if self.mt == _INELASTIC_MT:
            return xs.final_state > 0
        if self.mt == _ANYTHING_MT:
            return xs.product_za > 0
        return xs.final_state == -1

    def _key(self, xs) -> int:
        """the final state (or, for MT=5, the product ZAI) of a cross section"""
        if self.mt == _ANYTHING_MT:
            return xs.product_za*10 + max(xs.final_state, 0)
        return xs.final_state

    def _rates(self, value) -> dict:
        """{state: rate} as NIS splits it, where value(xs) is the rate of one cross section"""
        found = self._all()
        if self.mt in (_INELASTIC_MT, _ANYTHING_MT):
            rates = {}
            for xs in found:
                if self._used(xs):
                    rates[self._key(xs)] = rates.get(self._key(xs), 0.0) + value(xs)
            return rates
        total = sum(value(xs) for xs in found if xs.final_state == -1)
        states = {}
        for xs in found:
            if xs.final_state != -1:
                states[xs.final_state] = states.get(xs.final_state, 0.0) + value(xs)
        return _split(total, states)

    def _pick(self, rates: dict) -> float:
        if self.state is None:
            return sum(rates.values())
        if self.mt == _ANYTHING_MT:
            # the keys are the product ZAIs: the final state is the last digit
            return sum(v for k, v in rates.items() if k % 10 == self.state)
        return rates.get(self.state, 0.0)

    @property
    def name(self) -> str:
        return f"{name_of(self.zai)}({MT_NAMES.get(self.mt, f'MT={self.mt}')})" + \
            (f" state {self.state}" if self.state is not None else "")

    @property
    def states(self) -> list:
        """the final states of the product that NIS makes (0: the ground state, 1: the first isomer, ...)"""
        keys = self._rates(lambda xs: 1.0)
        if self.mt == _ANYTHING_MT:
            return sorted({k % 10 for k in keys})
        return sorted(keys)

    def _product(self, state: int):
        if self.mt == _ANYTHING_MT:
            product = state
        elif self.mt == _INELASTIC_MT:
            product = self.zai - self.zai % 10 + state         # the isomer of the same nuclide
        else:
            try:
                product, _ = core.reaction_products(self.zai, self.mt, max(state, 0))
            except ValueError:
                return SINK
        if product not in tracked():
            product -= product % 10        # NIS makes the ground state if it does not follow the isomer
        return name_of(product) if product in tracked() else SINK

    @property
    def products(self) -> list:
        """
        The product of each final state (in the order of states), "SINK" if NIS does not follow it. For MT=5 (n,x),
        which has more than one product, all the products.
        """
        if self.mt == _ANYTHING_MT:
            keys = sorted(self._rates(lambda xs: 1.0))
            if self.state is not None:
                keys = [k for k in keys if k % 10 == self.state]
            return list(dict.fromkeys(self._product(k) for k in keys))
        return [self._product(state) for state in ([self.state] if self.state is not None else self.states)]

    def _one(self):
        """the cross section that values and energies give: the total, or the one of the state"""
        found = [xs for xs in self._cross_sections() if self.state is not None or self._used(xs)]
        if len(found) != 1:
            raise ValueError(f"{self.name} has {len(found)} cross sections here (final states "
                             f"{[xs.final_state for xs in self._all()]}): give the state, "
                             "e.g. lib.reaction(nuclide, reaction, state=0)")
        return found[0]

    @property
    def energies(self) -> np.ndarray:
        """the group bounds (eV): one more than the values"""
        return np.asarray(self._one().energies)

    @property
    def values(self) -> np.ndarray:
        """
        The cross section (b) of each group: values[g] is for the group from energies[g] to energies[g+1]. It is the
        total, or the cross section of the state (MF=10, for the fraction). Set it to change the library.
        """
        return np.asarray(self._one().values)[:-1]

    @values.setter
    def values(self, values):
        target = self._one()
        values = _check_values(values)
        groups = len(target.energies) - 1
        if len(values) != groups:
            raise ValueError(f"{len(values)} values for a cross section with {groups} groups: give one for each group")
        values.append(0.0)      # the core keeps a value at each bound, the last one is not used
        zai, mt, state, used = self.zai, self.mt, target.final_state, self._used(target)
        key = self._key(target)

        def change(data):
            reaction = Reaction(None, zai, mt)
            for xs in data.find(zai, mt):
                if xs.final_state == state and reaction._used(xs) == used and reaction._key(xs) == key:
                    xs.values = values
        self.library.edit("reactions", change)

    def at(self, energy) -> float:
        """the cross section (b) at an energy (eV, or a text like "14 MeV") that NIS uses: the total, or the part of
        the state"""
        energy = electronvolts(energy)

        def value(xs):
            e = np.asarray(xs.energies)
            k = int(np.searchsorted(e, energy, side="right")) - 1
            return float(xs.values[k]) if 0 <= k < len(e) - 1 else 0.0
        return self._pick(self._rates(value))

    def average(self, spectrum) -> float:
        """the cross section (b) averaged over a spectrum (see nis.spectrum): the total, or the part of the state"""
        from ._inventory import spectrum as make_spectrum
        s = make_spectrum(spectrum)
        total = float(np.sum(s.y))
        # the core gives the sum of the flux times the cross section, in cm2
        return self._pick(self._rates(
            lambda xs: core.collapse_cross_section(s, list(xs.energies), list(xs.values))/total/1e-24))

    def branching(self, spectrum) -> dict:
        """{product: fraction} in a spectrum, for example the fraction of Ag110m from Ag109(n,g)"""
        reaction = Reaction(self.library, self.zai, self.mt)
        rates = reaction._rates(lambda xs: reaction._collapse(xs, spectrum))
        total = sum(rates.values())
        result = {}
        for state, rate in sorted(rates.items()):
            product = reaction._product(state)
            result[product] = result.get(product, 0.0) + (rate/total if total > 0 else 0.0)
        return result

    def _collapse(self, xs, spectrum):
        from ._inventory import spectrum as make_spectrum
        s = make_spectrum(spectrum)
        return core.collapse_cross_section(s, list(xs.energies), list(xs.values))

    def scale(self, factor: float) -> "Reaction":
        """
        Multiply the reaction by a factor: all its cross sections, so the fractions of the states stay the same.
        With a state, only the cross section of that state: this changes the fractions.
        """
        zai, mt, state, factor = self.zai, self.mt, self.state, float(factor)
        if not np.isfinite(factor) or factor < 0:
            raise ValueError("the factor must be 0 or more (0 is the same as remove())")

        def change(data):
            for xs in Reaction(None, zai, mt, state)._cross_sections(data):
                xs.values = np.asarray(xs.values)*factor
        self.library.edit("reactions", change)
        return self

    def remove(self) -> None:
        """take the reaction out of the library (all its states)"""
        zai, mt = self.zai, self.mt
        self.library.edit("reactions", lambda data: data.remove_reactions(zai, mt))

    def plot(self, ax=None, **kwargs):
        """the cross sections against energy, on log-log axes (needs matplotlib)"""
        import matplotlib.pyplot as plt
        ax = ax or plt.subplots(figsize=(7, 4))[1]
        for xs in self._cross_sections():
            if xs.final_state == -1 or not self._used(xs) and self.mt in (_INELASTIC_MT, _ANYTHING_MT):
                label = f"{self.name}, total"
            else:
                label = f"{self.name} -> {self._product(self._key(xs))}"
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
