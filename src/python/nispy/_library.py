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

import warnings
from collections import namedtuple
from pathlib import Path

from ._data import LIBRARIES, download, processed_libraries
from ._names import MT_NAMES, SINK, decay_mode_name, mt_of, name_of, tracked_zais, zai_of
from ._nisdata import libraries as _libraries
from ._nispy import core
from ._reactions import TOTAL_STATE, Reaction, ReactionList, check_cross_section_values
from ._units import format_time, seconds


# ---------------------------------------------------------------------------------------------------------------
# the library

# the function that reads the file of each part
_READERS = {"decay": core.decay_data_from_file, "reactions": core.reaction_data_from_file,
            "yields": core.fission_yields_from_file, "sf_yields": core.fission_yields_from_file}
# the name of each part in a downloaded library
_DOWNLOAD_PARTS = {"decay": "decay", "reactions": "reactions", "yields": "nfy", "sf_yields": "sfy"}
# the data read from the files and the matrices made from it, shared by all the libraries that did not change it
_SHARED_DATA = {}
_SHARED_MATRICES = {}
_MAX_SHARED_MATRICES = 32


def _check_part(part: str) -> str:
    if part not in _READERS:
        raise ValueError(f"no part {part!r}: the parts are {', '.join(_READERS)}")
    return part


class Library:
    """
    Nuclear data for NIS: decay data, neutron cross sections, and fission yields (neutron induced: yields,
    spontaneous: sf_yields).

        nis.Library("jeff4")                                    # JEFF-4.0, all its parts
        nis.Library(decay="endfbviii0", reactions="jeff4")      # the parts from different libraries
        nis.Library(decay="my.dec", reactions="my.reac")        # your own files
        nis.Library("jendl5")                                   # a library made with nis.data.process

    A library name is downloaded once (nis.data.download) and each file is read once, when it is first needed.
    The libraries: jeff4 (all the parts), jeff311 (decay data and yields), endfbvii1 and endfbviii0 (decay data),
    endfbviii1 (cross sections: Library("jeff4", reactions="endfbviii1")).
    reactions=False, yields=False or sf_yields=False leaves a part out.
    """

    def __init__(self, name: str = None, *, decay=None, reactions=None, yields=None, sf_yields=None,
                 title: str = None):
        given = {"decay": decay, "reactions": reactions, "yields": yields, "sf_yields": sf_yields}
        processed = _find_processed([name, *given.values()])
        if name is not None and name not in LIBRARIES and name not in processed:
            names = [*LIBRARIES, *processed_libraries()]
            raise ValueError(f"no library {name!r}: the libraries are {', '.join(names)} "
                             "(or give the files: Library(decay='file.dec', reactions='file.reac'), or make a library "
                             "from ENDF files: nis.data.process)")
        self._titles, self._paths = {}, {}
        self._sources = {}
        for part, source in given.items():
            if source is None and name is not None and (part == "decay" or _has_part(name, part, processed)):
                source = name
            self._sources[part] = source
        for part, source in self._sources.items():
            if source is False:
                self._sources[part] = None
        if self._sources["decay"] is None:
            raise ValueError("a library needs decay data: Library('jeff4') or Library(decay=...)")
        for part, source in self._sources.items():
            if not _is_library_name(source) and source not in processed:
                continue
            if not _has_part(source, part, processed):
                has = LIBRARIES[source] if _is_library_name(source) else list(processed[source]["files"])
                raise ValueError(f"{source} has no {part} data (it has: {', '.join(has)}). For example "
                                 + (f"Library('jeff4', reactions={source!r}) for the JEFF-4.0 decay data"
                                    if part == "decay" else
                                    f"Library(decay={source!r}, reactions='jeff4') for the JEFF-4.0 cross sections"))
            if source in processed:
                self._titles[part] = processed[source]["title"]
                self._paths[part] = Path(processed[source]["files"][_DOWNLOAD_PARTS[part]])
        self.title = title or self._default_title()
        self._changes = []          # (part, change) for each change, in order: copy() makes them again
        self._changed_data = {}     # {part: the core data with the changes} for the parts that this library changed
        self._matrices = {}         # the matrices made from the changed data

    def _default_title(self) -> str:
        titles = {part: self._titles.get(part) or (_libraries.get(source).title if _is_library_name(source)
                                                   else Path(str(source)).name)
                  for part, source in self._sources.items() if source is not None}
        if len(set(titles.values())) == 1:
            return next(iter(titles.values()))
        return ", ".join(f"{part} {title}" for part, title in titles.items())

    def __repr__(self) -> str:
        parts = ", ".join(f"{part}={source!r}" for part, source in self._sources.items() if source is not None)
        changed = f", {len(self._changes)} changes" if self._changes else ""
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
        part = _check_part(part)
        source = self._sources[part]
        if source is None:
            raise ValueError(f"{self.title} has no {part} data")
        if part not in self._paths:
            if _is_library_name(source):
                download_part = _DOWNLOAD_PARTS[part]
                self._paths[part] = Path(download(source, parts=[download_part])[download_part])
            else:
                path = Path(source).expanduser()
                if not path.is_file():
                    raise FileNotFoundError(f"no {part} file {path}")
                self._paths[part] = path
        return self._paths[part]

    def _change_count(self) -> int:
        """the number of changes made by edit(): a result made before a change can see that the data is not the same"""
        return len(self._changes)

    def _changed_parts(self) -> set:
        return {part for part, _ in self._changes}

    def core_data(self, part: str):
        """
        The core data of a part, to read: core.DecayData, core.ReactionData or core.FissionYieldData. Do not change
        it: use edit(), so that only this library changes.
        """
        if part in self._changed_parts():
            return self._data_with_changes(part)
        key = (part, str(self.path(part)))
        if key not in _SHARED_DATA:
            _SHARED_DATA[key] = _READERS[part](str(self.path(part)))
        return _SHARED_DATA[key]

    def _data_with_changes(self, part: str):
        """a copy of the data of a part, read from the file, with all the changes of this library"""
        if part not in self._changed_data:
            data = _READERS[part](str(self.path(part)))
            for changed_part, change in self._changes:
                if changed_part == part:
                    change(data)
            self._changed_data[part] = data
        return self._changed_data[part]

    def edit(self, part: str, change) -> "Library":
        """
        Change the core data of a part with change(data): part is "decay" (core.DecayData), "reactions"
        (core.ReactionData), "yields" or "sf_yields" (core.FissionYieldData). Only this library changes, and copy()
        makes the change again in the copy. The methods of nuclide() and reaction() use this.
        """
        part = _check_part(part)
        self.path(part)             # the part is there (downloaded if needed)
        if part in self._changed_data:
            change(self._changed_data[part])
        self._changes.append((part, change))
        self._data_with_changes(part)
        # the matrices made from this part are not correct now
        self._matrices = {key: matrix for key, matrix in self._matrices.items() if part not in key[1]}
        return self

    def copy(self, title: str = None) -> "Library":
        """A new library with the same data and the same changes. Changes to the copy do not change this one."""
        new = Library.__new__(Library)
        new._sources, new.title = dict(self._sources), title or self.title
        new._changes, new._changed_data, new._matrices = list(self._changes), {}, {}
        new._paths, new._titles = dict(self._paths), dict(self._titles)
        return new

    # the matrices ------------------------------------------------------------------------------------------

    def _cached_matrix(self, name: str, parts: tuple, extra, make):
        """
        make() once for each (name, parts, extra): in this library if it changed one of the parts, else shared by
        the libraries with the same files (the oldest shared matrix goes when there are too many).
        """
        if any(part in self._changed_parts() for part in parts):
            store, key = self._matrices, (name, parts, extra)
        else:
            store, key = _SHARED_MATRICES, (name, tuple(str(self.path(part)) for part in parts), extra)
        if key not in store:
            if store is _SHARED_MATRICES and len(store) > _MAX_SHARED_MATRICES:
                store.pop(next(iter(store)))
            store[key] = make()
        return store[key]

    def decay_mat(self):
        """the decay matrix, with the spontaneous fission yields of the library if it has them"""
        if self.has_sf_yields:
            return self._cached_matrix("decay_mat", ("decay", "sf_yields"), None,
                                       lambda: core.decay_mat(self.core_data("decay"), self.core_data("sf_yields")))
        return self._cached_matrix("decay_mat", ("decay",), None, lambda: core.decay_mat(self.core_data("decay")))

    def energy_data(self):
        """the decay energies and decay constants, for the activity and the decay heat"""
        return self._cached_matrix("energy", ("decay",), None,
                                   lambda: core.decay_energy_data(self.core_data("decay")))

    def reaction_mat(self, spectrum):
        """the reaction matrix for a core.Spectrum, with the fission yields of the library if it has them"""
        if not self.has_reactions:
            raise ValueError(f"{self.title} has no cross sections. Give a library with them, e.g. "
                             "Library(decay=..., reactions='jeff4')")
        parts = ("reactions", "yields") if self.has_yields else ("reactions",)
        spectrum_key = (tuple(spectrum.x), tuple(spectrum.y))

        def make():
            if self.has_yields:
                return core.reaction_mat(self.core_data("reactions"), spectrum, self.core_data("yields"))
            return core.reaction_mat(self.core_data("reactions"), spectrum)
        return self._cached_matrix("reaction_mat", parts, spectrum_key, make)

    def reaction_pattern(self):
        """all the entries that the reaction matrix can have (with the value 0), for the gradients"""
        parts = ("reactions", "yields") if self.has_yields else ("reactions",)

        def make():
            if self.has_yields:
                return core.reaction_mat_pattern(self.core_data("reactions"), self.core_data("yields"))
            return core.reaction_mat_pattern(self.core_data("reactions"))
        return self._cached_matrix("reaction_pattern", parts, None, make)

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
        mts = sorted({xs.mt_number for xs in self.core_data("reactions").find(zai)})
        return ReactionList(Reaction(self, zai, mt) for mt in mts)

    def reaction(self, nuclide, reaction, state: int = None) -> "Reaction":
        """A neutron reaction: reaction("Fe56", "n,p"), reaction("Co59", 102), reaction("Ag109", "n,g", state=1)."""
        zai, mt = zai_of(nuclide), mt_of(reaction)
        whole = Reaction(self, zai, mt)
        if not list(self.core_data("reactions").find(zai, mt)):
            has = ", ".join(r.name for r in self.reactions(zai)) or "none"
            raise ValueError(f"{name_of(zai)} has no ({MT_NAMES.get(mt, mt)}) in {self.title}. It has: {has}")
        if state is None:
            return whole
        if state not in whole.states:
            raise ValueError(f"{whole.name} makes no final state {state} in {self.title}: "
                             f"its states are {whole.states}")
        return Reaction(self, zai, mt, state)

    def add_reaction(self, nuclide, reaction, energies, values, state: int = None) -> "Reaction":
        """
        Add a cross section: energies in eV, the group bounds (one more than the values), values in barns: the
        value of each group. state is the final state of the product (None: the total of the reaction, as in
        reaction()).
        """
        zai, mt = zai_of(nuclide), mt_of(reaction)
        if state is not None and (int(state) != state or state < 0):
            raise ValueError("the state is 0 (the ground state), 1 (the first isomer), ..., or None for the total")
        core_state = TOTAL_STATE if state is None else int(state)
        energies, values = [float(e) for e in energies], check_cross_section_values(values)
        if len(energies) != len(values) + 1 or any(upper <= lower for lower, upper in zip(energies, energies[1:])):
            raise ValueError("give the group bounds (increasing, one more than the values) and the values")
        values.append(0.0)      # the core keeps a value at each bound, the last one is not used
        added = Reaction(self, zai, mt, None if state is None else core_state)
        if added._cross_sections_of_state():
            raise ValueError(f"{name_of(zai)} has the reaction ({MT_NAMES.get(mt, mt)}) already: change it with "
                             "reaction(...).values = ..., or remove() it first")
        self.edit("reactions", lambda data: data.append(core.CrossSection(zai, mt, energies, values, core_state)))
        return added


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
        data = self.library.core_data("decay")
        return data[self.zai] if self.zai in data else None

    @property
    def in_data(self) -> bool:
        """if the decay data has the nuclide (a nuclide that is not there is taken as stable)"""
        return self._decay() is not None

    @property
    def stable(self) -> bool:
        decay = self._decay()
        return decay is None or decay.is_stable

    @property
    def half_life(self) -> float:
        """in seconds, inf for a stable nuclide"""
        return float("inf") if self.stable else self._decay().half_life

    @half_life.setter
    def half_life(self, value):
        zai, half_life = self.zai, seconds(value)
        if not self.in_data:
            raise ValueError(f"{self.name} is not in the decay data of {self.library.title}")
        if half_life <= 0 or half_life == float("inf"):
            raise ValueError("the half-life must be above 0 and finite (a stable nuclide has no half-life)")
        if self.stable or not self._decay().modes:
            warnings.warn(f"{self.name} has no decay modes in {self.library.title}: with a half-life it decays to "
                          "the sink (the products are not followed)", stacklevel=2)

        def set_half_life(data):
            data[zai].half_life = half_life
        self.library.edit("decay", set_half_life)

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
            daughter_name = name_of(daughter) if daughter in tracked_zais() else SINK
            branches.append(DecayBranch(decay_mode_name(mode.rtyp), daughter_name, mode.branching_ratio))
        return branches

    @property
    def energies(self) -> dict:
        """the mean decay energies in eV: light particles (beta), electromagnetic (gamma, x-rays), heavy (alpha)"""
        decay = self._decay()
        if decay is None:
            return {"light": 0.0, "electromagnetic": 0.0, "heavy": 0.0}
        return {"light": decay.light_particle, "electromagnetic": decay.electromagnetic, "heavy": decay.heavy_particle}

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
        generation, depth = [self.parent], 0     # breadth first: the daughters, then their daughters, ...
        while generation and depth < max_depth:
            next_generation = []
            for name in generation:
                for branch in library.nuclide(name).modes:
                    if branch.branching < min_branching or branch.daughter == SINK:
                        continue
                    self.links.append(DecayLink(name, branch.daughter, branch.mode, branch.branching))
                    if branch.daughter not in self.nuclides:
                        self.nuclides.append(branch.daughter)
                        next_generation.append(branch.daughter)
            generation, depth = next_generation, depth + 1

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
            return f"{name} ({format_time(self.library.nuclide(name).half_life)})"
        lines, shown = [label(self.parent)], {self.parent}

        def add_daughters(name, indent):
            links = self.daughters(name)
            for k, link in enumerate(links):
                is_last = k == len(links) - 1
                shown_before = link.daughter in shown
                shown.add(link.daughter)
                lines.append(f"{indent}{'└── ' if is_last else '├── '}{link.mode} {100*link.branching:.4g} % -> "
                             f"{label(link.daughter)}{' (see above)' if shown_before else ''}")
                if not shown_before:
                    add_daughters(link.daughter, indent + ("    " if is_last else "│   "))
        add_daughters(self.parent, "")
        return "\n".join(lines)


def _is_library_name(source) -> bool:
    """if a source is the name of a library to download (else it is a file)"""
    return isinstance(source, str) and source in LIBRARIES


def _find_processed(sources: list) -> dict:
    """the libraries of nis.data.process that have the name of one of the sources"""
    names = {source for source in sources if isinstance(source, str) and source not in LIBRARIES}
    if not names:
        return {}
    return {name: library for name, library in processed_libraries().items() if name in names}


def _has_part(name: str, part: str, processed: dict) -> bool:
    """if a library (to download, or processed) has a part"""
    return _DOWNLOAD_PARTS[part] in (LIBRARIES[name] if name in LIBRARIES else processed[name]["files"])


def forget_files(folder: Path) -> None:
    """Forget the shared data and matrices that were made from the files in a folder: the files changed."""
    def is_inside(paths) -> bool:
        return any(Path(folder) in Path(path).parents for path in paths)
    for key in [key for key in _SHARED_DATA if is_inside([key[1]])]:
        del _SHARED_DATA[key]
    for key in [key for key in _SHARED_MATRICES if is_inside(key[1])]:
        del _SHARED_MATRICES[key]
