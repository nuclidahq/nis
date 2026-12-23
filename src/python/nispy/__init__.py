"""
nispy: the Python module of NIS, a nuclear inventory solver.

    import nispy as nis

    w = nis.Material("W", mass="1 kg")                         # natural tungsten
    result = nis.irradiate(w, spectrum="14 MeV", flux=1e14, time="1 y", cooling=["1 h", "1 d", "1 y"])
    print(result)                                              # activity and decay heat at each time
    result.top(5)                                              # the main nuclides

    lib = nis.Library("jeff4")                                 # the nuclear data
    lib.nuclide("Co60"), lib.decay_chain("U238"), lib.reaction("Fe56", "n,p")

The core functions (nis.core) and the data files (nis.data.download) are there for more control.
"""

from ._nispy import __version__, core, data, zai
from ._data import LIBRARIES, data_folder, download
from ._library import DecayChain, Library, Nuclide, Reaction
from ._inventory import (Comparison, ComparisonTable, Material, Result, Schedule, Snapshot, Table, compare, decay,
                         irradiate, spectrum)

# the downloads are in the data module, with the other data functions
data.download = download
data.data_folder = data_folder
data.LIBRARIES = LIBRARIES

__all__ = ["Comparison", "ComparisonTable", "DecayChain", "Library", "Material", "Nuclide", "Reaction", "Result",
           "Schedule", "Snapshot", "Table", "compare", "core", "data", "decay", "irradiate", "spectrum", "zai"]
