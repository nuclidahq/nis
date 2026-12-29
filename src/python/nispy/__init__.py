"""
nispy: the Python module of NIS, a nuclear inventory solver.

    import nispy as nis

    w = nis.Material("W", mass="1 kg")                         # natural tungsten
    result = nis.irradiate(w, spectrum="14 MeV", flux=1e14, time="1 y", cooling=["1 h", "1 d", "1 y"])
    print(result)                                              # activity and decay heat at each time
    result.top(5)                                              # the main nuclides

    nis.data.process("jendl5", ["neutrons.tar.gz", "decay/"])  # a library from your own ENDF files

    lib = nis.Library("jeff4")                                 # the nuclear data
    lib.nuclide("Co60"), lib.decay_chain("U238"), lib.reaction("Fe56", "n,p")

    s = nis.sensitivity(w, by="heat", spectrum="14 MeV", flux=1e14, time="1 y", cooling="1 d")
    s.reactions(5)                                             # the cross sections that matter most

The core functions (nis.core) and the data files (nis.data.download) are there for more control.
"""

from ._nispy import __version__, core, data, zai
from ._data import LIBRARIES, data_folder, download
from ._library import DecayChain, Library, Nuclide
from ._process import process
from ._reactions import Reaction
from ._materials import Material
from ._spectra import spectrum
from ._results import Comparison, ComparisonTable, Result, Snapshot, Table
from ._inventory import Schedule, compare, decay, irradiate
from ._sensitivity import Sensitivity, SensitivityTable, sensitivity

# the downloads and the processing are in the data module, with the other data functions
data.download = download
data.process = process
data.data_folder = data_folder
data.LIBRARIES = LIBRARIES

__all__ = ["__version__", "Comparison", "ComparisonTable", "DecayChain", "Library", "Material", "Nuclide", "Reaction",
           "Result", "Schedule", "Sensitivity", "SensitivityTable", "Snapshot", "Table", "compare", "core", "data",
           "decay", "irradiate", "sensitivity", "spectrum", "zai"]
