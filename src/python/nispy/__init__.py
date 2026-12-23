"""
nispy: the Python module of NIS, a nuclear inventory solver.

    import nispy as nis
    files = nis.data.download("jeff4")     # the decay data, fission yields and cross sections of JEFF-4.0
    decay_data = nis.core.decay_data_from_file(files["decay"])
"""

from ._nispy import __version__, core, data, zai
from ._data import LIBRARIES, data_folder, download

# the downloads are in the data module, with the other data functions
data.download = download
data.data_folder = data_folder
data.LIBRARIES = LIBRARIES

__all__ = ["core", "data", "zai"]
