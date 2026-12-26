"""
Make a NIS library from your own ENDF files:

    nis.data.process("jendl5", ["jendl5-n.tar.gz", "jendl5-dec/", "jendl5-fpy/"], title="JENDL-5")
    lib = nis.Library("jendl5")
"""

from __future__ import annotations

import sys

from ._data import processed_folder
from ._library import forget_files
from ._names import _zai_from_name
from ._nisdata import custom, endf
from ._nispy import core

DEFAULT_TEMPERATURE = custom.DEFAULT_TEMPERATURE


def count_nuclides(part: str, path) -> int:
    """Read a file of a library, and give its number of nuclides (None for the cross sections: only read it)."""
    if part == "reactions":
        # a nuclide can have no reaction that NIS uses (He4), so there is no number to compare
        core.reaction_data_from_file(str(path))
        return None
    if part == "decay":
        return len(core.decay_data_from_file(str(path)))
    return len(core.fission_yields_from_file(str(path)))


def _endf_name(nuclide) -> str:
    """the name of a nuclide as the processing writes it: "fe-56" is "Fe56" (also a nuclide that NIS does not follow)"""
    zai = _zai_from_name(str(nuclide)) if isinstance(nuclide, str) else int(nuclide)
    return endf.Material(0, zai//10, zai % 10, endf.NEUTRON_SUBLIBRARY).name


def process(name: str, sources, *, title: str = None, only=None, temperature: float = DEFAULT_TEMPERATURE,
            jobs: int = None) -> custom.Processed:
    """
    Make a library from ENDF-6 files: decay data, fission yields and neutron data. Then use it by its name:
    nis.Library(name), or library=name in a calculation.

        nis.data.process("jendl5", ["jendl5-n.tar.gz", "jendl5-n_upd1.tar.gz", "jendl5-dec/", "jendl5-fpy/"])
        nis.data.process("test", "jendl5-n.tar.gz", only=["Fe56"], temperature=600)

    name:        the name of the library: letters, digits, "-", "_" and ".".
    sources:     a file, a folder or an archive (zip, tar, gz, bz2, xz), or a list of them. The type of the data comes
                 from the files. If a nuclide is in more than one source, the last one is used: give the corrections
                 of a library after the library.
    title:       the name in the results, e.g. "JENDL-5". None: the name.
    only:        make the cross sections of these nuclides only, e.g. ["Fe56", "Co59"]. None: all.
    temperature: the temperature of the cross sections (K).
    jobs:        how many nuclides to process at the same time. None: the number of cores.

    The cross sections are made in 1102 groups with rustjoy (NJOY and PREPRO), which can take a long time. A stopped
    run continues where it stopped, and a new run processes only the nuclides that changed. The library has the data
    of the sources of the last run: give all the sources each time.

    Returns a report: print(report), report.ok, report.failed ({part: {nuclide: error}}), report.nuclides and
    report.files. A nuclide that failed is not in the library.
    """
    if only is not None:
        only = [only] if isinstance(only, (str, int)) else only
        only = [_endf_name(nuclide) for nuclide in only]
    folder = processed_folder()
    try:
        report = custom.process_library(name, sources, folder, title=title, only=only, temperature=temperature,
                                        jobs=jobs, count=count_nuclides)
    finally:
        # the files can be new: a library that read them before must read them again
        forget_files(folder/str(name))
    print(report, file=sys.stderr, flush=True)
    return report
