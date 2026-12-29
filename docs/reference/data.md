# nispy.data

The download and the processing of the nuclear data, and the list of the nuclides that NIS follows.

:::{py:module} nispy.data
:::

## Download

::::{py:function} download(library="jeff4", parts=None, folder=None, force=False, source="release") -> dict[str, str]
Download the files of a library, and return the path of each file by part, for example
`{"decay": "/home/me/.cache/nis/jeff4.dec"}`. A file that is there is not downloaded again, but a cross section file of
an older release is replaced.
See [Nuclear data](../guide/nuclear-data.md).

:param library: `"jeff4"`, `"jeff311"`, `"endfbvii1"`, `"endfbviii0"` or `"endfbviii1"`.
:param parts: a list of `"decay"`, `"nfy"`, `"sfy"` and `"reactions"`. `None` is all the files of the library.
:param folder: the folder for the files. `None` is {py:func}`data_folder`.
:param force: download the files again.
:param source: `"release"` gets the files that are ready to use, from GitHub. `"original"` gets the files of the publisher, and
  makes the NIS files from them. `"original"` does not have the `"reactions"`.
:raises ValueError: if the library or the part does not exist, or if the checksum of a download is not correct.
::::

:::{py:function} data_folder() -> pathlib.Path
The folder of the downloads: `$NIS_DATA` if it is set, else `$XDG_CACHE_HOME/nis`, else `~/.cache/nis`.
:::

:::{py:data} LIBRARIES
:type: dict[str, list[str]]

The libraries, and the parts of each: `{"jeff4": ["decay", "nfy", "sfy", "reactions"], ...}`.
:::

## Process

::::{py:function} process(name, sources, *, title=None, only=None, temperature=293.6, jobs=None) -> Processed
Make a library from ENDF-6 files: decay data, fission yields and neutron data. Then use it by its name:
`nispy.Library(name)`. See [Process your own library](../guide/nuclear-data.md#process-your-own-library).

:param name: the name of the library: letters, digits, `-`, `_` and `.`. Not a name in {py:data}`LIBRARIES`.
:param sources: a file, a folder or an archive (zip, tar, gz, bz2, xz), or a list of them. If a nuclide is in more than
  one source, the last one is used.
:param title: the name in the results, for example `"JENDL-5"`. `None` is the name.
:param only: the nuclides to make cross sections for, for example `["Fe56"]`. `None` is all the nuclides.
:param temperature: the temperature of the cross sections in K.
:param jobs: the number of nuclides to process at the same time. `None` is the number of cores.
:raises ValueError: if an argument is not correct, if a nuclide is two times in one source with different data, or if
  the sources have no data that NIS can use.
:raises FileNotFoundError: if a source does not exist.
::::

::::{py:class} Processed
The report of {py:func}`process`. `print(report)` gives all of it. A nuclide that failed is not in the library.

:::{py:attribute} ok
:type: bool

`True` if no nuclide failed.
:::

:::{py:attribute} nuclides
:type: dict[str, int]

The number of nuclides of each part: `"decay"`, `"nfy"`, `"sfy"` and `"reactions"`.
:::

:::{py:attribute} files
:type: dict[str, str]

The path of the file of each part.
:::

:::{py:attribute} failed
:type: dict[str, dict[str, str]]

The errors: `{part: {nuclide: error}}`. The part `"files"` has the ENDF files that NIS cannot read.
:::

:::{py:attribute} ignored
:type: list[str]

The files of the sources that are not ENDF files.
:::
::::

## The nuclides

:::{py:function} ALL_ZAIS() -> list[int]
The ZAI of each nuclide that NIS follows. The position in this list is the index in the matrices and the vectors.
:::

:::{py:data} ZAI_SIZE
:type: int

The size of the matrices and the vectors: the number of nuclides, and 1 for the sink.
:::

:::{py:data} SINK_INDEX
:type: int

The index of [the sink](../guide/concepts.md#the-sink), the last one.
:::

:::{py:function} Z_ELEMENT_MAP() -> dict[int, str]
The symbol of each element by its charge number: `Z_ELEMENT_MAP()[26]` is `"Fe"`.
:::

:::{py:function} NATURAL_ABUNDANCES() -> dict[int, dict[int, float]]
The natural isotopic composition of the elements, by charge number: `{Z: {ZAI: atom fraction}}`. The fractions
of an element sum to 1. `NATURAL_ABUNDANCES()[74][741840]` is `0.3064`, the fraction of W184 in natural tungsten.
{py:class}`nispy.Material` uses it for an element. The source is CIAAW, *Isotopic compositions of the elements 2024*,
or NIST (*Atomic Weights and Isotopic Compositions*) for the elements where CIAAW gives only a range. Natural Ta180
is the isomer Ta180m (ZAI 731801).
:::

:::{py:function} ISOTOPE_MASSES() -> dict[int, float]
The mass of each natural isotope in g/mol (AME2020), by ZAI: `ISOTOPE_MASSES()[741840]` is `183.9509332`.
:::
