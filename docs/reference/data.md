# nispy.data

The download of the nuclear data, and the list of the nuclides that NIS follows.

:::{py:module} nispy.data
:::

## Download

::::{py:function} download(library="jeff4", parts=None, folder=None, force=False, source="release") -> dict[str, str]
Download the files of a library, and return the path of each file by part, for example
`{"decay": "/home/me/.cache/nis/jeff4.dec"}`. A file that is there is not downloaded again.
See [Nuclear data](../guide/nuclear-data.md).

:param library: `"jeff4"`, `"jeff311"`, `"endfbvii1"` or `"endfbviii0"`.
:param parts: a list of `"decay"`, `"nfy"`, `"sfy"` and `"reactions"`. `None` is all the files of the library.
:param folder: the folder for the files. `None` is {py:func}`data_folder`.
:param force: download the files again.
:param source: `"release"` gets the files of the NIS data release. `"original"` gets the files of the publisher, and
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
