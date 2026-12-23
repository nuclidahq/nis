# Nuclear data

NIS needs nuclear data files. They are not in the package.

## Download the data

```python
import nispy as nis

files = nis.data.download("jeff4")                             # all the files of the library
files = nis.data.download("jeff4", parts=["decay", "nfy"])     # only some of the files
```

`download` gives a dictionary with the path of each file:

| Part | File | What | Read it with |
|---|---|---|---|
| `"decay"` | `jeff4.dec` | half-lives, decay modes, decay energies | `decay_data_from_file` |
| `"reactions"` | `jeff4.reac` | neutron cross sections, 1102 groups at 293.6 K | `reaction_data_from_file` |
| `"nfy"` | `jeff4.nfy` | fission yields, neutron induced fission | `fission_yields_from_file` |
| `"sfy"` | `jeff4.sfy` | fission yields, spontaneous fission | `fission_yields_from_file` |

The files come from the [nuclear data release](https://github.com/nuclidahq/nis/releases/tag/data-v1) of NIS.
NIS checks the SHA-256 of each download. A file that you have is not downloaded again; use `force=True` to
download it again.

## The libraries

| Key | Library | `decay` | `nfy`, `sfy` | `reactions` | Source and licence |
|---|---|---|---|---|---|
| `jeff4` | JEFF-4.0 | yes | yes | yes | OECD NEA Data Bank, CC-BY-4.0 |
| `jeff311` | JEFF-3.1.1 | yes | yes | no | OECD NEA Data Bank, CC-BY-4.0 |
| `endfbvii1` | ENDF/B-VII.1 | yes | no | no | NNDC, public |
| `endfbviii0` | ENDF/B-VIII.0 | yes | no | no | NNDC, public |

You can use files from different libraries together, for example the JEFF-3.1.1 decay data with the JEFF-4.0
cross sections.

If you publish results, cite the library that you used, for example JEFF-4.0 of the OECD NEA.

## Where the files go

The files go into the first of these folders:

1. the `folder` that you give to `download`,
2. the folder in the environment variable `NIS_DATA`,
3. `$XDG_CACHE_HOME/nis`, if `XDG_CACHE_HOME` is set,
4. `~/.cache/nis`.

`nis.data.data_folder()` gives the folder that NIS uses if you give no `folder`.

:::{note}
The JEFF-4.0 cross sections are 106 MB to download and about 900 MB on the disk. The other files are
much smaller.
:::

## Read the cross sections faster

The cross section file is large, and it takes a few seconds to read. Make a binary cache of it one time, then read the
cache:

```python
from pathlib import Path

core = nis.core
files = nis.data.download("jeff4", parts=["reactions"])
cache = Path(files["reactions"]).with_suffix(".nisreac")

if not cache.exists():
    core.write_reaction_cache(core.reaction_data_from_file(files["reactions"]), str(cache))

reaction_data = core.reaction_data_from_file(str(cache))
```

`reaction_data_from_file` reads both types of file. Make the cache again when the cross section file changes, or if a
new version of NIS does not accept it. Use a cache only on the type of machine that made it.

## Use other data

- **Your own ENDF files.** The decay data and the fission yields must be ENDF-6 files, with all the nuclides in one
  file. The cross sections must be group-wise (INT=1), for example from GROUPIE or GROUPR.
- **Other libraries, for example TENDL.** The repository has a program that downloads and processes them. See
  [processing](https://github.com/nuclidahq/nis/blob/main/processing/README.md).
- **Data made by hand.** See [Change the nuclear data](change-data.md).
- **The original files.** `nis.data.download("jeff4", source="original")` gets the decay data and the fission yields
  from the publisher, and makes the NIS files on your machine.
