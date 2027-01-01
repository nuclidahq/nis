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

JEFF-4.0 and ENDF/B-VIII.1 come from the releases of
[nuclidahq/datasets](https://github.com/nuclidahq/datasets/releases).
The other libraries come from the [nuclear data release](https://github.com/nuclidahq/nis/releases/tag/data-v1) of NIS.
NIS checks the SHA-256 of each download. A file that you have is not downloaded again; use `force=True` to
download it again. If two processes need the same file, one downloads it and the other waits.

:::{important}
NIS 1.3 and older used JEFF-4.0 cross sections with two errors: (n,p) of Cl35 was too small below 1 MeV (almost 0
for thermal neutrons), and (n,α) of O16 was 0 below 6 MeV. NIS replaces this file the first time that you use it.
If the download fails, NIS uses the old file and gives a warning. NIS does not replace a cross section file that you
made yourself with an older version, but it gives a warning: make the file again.
If you made a `.nisreac` cache from it, make the cache again.
:::

## The libraries

| Key | Library | `decay` | `nfy`, `sfy` | `reactions` | Source and licence |
|---|---|---|---|---|---|
| `jeff4` | JEFF-4.0 | yes | yes | yes | OECD NEA Data Bank, CC-BY-4.0 |
| `jeff311` | JEFF-3.1.1 | yes | yes | no | OECD NEA Data Bank, CC-BY-4.0 |
| `endfbvii1` | ENDF/B-VII.1 | yes | no | no | NNDC, public |
| `endfbviii0` | ENDF/B-VIII.0 | yes | no | no | NNDC, public |
| `endfbviii1` | ENDF/B-VIII.1 | no | no | yes | NNDC, public |

You can use files from different libraries together. For example, `nis.Library("jeff4", reactions="endfbviii1")` has the
ENDF/B-VIII.1 cross sections with the JEFF-4.0 decay data and fission yields.

If you publish results, cite the library that you used, for example JEFF-4.0 of the OECD NEA.

## Where the files go

The files go into the first of these folders:

1. the `folder` that you give to `download`,
2. the folder in the environment variable `NIS_DATA`,
3. `$XDG_CACHE_HOME/nis`, if `XDG_CACHE_HOME` is set,
4. `~/.cache/nis`.

`nis.data.data_folder()` gives the folder that NIS uses if you give no `folder`.

:::{note}
The JEFF-4.0 cross sections are 223 MB to download and about 930 MB on the disk (ENDF/B-VIII.1: 160 MB and 630 MB). The
other files are much smaller.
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

## Process your own library

`nis.data.process` makes a NIS library from files in the ENDF-6 format: a library that NIS does not have, for example
JENDL-5, or your own evaluations. Download the files, then process them one time:

```python
import nispy as nis

report = nis.data.process("jendl5", ["jendl5-n.tar.gz", "jendl5-n_upd1.tar.gz", "jendl5-dec/", "jendl5-fpy/"],
                          title="JENDL-5")
```

Then use the library by its name, as `"jeff4"`:

```python
lib = nis.Library("jendl5")
tungsten = nis.Material("W", mass="1 kg")
result = nis.irradiate(tungsten, spectrum="14 MeV", flux=1e14, time="1 y", library="jendl5")
```

**The sources** are a file, a folder or an archive (zip, tar, gz, bz2, xz), or a list of them. You do not need to unpack
or sort the files:

- NIS finds the type of the data (decay data, fission yields, cross sections) in each file.
- If a nuclide is in more than one source, NIS uses the last one. Thus give the corrections of a library after the
  library, in the correct order.
- If a nuclide is two times in one source, with different data, NIS stops with an error.
- If a source has no ENDF-6 files, or if an archive is damaged, NIS stops with an error.

**The options:**

| Option | Use |
|---|---|
| `title="JENDL-5"` | the name of the library in the results |
| `only=["Fe56", "Co59"]` | make the cross sections of these nuclides only, for a quick test |
| `temperature=600` | the temperature of the cross sections in K (the default is 293.6 K) |
| `jobs=4` | the number of nuclides to process at the same time (the default is the number of cores) |

**The time.** The decay data and the yields take seconds. The cross sections take from seconds to minutes for each
nuclide. You can stop a run: the next run with the same sources continues. Only one run at a time
can make a library: a second run with the same name stops with an error. A new run processes only the nuclides
that changed. A nuclide can use 1 GB of memory, so use a smaller `jobs` if the memory is not sufficient.

:::{important}
The library has the data of the sources of the last run. Give all the sources each time, not only the new ones.
:::

**Check the report.** NIS prints it at the end, and `process` returns it:

```python
print(report)
report.ok          # False if a nuclide failed
report.failed      # {part: {nuclide: error}}
report.nuclides    # {"decay": 4071, "nfy": 31, "sfy": 10, "reactions": 795}
```

A nuclide that failed is **not in the library**. Compare the numbers of nuclides with the numbers of the publisher.
The logs of the cross sections are in the folder `nuclides/logs` of the library.

**The parts.** A library can have only some of the parts. Take the other parts from another library:

```python
lib = nis.Library(decay="jeff4", reactions="jendl5")
```

The library is in the folder `libraries/<name>` of `nis.data.data_folder()`. To remove it, delete this folder.

## Use other data

- **One file that is ready.** The decay data and the fission yields must be ENDF-6 files, with all the nuclides in one
  file. The cross sections must be group-wise (INT=1), for example from GROUPIE or GROUPR. Then use
  `nis.Library(decay="my.dec", reactions="my.reac")`. Do not join ENDF files with `cat`: NIS gives an error for such
  a file. Use `nis.data.process`.
- **TENDL.** `nis.data.process` can read the archive of TENDL. The repository also has a program that downloads it. See
  [processing](https://github.com/nuclidahq/nis/blob/main/processing/README.md).
- **Data made by hand.** See [Change the nuclear data](change-data.md).
- **The original files.** `nis.data.download("jeff4", source="original")` gets the decay data and the fission yields
  from the publisher, and makes the NIS files on your machine.
