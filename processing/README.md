# Data processing

Get the nuclear data for NIS. The data is not in git: `process.py` downloads it and makes the NIS data files in `data/`.

- **Decay data and fission yields:** downloaded from the NEA data bank and the NNDC, and joined into one ENDF tape
  for each library (`data/<library>.dec`, `.nfy`, `.sfy`).
- **Reaction data:** made from the raw ENDF neutron files of a library (JEFF-4.0, ENDF/B-VIII.1, TENDL), with
  [rustjoy](https://github.com/nuclidahq/rustjoy) (a Rust port of [NJOY2016](https://github.com/njoy/NJOY2016),
  used as a Python package; it also has prustpro, a Rust port of [PREPRO](https://github.com/IAEA-NDS/PREPRO)).
  All the steps are one rustjoy recipe in the Python process: no programs to build, and no files between the steps.
  The result is one file of 1102 group cross sections (INT=1), `data/<library>.reac`, and the NIS cache of it (`.nisreac`).

```bash
python3 processing/process.py bootstrap      # all the data the tests and the examples need
python3 processing/process.py libraries      # the libraries that can be downloaded
python3 processing/process.py decay jeff4    # data/jeff4.dec
python3 processing/process.py yields jeff4   # data/jeff4.nfy and data/jeff4.sfy
python3 processing/process.py reactions jeff4   # data/jeff4.reac (download, run, combine)
```

**A library that is not in the list, or your own files:** use `nispy.data.process` in Python (see the
[guide](../docs/guide/nuclear-data.md#process-your-own-library)), or the same as a command. It reads files, folders and
archives of neutron data, decay data and fission yields, and makes `data/libraries/<name>/`:

```bash
uv run python processing/process.py library jendl5 jendl5-n.tar.gz jendl5-n_upd1.tar.gz jendl5-dec/ --title JENDL-5
```

The list of libraries, with the address and the MD5 of each file, is in [nisdata/libraries.py](nisdata/libraries.py).
To add a library, add its files there. A download is in `processing/raw/<library>/`, and a file that is there is
not downloaded again. If the MD5 is not correct, the file is renamed to `<name>.bad` and the command stops.

```
processing/
    process.py          the command
    nisdata/            the code (a python package: the standard library, and rustjoy for NJOY and PREPRO)
        pipeline.py     one nuclide: runs the recipe (the log, the progress, --keep)
        decks.py        the recipe: the NJOY and PREPRO operations (rustjoy.operations) with their settings
        runner.py       many nuclides at the same time
        levels.py       corrects the reactions that are less than the sum of their levels
        locks.py        lets only one process at a time write the files of a folder
        endf.py         read ENDF headers, join the processed files into one
        testfiles.py    get the NJOY2016 test files (for the tests)
        fetch.py        download (with a progress bar, a stopped download continues), unpack
        libraries.py    the libraries that can be downloaded, and how to make the NIS data files from them
        custom.py       a library from any ENDF files (nispy.data.process)
        ukaea1102.txt   the 1102 group bounds (eV)
    tools/              the NJOY2016 test files, from 'testfiles' (not in git)
    raw/                the raw ENDF files, from 'fetch' (not in git)
    out/                the processed files, one for each nuclide (not in git)
```

## Quick start

You need Python 3.10 or newer with the package rustjoy (the decay data and the fission yields need only Python 3.9
or newer, no other packages).

```bash
pip install 'rustjoy>=0.7,<0.8'                           # NJOY and PREPRO (or: pip install nispy)
python3 processing/process.py tendl --year 2025           # download, process all, join: data/tendl2025.reac
./build/bin/nis -d data/jeff311.dec -r data/tendl2025.nisreac -i examples/activate.inp
```

`tendl` downloads the archive (3.5 GB for TENDL-2025, the download continues if the connection drops),
processes the files **directly from the archive** and joins them. The archive is not unpacked: TENDL-2025 has
2850 neutron files and 14 GB unpacked, but only a few files are out of the archive at one time.

You can also do the steps one at a time:

```bash
python3 processing/process.py fetch --year 2025           # processing/raw/TENDL-2025-n/ (--no-unpack: only the .tgz)
python3 processing/process.py run processing/raw/TENDL-2025-n --output processing/out/tendl2025
python3 processing/process.py combine processing/out/tendl2025 --output data/tendl2025.reac \
    --title "TENDL-2025 Incident Neutron File (1102 groups)"
```

Any library works with `run` and `combine`: give the folders or files of the ENDF neutron files, or one tar
archive of them (for example `processing/raw/TENDL-2025-n.tgz`).
`run` finds the incident neutron files (NSUB=10) in all the folders and ignores the other files
(thermal scattering, photo-atomic, ...). `--only Fe56 Co59` processes only some nuclides.
Each nuclide must be there only one time, because its output file has the name of the nuclide
(`Fe56.asc`, `Ag110m.asc`).

`combine` makes the NIS cache too, with `build/bin/nis_cache` (build NIS first, or give `--nis-cache`).

## The steps for one nuclide

These are the steps of the UKAEA processing for FISPACT-II (the `dpp` prototype), with the same inputs. All of them
are one rustjoy recipe (`decks.recipe`, with `rustjoy.operations`): NJOY and PREPRO operations in one expression,
with two branches that run at the same time.

```python
recipe = ((prepro & (njoy | Select(MERGE_NJOY)))     # the two branches, at the same time
          | Merger(MERGE_BOTH) | Select(MERGE_SELECT) | Select(MERGE_FINAL)
          | Fixup(...) | Dictin() | Groupie(...))
groups = recipe.run(Evaluation.from_file(path), hooks=[...])
```

| Step | Operations | What it does |
|---|---|---|
| PREPRO branch | LINEAR, RECENT, SIGMA1 | linear cross sections, resonances, Doppler broadening at 293.6 K |
| | SIXPAK, LINEAR | isomer production (MF9) from the MF6 data, if the file has it |
| | MERGER, ACTIVATE | MF9 into MF10 (activation cross sections for each isomer) |
| | MT5 (Python) | the products of MT=5 from MF6 into MF10: sigma_5(E) times the yield of each product. Only if there is no MF10/MT5: SIXPAK and ACTIVATE make the same products for most files |
| NJOY branch | RECONR, BROADR, UNRESR, HEATR, GASPR, MERGER | PENDF at 293.6 K, with the kerma and damage (MT 301-447) and the gas production (MT 203-207) |
| Then | MERGER (3 times) | add the NJOY heating, damage and gas data, keep MF1-3, 8, 10, 33 and 40 |
| | FIXUP, DICTIN | make the data consistent (sums), make the index (MF1/MT451) again |
| | GROUPIE | average in the UKAEA 1102 groups |
| | levels.py (Python) | (n,p) to (n,α) are not less than the sum of their levels (MT 600-849). In some files the resonances are only in the levels, and PREPRO does not add them to the reaction: Cl35(n,p) and O16(n,α) in JEFF-4.0 |

The program checks that the output has the material and the 1102 group total cross section.

## Speed

- **Many cores.** `run` processes `-j` nuclides at the same time (the default is the number of cores). The
  largest files start first, so that no long nuclide runs alone at the end.
- **NJOY at the same time as PREPRO.** The NJOY branch and the PREPRO branch of the recipe run at the same time,
  because they do not need each other. NJOY is the longest step.
- **All in memory, one recipe.** The recipe runs in rustjoy, in the Python process: no decks, no subprocesses, no
  work folders, and no tapes through Python between the steps (only the MT5 step reads its tape in Python).
  rustjoy runs without the Python GIL, so the nuclides run at the same time. Only the files that `run` takes out of
  an archive are written, in `/dev/shm` (a memory file system) if it has sufficient space; give
  another place with `--work-dir`.
- **Low memory.** rustjoy frees each tape when no step needs it, and the hook keeps no tape (also with `--keep`,
  which writes each tape at once). For 5 nuclides (Ar37 to U235), the peak memory of one nuclide is about half of
  the peak memory of the rustjoy 0.5 steps (U235: 1.0 GB in place of 1.8 GB), with the same time.
- **Two threads for each nuclide.** Each branch runs with one thread, because `-j` nuclides run at the same time.
  Set `NISDATA_THREADS=1` to run one branch after the other (slower, with a lower peak memory: U235 0.86 GB), or a
  larger number to give each branch more threads. The output does not change.
- **rustjoy for NJOY.** rustjoy gives the same tapes as NJOY2016, byte for byte, and it is faster. For the
  41 neutron files of the NJOY2016 tests, the NJOY deck gives the same PENDF tape with both programs, and takes
  130 s with rustjoy and 273 s with NJOY2016 (one file at a time, 4 cores). The test `NjoyTests` checks that the
  NJOY branch gives the same PENDF tape as the NJOY deck, byte for byte.
- **No extra NJOY tapes.** The NJOY deck does not write ASCII copies of the RECONR and UNRESR tapes (the
  UKAEA deck has two MODER steps for them). Nothing reads them, and NJOY is about 20% faster.
- **prustpro for PREPRO.** prustpro (the Rust port of PREPRO 2026, `rustjoy.prustpro`) gives the same output as the
  Fortran PREPRO (compiled with `-O2`), byte for byte, and is faster: for 14 nuclides of the NJOY2016 tests (H2 to
  Pu240, `-j 4`), the PREPRO steps take 127 s in place of 247 s. RECENT is 2 times faster, MERGER and FIXUP 4 times,
  ACTIVATE 10 times; SIGMA1 has the same speed. The options of each step are those of the UKAEA decks: the test
  `UkaeaDeckTests` runs the recipe, and each UKAEA deck on the input of its step (with
  `rustjoy.prustpro.run_program`), and checks that the tapes are the same,
  byte for byte.
- **Done is not done again.** A nuclide with an output file is skipped, so a stopped run continues where it
  stopped. `--force` processes all again.

For example, 14 files from the NJOY2016 tests (TENDL, ENDF/B-VIII.0, from H2 to Pu240) take 55 s on 4 cores.

## Output

In a terminal, `run`, `reactions` and `tendl` show a live view: a progress bar for all the nuclides (with the time
left), and a line for each nuclide that runs, with its step and its time (`sigma1 + njoy`: NJOY runs at the same
time). A failure stays above the view. At the end, a summary: the number of nuclides done, skipped and failed, the
steps that took the most time, and the longest nuclides. When the output is not a terminal (a file, CI), or with
`--progress plain`, there is one line for each nuclide that ends. `NO_COLOR=1` stops the colours.

## Failures

A nuclide can fail if PREPRO or NJOY cannot process its data. The run goes on with the other nuclides.
If one branch of a nuclide fails, rustjoy stops the other branch after its current module. At the end, the command
gives the failed nuclides and the first error message of each. The full output of all
the steps is in `<output>/logs/<nuclide>.log`, and `<output>/summary.json` has the result and the time of each
step for each nuclide. `--keep` writes the tape of each step (`LINEAR.OUT`, `RECONR.OUT`, `MERGER_0.OUT`, ..., `GROUPIE.OUT`) and the log to a folder in
`--work-dir`, so you can find a problem.

## Notes

- `fetch` downloads `https://tendl.imperial.ac.uk/tendl_<year>/tar_files/TENDL-n.tgz` (TENDL moved there from
  tendl.web.psi.ch). If the site moves again, give the address with `--url`, or download and unpack the files yourself and use `run`.
- The rustjoy version is fixed by the package (`rustjoy>=0.7,<0.8`); the processing stops if another version is
  installed.
- `testfiles` clones NJOY2016 (`processing/tools/`), but does not build it: the processing tests use its test files.
- The tests are in [processingtests.py](../src/tests/python/processingtests.py). The tests that run NJOY and PREPRO
  need rustjoy and `testfiles` first (they use two files from the NJOY2016 tests).
