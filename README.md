# NIS


Nuclear Inventory Simulator


## Dependencies

- Eigen (For matrix manipulation and solvers)
- ENDFtk (For reading ENDF files)
- Catch2 (For unit testing)

ENDFtk has its own dependencies, which are all header only but need to be pulled locally too.

All dependencies are header only, so only include paths need to be set.


If you follow the script in `docker/setup_local_deps.sh`, running it in the root directory of this repository, it should setup all the correct dependencies as needed.


## Build

Once you have all the dependencies locally, you can then compile via:

```bash
mkdir build
cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j4
```


### python bindings

There are 2 ways to build the python module `pynis`. Use only one of them.

#### Way 1: uv (recommended)

[uv](https://docs.astral.sh/uv/) builds `pynis` and installs it, with numpy, scipy, pytest and matplotlib,
into the folder `.venv` of this project. You do not run CMake, and you do not set `PYTHONPATH`.

1. Build and install (run it again after each change to the C++ code):

    ```bash
    uv sync
    ```

    `uv sync` builds `pynis` again when a file in `src/` (`.cpp`, `.hpp`, `CMakeLists.txt`) changes, or `pyproject.toml`.
    To make it build again in all cases: `uv sync --reinstall-package pynis`.
    `uv sync` does not build the `nis` program (`build/bin/nis`) or the C++ tests. For them, use CMake (Way 2).

2. Run python with `uv run`:

    ```bash
    uv run python                                   # a python shell, "import pynis" works
    uv run pytest src/tests/python/testsuite.py     # the tests
    # a script, for example the benchmarks (see "Benchmarks" below)
    uv run python scripts/bench.py run fns \
        --decay-data data/jeff311.dec --reaction-data data/jeff4.reac --output results.csv
    ```

    Or activate the env one time in your shell, then use `python` and `pytest` as usual:

    ```bash
    source .venv/bin/activate
    python -c "import pynis"
    ```

**Important:** `pynis` is only in `.venv`. If you type `python3` without `uv run` and without activating `.venv`,
you get your system python, and `import pynis` gives `ModuleNotFoundError`.

**Python version:** uv uses the version in [.python-version](.python-version) (3.14). It downloads that version
if you do not have it. Your system python does not change. To use another version:

```bash
uv python pin 3.13     # writes 3.13 to .python-version
uv sync                # makes .venv again, and builds pynis for 3.13
```

If numpy or pytest fail to import (for example "unknown slot ID" or "name 'frozendict' is not defined"),
they do not support that python version yet. Go back to 3.14.

If `PYTHONPATH` is set in your shell (from Way 2), unset it before you use uv: `unset PYTHONPATH`.

#### Way 2: CMake

Make a virtual env with pybind11, numpy and scipy:

```bash
python3 -m venv venv
source venv/bin/activate
python3 -m pip install pybind11 numpy scipy
```

Then build, with the python of the env (`-DPython_EXECUTABLE`). When you change the python version, make a new env
and a new build folder, and do these steps again:

```bash
source venv/bin/activate
mkdir build
cd build
cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_PY_API=ON -DPython_EXECUTABLE=`which python3` -Dpybind11_DIR=`pybind11-config --cmakedir` ..
make -j4
```

The module is then in `build/bin/python3`. Add that folder to `PYTHONPATH`, and use the python of the env:

```bash
export PYTHONPATH=$PWD/bin/python3
python3 -c "import pynis"
```

`-DBUILD_TOOLS=OFF` builds only the library and the python module, not the `nis` programs.


## Quick start: the benchmarks in 4 steps

[workflow.py](workflow.py) does all of it: get the dependencies, build, get and process the nuclear data, run the
benchmark for each library and compare the results. It needs only Python 3.9 or newer (and the build tools).

```bash
python3 workflow.py setup      # the C++ dependencies, NIS (CMake) and pynis (uv)
python3 workflow.py data       # the decay data, and the reaction data of each library (NJOY and PREPRO: hours the first time)
python3 workflow.py bench      # run the FNS benchmark for each reaction library, all with the same decay data
python3 workflow.py compare    # results/fns-stats.txt and results/fns-summary.png
```

`compare` does the steps before it that are necessary (`data`, then `bench`), so `python3 workflow.py compare` is
enough after `setup`. Choose the data with `--reactions` (`jeff4`, `tendl<year>`) and `--decay` (`jeff311`, `jeff4`,
`endfbvii1`, `endfbviii0`):

```bash
python3 workflow.py compare --reactions jeff4 tendl2025 --decay jeff4     # the default
python3 workflow.py compare --reactions jeff4 --decay jeff311
```

Choose the benchmark with `--benchmark` (`fns` if not given, or `irdff2`, `exfor14`, `fission_decay_heat`), or run
all of them with `--benchmark all`. The fission benchmark uses the fission yields of `--yields` (the same library
as `--decay` if not given):

```bash
python3 workflow.py compare --benchmark exfor14
python3 workflow.py compare --benchmark all --reactions jeff4    # results/<benchmark>-stats.txt and <benchmark>-summary.png
```

Each run is in `results/<benchmark>-<reactions>+<decay>.csv`, with the label `<reactions>+<decay>`, so the runs
can not be mixed up. A run is done again only when its data changes (`--force`: all again). `--reprocess`
processes all the nuclides of the reaction libraries again (hours), and then does the runs again. Other commands:
`test-data` (the files that the tests need), `test` (the C++ and the Python tests), `clean` (delete the results).
`-j 8` sets the number of cores.

In a terminal, the output is a live view: each step with its time and the last lines of its output, and for the
processing of a library, a progress bar for all the nuclides and a line for each nuclide that runs (its step and
its time). At the end, a summary. `--progress plain` (and any output that is not a terminal, for example CI) gives
all the output, line by line. `NO_COLOR=1` stops the colours.

## Nuclear data

The nuclear data is not in git. [processing/process.py](processing/process.py) downloads it from the
NEA data bank (data.oecd-nea.org) and the NNDC (www.nndc.bnl.gov), checks the MD5 of each file, and writes the
NIS data files into `data/`. It needs only Python 3.9 or newer (no other packages).

```bash
python3 processing/process.py bootstrap --no-reactions   # the decay data and the fission yields, a few minutes
python3 processing/process.py bootstrap                  # and data/jeff4.reac too, some hours (NJOY and PREPRO)
```

`bootstrap` gets the files that the tests and the examples use:

| File | What | From |
|---|---|---|
| `data/jeff311.dec` | JEFF-3.1.1 decay data | NEA |
| `data/endfbvii1.dec` | ENDF/B-VII.1 decay data | NNDC |
| `data/jeff311.nfy`, `data/jeff311.sfy` | JEFF-3.1.1 neutron induced and spontaneous fission yields | NEA |
| `data/jeff4.reac` | JEFF-4.0 neutron cross sections in 1102 groups, made from the raw ENDF files with NJOY and PREPRO | NEA |

`bootstrap` builds rustjoy (NJOY) and PREPRO first if they are not there (it needs git, cargo and gfortran, see
[processing/README.md](processing/README.md)). A file that is already in `data/` is not made again (`--force` makes it again).

You can get other libraries too:

```bash
python3 processing/process.py libraries            # the libraries and their files
python3 processing/process.py decay jeff4 endfbviii0   # data/jeff4.dec and data/endfbviii0.dec
python3 processing/process.py yields jeff4             # data/jeff4.nfy and data/jeff4.sfy
python3 processing/process.py reactions jeff4          # data/jeff4.reac
python3 processing/process.py tendl --year 2025        # data/tendl2025.reac
```

| Library | Decay | Fission yields | Neutron cross sections |
|---|---|---|---|
| `jeff311` (JEFF-3.1.1) | yes | yes | |
| `jeff4` (JEFF-4.0) | yes | yes | yes |
| `endfbvii1` (ENDF/B-VII.1) | yes | | |
| `endfbviii0` (ENDF/B-VIII.0) | yes | | |
| TENDL (`tendl` command) | | | yes |

The reaction data files have the version of the processing in their first line (`nisdata 3`). A file or a
processed folder (`processing/out/<library>`) of an older version is made again. Version 3 adds the products of
MT=5 (n,anything), which the files of version 1 do not have (version 2 had an error in them, and is never used).
For TENDL, MT=5 starts at 30 MeV, so a version 1 file gives the same results for a spectrum below 30 MeV (FNS):
`--allow-old` (of `process.py` and of `workflow.py`) uses it as it is. For JEFF-4.0, MT=5 starts lower (Mn55: 0.6 MeV).
`tendl` uses the unpacked folder `processing/raw/TENDL-<year>-n/` if the archive is not there (no new download).

Some files need small changes before ENDFtk can read them. The program makes them, and they do not change the data that NIS uses:
the JEFF-4.0 yield files get a first line (TPID), and one gamma line of the JEFF-4.0 decay data (`NT=8`) gets
two empty conversion coefficients (`NT=12`).

## Example

To test your build, after compiling as above, try the following:

```bash
./build/bin/nis --decay-data ./data/jeff311.dec --reaction-data ./data/jeff4.reac --input examples/h3_halflife.inp
```

If successful, you should see roughly half remains as H3 and the other half has beta decayed to He3. The second
number is the standard deviation from the uncertainties of the nuclear data (see [Uncertainties](#uncertainties)):

```bash
H3 5.00518e+19 ...
He3 4.99482e+19 ...
```


After the nuclides, the output gives the total activity (Bq) and the decay heat (W).
The decay heat comes from the average decay energies in the decay data (MF=8, MT=457), split into
light particles (beta, electrons), electromagnetic (gamma, x-rays) and heavy particles (alpha, recoil).

For neutron activation, add a `spectrum` to the input (see [examples/activate.inp](examples/activate.inp)) and give the reaction data too:

```bash
./build/bin/nis --decay-data ./data/jeff311.dec --reaction-data ./data/jeff4.reac --input examples/activate.inp
```

The spectrum is the neutron flux in n/cm^2/s per group. The first line gives the group bounds in eV (ascending), the second line gives one value per group.
The reaction data must be group-wise (INT=1), for example as processed by NJOY GROUPR.
To make it from the raw ENDF files of a library (for example the latest TENDL), with NJOY and PREPRO on all the
cores, see [processing/README.md](processing/README.md):

```bash
python3 processing/process.py tools                   # build rustjoy (NJOY) and PREPRO
python3 processing/process.py tendl --year 2025       # data/tendl2025.reac and data/tendl2025.nisreac
```

Reading the ENDF reaction file (about 1 GB for JEFF-4) takes a few seconds for each run. Make a binary cache
of it one time, then give the cache to `nis` (or to the Python `reaction_data_from_file`) in place of the ENDF file:

```bash
./build/bin/nis_cache --reaction-data ./data/jeff4.reac --output ./data/jeff4.nisreac
./build/bin/nis --decay-data ./data/jeff311.dec --reaction-data ./data/jeff4.nisreac --input examples/activate.inp
```

`nis` finds from the file header if it is a cache or an ENDF file. Make the cache again when the ENDF file
changes, or after an update of NIS that changes the cache version. The cache uses the byte order of the machine that made it.
Cache version 2 adds the inelastic levels that break up (see below), so make a version 1 cache again.

**Inelastic levels that break up.** NIS does not use the inelastic levels (MF=3, MT=51-91), because the nuclide does
not change. But a level of a light nuclide can break up into particles, e.g. Li7 + n -> n + t + alpha. The ENDF-6
flag LR of the level gives the reaction with the same products (LR=33: (n,nt)), and NIS adds the level to that
reaction. In JEFF-4.0 these are the levels of Li6 (n,nd), Li7 (n,nt), B10 (n,na), (n,nd2a) and (n,np), C12 (n,n3a)
and N14 (n,np). They give all the tritium of Li7 (0.30 b at 14.1 MeV) and most of the He4 of Li6 above 2 MeV.

For more than one step, give one `dt` line for each step, in order, with the step length in seconds and the total flux in n/m^2/s:

```
dt 3600 1e14
dt 60 0
dt 600 0
```

The spectrum is normalised to the flux of each step, so it only gives the shape. A flux of 0 is a cooling step (decay only).
A `dt` line with no flux uses the spectrum as it is given (or decay only if there is no spectrum).
With more than one step, the output gives the nuclides, activity and decay heat after each step, under a
`step <n>` line with the time since the start and the flux.

Note, you need the nuclear data in `data/` first (see [Nuclear data](#nuclear-data)).

### Fission yields

Without fission yields, a fission (MT=18) goes to the sink: the fissile nuclide is lost, but no fission products are made.
Give a fission yield file (ENDF MF=8 MT=454, the independent yields) to make the fission products:

```bash
# get the JEFF-3.1.1 yields from the NEA data bank: data/jeff311.nfy and data/jeff311.sfy
python3 processing/process.py yields jeff311
./build/bin/nis -d data/jeff311.dec -r data/jeff4.nisreac -i run.inp \
    --fission-yields data/jeff311.nfy --sf-yields data/jeff311.sfy
```

- `--fission-yields` (`-y`): neutron induced fission. Each fission makes each product at the fission rate times its
  independent yield. The decay data then makes the rest of each decay chain.
- `--sf-yields`: spontaneous fission (decay mode 6) makes the fission products too, at the partial decay rate times the yield.
- A nuclide that has no yields in the file still goes to the sink. So does a product that NIS does not track.
  A product isomer that NIS does not track goes to the ground state.

The yields are given at a few incident energies (for JEFF-3.1.1: thermal, 400 keV or 500 keV, and 14 MeV).
For each energy group of the fission cross section, NIS takes the yields at the middle of the group (in lethargy),
with linear interpolation in energy between the yield energies, and the nearest set outside them. The groups are
weighted by their fission rate. So a thermal spectrum uses the thermal yields, and a 14 MeV spectrum the 14 MeV yields.

In Python:

```python
yields = nis.core.fission_yields_from_file("data/jeff311.nfy")
reaction_mat = nis.core.reaction_mat(reaction_data, spectrum, yields)
decay_mat = nis.core.decay_mat_from_file("data/jeff311.dec", nis.core.fission_yields_from_file("data/jeff311.sfy"))
```

### Change the nuclear data (Python API)

The matrices are made from data types that do not depend on ENDF (C++: [src/nis/data](src/nis/data), namespace `nis::data`).
ENDF ([src/nis/endf](src/nis/endf)) is only one way to fill them. You can read the data from a file, change it, or make it
by hand, and then make the matrices from it:

| Data | Type | Read from a file | Make the matrix |
|---|---|---|---|
| Decay | `DecayData`: a dict of `DecayNuclide` by ZAI | `decay_data_from_file` | `decay_mat(decay_data, sf_yields=None)`, `decay_energy_data(decay_data)` |
| Cross sections | `ReactionData`: a list of `CrossSection` | `reaction_data_from_file` | `reaction_mat(reaction_data, spectrum, fission_yields=None)` |
| Fission yields | `FissionYieldData`: a dict of `FissionYields` by parent ZAI | `fission_yields_from_file` | (given to the two functions above) |

```python
import pynis as nis
core = nis.core
co60 = nis.zai.get_from_name("Co60")

# decay: change a half-life (s) and the decay modes
decay_data = core.decay_data_from_file("data/jeff311.dec")
decay_data[co60].half_life = 1.5e8
decay_data[co60].modes = [core.DecayMode(rtyp=1, branching_ratio=0.9),      # beta-
                          core.DecayMode(rtyp=10, branching_ratio=0.1)]     # unknown, to the sink
decay_data[co60].modes[0].branching_ratio = 0.95                            # change one mode in place
decay_data[nis.zai.get_from_name("H3")] = core.DecayNuclide(half_life=3.9e8, modes=[core.DecayMode(1, 1.0)])
decay_mat = core.decay_mat(decay_data)
energy_data = core.decay_energy_data(decay_data)   # for activity and decay heat

# cross sections: change, add or remove a reaction (ENDF MT number, group bounds in eV, values in barns)
reaction_data = core.reaction_data_from_file("data/jeff4.nisreac")
fe56 = nis.zai.get_from_name("Fe56")
for xs in reaction_data.find(fe56, 102):          # (n,g)
    xs.values = [1.1*v for v in xs.values]
reaction_data.remove_reactions(fe56, 103)         # no (n,p)
reaction_data.append(core.CrossSection(fe56, 107, [1e6, 2e7], [0.05, 0.05]))   # (n,a)
reaction_mat = core.reaction_mat(reaction_data, spectrum)

# fission yields: one dict (product ZAI -> independent yield) for each incident energy (eV)
yields = core.fission_yields_from_file("data/jeff311.nfy")
u235 = nis.zai.get_from_name("U235")
yields[u235] = core.FissionYields(u235, [0.0253], [{561400: 0.06, 421000: 0.06}])
reaction_mat = core.reaction_mat(reaction_data, spectrum, yields)
```

Notes:

- `decay_data[zai]`, `reaction_data[i]`, `reaction_data.find(...)` and `yields[zai]` give the item in the data, not a copy,
  so a change to them changes the data. Do not keep them after you add items to `reaction_data`.
- `CrossSection.energies` and `values` are NumPy arrays (`float64`), and `FissionYields.energies` and `yields` are
  lists. All four are copies in Python: set them as a whole (`xs.values = new_values`), not one item at a time.
  Each read makes a new copy, so in a loop read them once into a variable (`energies = xs.energies`).
  `DecayNuclide.modes` is not a copy.
- `DecayMode.rtyp` uses the ENDF decay numbers: 0 gamma, 1 beta-, 2 beta+/EC, 3 IT, 4 alpha, 5 neutron,
  6 spontaneous fission, 7 proton, 10 unknown (to the sink). 1.5 is beta- then neutron emission.
- A half-life of infinity (or 0) is stable. `DecayNuclide.decay_constant` can be read and set too.
- NIS does not check the branching ratios. `DecayNuclide.total_branching_ratio` gives their sum.
- Only nuclides in `nis.data.ALL_ZAIS()` are in the matrices. A product that is not tracked goes to the sink.

To solve irradiation and cooling steps, use `compute_steps`. Each step starts from the result of the step before,
and it gives one result for each step. The flux of a step is in n/m^2/s, like in the input files:

```python
model = core.BasicModel()
model.nuclides = {"Co59": 1e20}
model.spectrum = spectrum                        # the spectrum of reaction_mat, in n/cm^2/s
model.steps = [core.TimeStep(3600.0, 1e17),      # 1 hour at 1e17 n/m^2/s
               core.TimeStep(86400.0, 0.0),      # 1 day of cooling
               core.TimeStep(3600.0)]            # 1 hour with the spectrum as it is given
results = core.compute_steps(model, decay_mat, reaction_mat)   # no reaction_mat is decay only
```

The flux of a step scales the reaction matrix by `flux_scale(step, spectrum_total)`. By default, `spectrum_total` is the total of
`model.spectrum`. You can also give `spectrum_total` and `solver` (default `solver_cram48`).

For a full example that needs no data files, see [examples/python/tritium_decay.py](examples/python/tritium_decay.py).
It makes the H3 decay data by hand, then gives the inventory, activity and decay heat for 5 half-lives:

```bash
uv run python examples/python/tritium_decay.py
```


### Uncertainties

NIS gives the uncertainty of each result (the atoms of each nuclide, the activity and the decay heat) from the
uncertainties of the nuclear data. It uses these uncertainties:

| Data | From | Note |
|---|---|---|
| half-lives | the decay data (ENDF MF=8 MT=457) | |
| branching ratios | the decay data | the ratios of a nuclide keep their sum |
| average decay energies | the decay data | only for the decay heat |
| independent fission yields | the yield files (MF=8 MT=454), neutron induced and spontaneous | the yields of a set keep their sum |
| reaction rates | covariances that you give (see below) | collapsed with the spectrum |
| flux | a relative uncertainty that you give | the same for all the irradiation steps |

NIS uses only the data of the nuclides that atoms can get to. Each parameter is a relative change of one value of
the data. Parameters with a covariance are correlated. All the other parameters are independent.

There are two methods. Use both, because each one shows something that the other does not:

- **linear**: first order (the sandwich rule). The derivatives are the exact derivatives of the CRAM48 solution of
  each step: each derivative uses the LU factorisations of the nominal solve again (no new factorisation). Each
  parameter then costs 24 back-substitutions in each step, so many parameters cost less than one Monte Carlo
  sample each. The tests compare them with a 60 digit matrix exponential (agreement to about 1e-10). This
  method also gives the **budget**: the parameters that give the most variance.
- **monte-carlo**: lognormal sampling, with the covariances of the data. The mean of each parameter is its
  nominal value, and the values stay positive. The default is Latin hypercube sampling (`lhs`), or `random`. In
  Python, `sobol` uses a scrambled Sobol sequence (it needs scipy), and you can also give your own samples. This method is correct also for large uncertainties (for
  example TENDL reactions over 30 %). It gives the mean, the 2.5 and 97.5 percentiles, and the standard error of the
  standard deviation, so you can see if there are enough samples. The standard error is for independent samples:
  for Latin hypercube samples it is an upper limit, and for Sobol samples it does not apply (compare runs with
  other seeds). With no seed, each run uses a random seed, so each run has other samples. The output gives the
  seed (`seed` after `samples` in the `nis` output, `result.seed` in pynis): give it to repeat a run exactly.

If the two methods do not agree, the result is not linear in the data. Then use the Monte Carlo result.

Data that is not correct stops the calculation with an error: a covariance matrix that is not symmetric or not
positive semi-definite, a correlation larger than 1, or the same pair of reactions 2 times. Data that is given but
not used (for example the uncertainty of a reaction that is not in the reaction data) gives a warning: the program
writes it to stderr, and in Python it is in `result.warnings`.

**The `nis` program.** By default, `nis` uses the linear method, because it is much quicker than Monte Carlo.
The time of the linear method increases with the number of uncertain parameters: with only decay data, it is about
the same time as the values only, but with fission yields there are thousands of parameters, and it can take some
seconds (i.e. for Cf252 and U235 with spontaneous fission yields there are 3611 parameters, and with 4 cores the
linear method takes about 8 times the time of the values only). To get the values only, use `method none`.

The output with uncertainties is not the same as before: it starts with an `uncertainty` section (the method and
the number of parameters), and each value has its standard deviation after it. A program that reads the output of
`nis` must allow for this, or the deck must have `method none`. If a deck has no `uncertainty` section and the
uncertainty can not be found because data is not correct, `nis` gives a warning and the values only, as before.
With an `uncertainty` section, that is an error. Other errors of the uncertainty propagation always stop `nis`.

The uncertainty settings are in the input deck, in an `uncertainty` section. All the settings are optional:

```
uncertainty
    method linear                 # linear (the default), monte-carlo (slower) or none (the values only)
    flux 0.02                     # the relative uncertainty of the flux of all the irradiation steps
    default_reaction 0.1          # the relative uncertainty of each reaction that has no reaction line
    reaction Co59 102 0.05        # target, MT, relative uncertainty
    reaction Fe56 5 0.2 Mn54      # MT=4 and MT=5 also need the product
    budget 10                     # linear: the 10 parameters that give the most variance
    samples 1000                  # monte-carlo: the number of samples (default 500)
    seed 1                        # monte-carlo: the seed of the random numbers (default: a random seed)
    sampling lhs                  # monte-carlo: lhs (Latin hypercube, the default) or random
    threads 0                     # the number of threads, 0 (the default) is all the cores that nis can use
                                  # (also the maximum; on Linux, with the CPU affinity and a cgroup CPU quota)
```

The section ends at an empty line, and lines that start with `#` are comments. A setting that is not known, a
value that is not correct, a setting that is given 2 times or a reaction line that is not correct stops `nis` with
an error that gives the line. A setting that the method does not use (for example `samples` with `method linear`)
gives a warning. With no reaction lines and no `default_reaction`, only the decay data, the fission yields and the
flux have uncertainties.

```bash
./build/bin/nis -d data/jeff311.dec -r data/jeff4.nisreac -i benchmarks/fns/Co/2000exp_5min.inp
```

```
activity
    total 71710.2 3733.87

decay_heat
    total 2.84009e-08 1.51924e-09
    ...

activity_budget
    0.850094 Co59 (n,a)
    0.147538 neutron flux
    0.00120648 Co59 (n,2n)
```

**Reaction uncertainties.** At the moment the reaction data has no covariances, because the processing (rustjoy)
has no ERRORR yet. Give them in one of these ways:

- the program: `reaction` lines and `default_reaction` in the `uncertainty` section of the deck (see above).
- a CSV file, one reaction on each line, `target,mt,relative_uncertainty` (for MT=4 and MT=5, also the product,
  for example `Fe56,5,0.2,Mn54`). Python reads it with `unc.read_reaction_uncertainties("reactions.csv")`, and
  `bench.py run --reaction-uncertainty` uses it. It has the same checks as the `reaction` lines of the deck: a line
  that is not correct, or a reaction that is 2 times in the file, stops with an error that gives the line.
- Python: `ReactionCovariance`, a relative covariance matrix in energy groups, for one reaction or between two
  reactions of a nuclide. This is the format of ERRORR (MF=33, MF=40). NIS collapses it with the spectrum and the
  cross section, so the covariance groups can be coarser than the 1102 groups of the cross sections.

In Python (`pynis.uncertainty`):

```python
import pynis as nis
core, unc = nis.core, nis.uncertainty
co59 = nis.zai.get_from_name("Co59")

covariances = [
    unc.relative_uncertainty(unc.ReactionKey(co59, 102), 0.05),                 # (n,g): 5 % at all energies
    unc.ReactionCovariance(unc.ReactionKey(co59, 16), unc.ReactionKey(co59, 16),  # (n,2n) in 2 groups (eV)
                           [1e6, 1.4e7, 2e7], [[0.04**2, 0.5*0.04*0.08], [0.5*0.04*0.08, 0.08**2]]),
]
options = unc.Options()
options.flux_uncertainty = 0.02
options.threshold = 1e10                          # the nuclides in the results
options.budget_nuclides = ["Co60"]                # also the budget of Co60

result = unc.propagate_linear(model, decay_data, reaction_data, fission_yields, sf_yields, covariances, options)
step = result.steps[-1]
print(step.heat.value, step.heat.std, step.nuclides["Co60"].relative_std)
for c in step.heat_budget:
    print(f"{c.fraction:.1%} {c.name}")

options.samples = 1024
options.sampling = "sobol"                        # or "lhs" (the default) or "random"
mc = unc.propagate_monte_carlo(model, decay_data, reaction_data, fission_yields, sf_yields, covariances, options)
print(mc.steps[-1].heat)     # value, std, mean, lower and upper (95 %), std_error
print(mc.warnings)           # data that was given but not used
```

`unc.uncertain_parameters(...)` gives the parameters (name, kind, relative uncertainty and correlation block).
`Options` can switch off each type of data (`half_lives`, `branching_ratios`, `decay_energies`,
`fission_yields`, `reactions`). The data types have the uncertainties too, so you can change them:
`DecayNuclide.half_life_uncertainty`, `DecayMode.branching_ratio_uncertainty`, `FissionYields.uncertainties`
(all are absolute standard deviations).

Not yet included: the uncertainty of the initial inventory (so of the fission pulses of the fission decay heat
benchmark), the uncertainty of the shape of the spectrum, and the covariances of the decay data between nuclides
(ENDF has none).

## Tests

### C++ tests

```bash
./build/bin/nistests
```

They need no nuclear data. They test the solver, the steps of an input (irradiation and cooling), the input
reader (also all the benchmark decks in `benchmarks/`), ENDF reading, the reaction matrix, fission yields, the reaction
cache and the uncertainty propagation.

### Python tests

They need the python bindings (see [python bindings](#python-bindings)):

```bash
uv run pytest src/tests/python/testsuite.py                    # all the tests
uv run pytest -m "not slow" src/tests/python/testsuite.py      # only the fast tests (less than 30 s)
uv run pytest -m slow src/tests/python/testsuite.py            # only the slow tests (about 1 min)
```

With the CMake build, set `PYTHONPATH` first and use `pytest` in place of `uv run pytest`:

```bash
export PYTHONPATH=./build/bin/python3
pytest src/tests/python/testsuite.py
```

The tests:

| File | What it tests | Needs |
|---|---|---|
| [scripttests.py](src/tests/python/scripttests.py) | the benchmark format and tools: read and check case files, the decks are made from the case files, units, results files, statistics, the `bench.py` commands, when the reaction cache is made again | nothing |
| [processingtests.py](src/tests/python/processingtests.py) | the data processing: ENDF headers, the NJOY and PREPRO inputs, joining files; with NJOY and PREPRO, two nuclides through all the steps and read by NIS | NJOY and PREPRO (`processing/process.py tools`) for some tests |
| [integrationtests.py](src/tests/python/integrationtests.py) | decay with JEFF-3.1.1 and ENDF/B-VII.1 | decay data |
| [solvertests.py](src/tests/python/solvertests.py) | CRAM48 against a 60 digit matrix exponential (mpmath) for random decay matrices, with and without loops | nothing (mpmath, a dev dependency) |
| [datatests.py](src/tests/python/datatests.py) | the decay matrix and decay energies of JEFF-3.1.1 and ENDF/B-VII.1: signs, branching ratios, mass number, known half-lives, isomers, alpha and proton emission, the two libraries against each other | decay data |
| [pulsetests.py](src/tests/python/pulsetests.py) | decay heat after a fission pulse: the integral is the delayed beta and gamma energy of ENDF MT=458 (U233, U235, Pu239, Pu241), the solver steps give the direct integral, JEFF-3.1.1 and ENDF/B-VII.1 decay data agree, a 1 ms irradiation is a pulse | decay data, the yield files (reaction data for one test) |
| [reactiontests.py](src/tests/python/reactiontests.py) | JEFF-4.0 reactions: thermal and 14.1 MeV cross sections against reference values, the inelastic levels that break up (Li7 tritium, Li6 deuterons, C12 3 alphas), the spectrum (linear in flux, bin splitting), the matrix structure, burn-up and Co60 activation against the analytic Bateman solution | reaction data |
| [fissiontests.py](src/tests/python/fissiontests.py) | JEFF-3.1.1 fission yields: 2 products per fission, thermal U235 gives the known Cs137 and Sr90 yields and fission to capture ratio, Cf252 spontaneous fission | decay and reaction data, the yield files |
| [fnstests.py](src/tests/python/fnstests.py) (slow) | FNS regression: runs all 132 FNS cases and compares with [nis_reference.csv](benchmarks/fns/results/nis_reference.csv), and checks that NIS stays as close to the experiment as now | decay and reaction data |
| [exfor14tests.py](src/tests/python/exfor14tests.py) | cross sections at given energies (format, results file, engine: the value of the group), the rules of the EXFOR converter, the 1162 EXFOR cases load; regression against [nis_reference.csv](benchmarks/exfor14/results/nis_reference.csv) | the engine and regression tests: decay and reaction data |
| [crosssectiontests.py](src/tests/python/crosssectiontests.py) | the `cross_section` quantity (with the fast decays, B10 -> Be8 -> 2 He4), the IRDFF-II converter, the 87 IRDFF-II cases load; regression against [nis_reference.csv](benchmarks/irdff2/results/nis_reference.csv) | the engine and regression tests: decay and reaction data |
| [fissionheattests.py](src/tests/python/fissionheattests.py) | the fission decay heat benchmark: the 44 cases load, the reference has all of them; regression against [nis_reference.csv](benchmarks/fission_decay_heat/results/nis_reference.csv) and C/E limits | the regression: decay data and the yield files |
| [uncertaintytests.py](src/tests/python/uncertaintytests.py) | the uncertainties: read from ENDF, linear against the exact answer and against a 60 digit matrix exponential (mpmath), correlated reactions and group covariances, Monte Carlo against the exact lognormal moments, the same derivatives in both methods for each type of parameter, both methods agree, the `nis` program and the benchmark engines | nothing (mpmath, the `nis` program for one test) |
| [nisprogramtests.py](src/tests/python/nisprogramtests.py) (slow) | the `nis` program: 3 FNS decks give the same as the reference, decay only steps, errors for bad input | decay and reaction data, the `nis` program |

"Decay data", "reaction data" and "the yield files" are the files in `data/` from
`python3 processing/process.py bootstrap` (see [Nuclear data](#nuclear-data)). A test that needs a file that is not there
is skipped. The `nis` program test uses `build/bin/nis`, or give its path: `NIS_BIN=path/to/nis`.

**When the FNS regression test fails:** a change to the code or to the data changed the decay heat (more than
1e-4, relative). The test gives the first values that changed. If the change is intended, make the reference again
and commit it:

```bash
uv run python scripts/bench.py run fns --decay-data data/jeff311.dec --reaction-data data/jeff4.reac \
    --output benchmarks/fns/results/nis_reference.csv
```

### CI

[.github/workflows/tests.yml](.github/workflows/tests.yml) runs on each push to `main`, `master` or `develop`,
and on each pull request:

- it builds NIS and runs the C++ tests, on Linux and macOS,
- it builds `pynis` with uv, gets the decay data and the fission yields (`bootstrap --no-reactions`, cached),
  and runs the fast Python tests, on Linux.

CI does not make the reaction data (it takes hours), so the tests that need it are skipped there.
Run them on your machine before you push a change to the physics.

### Releases

[.github/workflows/release.yml](.github/workflows/release.yml) makes a GitHub release when you push a tag `vX.Y.Z`.
The tag must match `.VERSION`. The release has:

- the programs `nis`, `nis_cache` and `input_writer`, for Linux (x86_64, aarch64), Windows (x86_64)
  and macOS (arm64, x86_64),
- the `pynis` wheels for CPython 3.12 to 3.15 on the same platforms (see `[tool.cibuildwheel]` in `pyproject.toml`),
- `SHA256SUMS.txt`.

To make a release, change `.VERSION`, merge to `main`, then tag `main`:

```bash
git tag v1.0.0
git push origin v1.0.0
```

To check the builds without a release, run the workflow by hand (Actions, release, Run workflow).

## Benchmarks

All the benchmarks are in [benchmarks/](benchmarks), in one standard format for all types of benchmark
(fusion, fission, ...). Each case has a case file `<case>.json` (the source of truth: the sample, the time steps,
the spectrum, the measured values and the results of other codes) and a NIS input deck `<case>.inp` made from it.
[benchmarks/README.md](benchmarks/README.md) gives the format, and how to add a benchmark.

| Benchmark | Type | Cases | What is measured |
|---|---|---|---|
| [fns](benchmarks/fns) | fusion | 132 | decay heat of foils after 14 MeV neutron irradiation (FNS, JAEA) |
| [fission_decay_heat](benchmarks/fission_decay_heat) | fission | 44 | beta, gamma and total decay heat after fission pulses and irradiations of U233, U235, U238, Pu239, Pu241 and Th232 (IAEA CoNDERC) |
| [irdff2](benchmarks/irdff2) | other | 87 | spectrum-averaged cross sections of dosimetry reactions in the Cf-252 spontaneous fission and U-235 thermal fission neutron spectra (IRDFF-II) |
| [exfor14](benchmarks/exfor14) | fusion | 1162 | cross sections of the reactions of the FNS foil nuclides at 13.5 to 15 MeV, 6800 data sets of EXFOR |

One program, [scripts/bench.py](scripts/bench.py), does all the work for all the benchmarks. These steps use uv
(see [python bindings](#python-bindings)), and the nuclear data (see [Nuclear data](#nuclear-data)).

1. Build and install `pynis` into `.venv`:

    ```bash
    uv sync
    ```

2. See the benchmarks, and check the case files and the decks:

    ```bash
    uv run python scripts/bench.py list
    uv run python scripts/bench.py check
    ```

3. Run all the cases of a benchmark (or all the benchmarks if you give no name). The results are in `results.csv`:

    ```bash
    uv run python scripts/bench.py run fns \
        --decay-data data/jeff311.dec --reaction-data data/jeff4.reac --output results.csv
    ```

    The first run makes the reaction cache `data/jeff4.nisreac` (see below). `--cases Co Fe/1996exp_7hour` runs
    only some cases. The cases run in parallel, one process per core (`--jobs`). For a fission benchmark, give the
    fission yields with `--fission-yields` (and `--sf-yields`).

4. Get the C/E statistics for NIS and the other codes in the case files (for FNS, FISPACT-II):

    ```bash
    uv run python scripts/bench.py stats results.csv
    ```

    The report has tables: the runs (A, B, ...), how many cases and points are within 10, 20 and 50% of the
    experiment, how well the runs agree with run A, and the cases where they differ most (`--worst 15`), with the
    median uncertainty of the experiment of each case. A case with an uncertainty over 50% can not test the codes
    well (it is yellow, or has a `*`). In a terminal the values have colours: green within 10%, yellow within 50%,
    red for more (`--color always|never`, or set `NO_COLOR`). `--output stats.txt` also writes it with no colours.

5. Make one plot of the C/E of all the cases, and one plot for each case:

    ```bash
    uv run python scripts/bench.py plot results.csv --summary fns_summary.png --cases-dir plots
    ```

    This is the summary plot for the FNS reference results
    [nis_reference.csv](benchmarks/fns/results/nis_reference.csv) (JEFF-3.1.1 decay and JEFF-4.0 reaction data).
    Each point is the geometric mean of C/E over the measured times of a case:

    ![C/E of all the FNS cases](benchmarks/fns/results/fns_summary.png)

**Compare nuclear data:** give each run a name with `--label`. The results column is then `nis (<label>)`, and
`stats` and `plot` show the runs with different labels next to each other (the first file is the one the others
are compared with). Files with the same label, or with no label, are joined: a later file replaces the same values.

```bash
uv run python scripts/bench.py run fns --label JEFF-4.0 \
    --decay-data data/jeff311.dec --reaction-data data/jeff4.nisreac --output results_jeff4.csv
uv run python scripts/bench.py run fns --label TENDL-2025 \
    --decay-data data/jeff311.dec --reaction-data data/tendl2025.nisreac --output results_tendl2025.csv
uv run python scripts/bench.py stats results_jeff4.csv results_tendl2025.csv
uv run python scripts/bench.py plot results_jeff4.csv results_tendl2025.csv --summary fns_compare.png
```

**Uncertainties of NIS:** `run --uncertainty linear` (or `monte-carlo`) also gives the standard deviation of each
decay heat and activity from the nuclear data (see [Uncertainties](#uncertainties)), in the column `nis uncertainty`.
Its options are `--reaction-uncertainty` (a CSV file), `--default-reaction-uncertainty`,
`--flux-uncertainty`, `--samples` and `--seed` (with no `--seed`, bench.py prints the random seed that all the
cases use). With `--engine nis`, bench.py adds them to the deck as an
`uncertainty` section (and `method none` with no `--uncertainty`), so the decks in `benchmarks/` stay as they are. `stats` then gives how many points agree with the experiment within
1 and 2 standard deviations of the difference, sqrt(u_nis^2 + u_exp^2) (about 68 % and 95 % if the uncertainties are
right), and chi2/N (about 1). `plot` shows the uncertainty of NIS as a band. The fission pulses and the cross sections
have no uncertainty yet.

```bash
uv run python scripts/bench.py run fns --decay-data data/jeff311.dec --reaction-data data/jeff4.reac \
    --uncertainty linear --default-reaction-uncertainty 0.1 --output results_unc.csv
uv run python scripts/bench.py stats results_unc.csv
```

**Reaction cache:** `run` uses the reaction cache. If `--reaction-data` is an ENDF file, the cache is
`<file>.nisreac` next to it (for example `data/jeff4.nisreac`). It is made first if it does not exist,
is older than the ENDF file, or is of another cache version.

**With the `nis` program:** each deck is a normal NIS input, so you can run one with the `nis` program. uv does not
build `nis`, so build it with CMake first (see [Build](#build)). `run --engine nis` runs all the decks with the
`nis` program in place of `pynis`, and gives the same results:

```bash
./build/bin/nis -d data/jeff311.dec -r data/jeff4.nisreac -i benchmarks/fns/Co/2000exp_5min.inp   # one deck
uv run python scripts/bench.py run fns --engine nis --nis build/bin/nis \
    --decay-data data/jeff311.dec --reaction-data data/jeff4.reac --output results_nis.csv
```

Each `nis` run reads the nuclear data again, so the reaction cache is important here: with it, all the FNS decks
run in about 30 s on 4 cores. The cache is made with the `nis_cache` program next to `--nis` (or give `--nis-cache`).

**Make a benchmark again from its original files:** a converter reads the original files and writes the case files
and the decks. For FNS, the original files are the FISPACT-II validation inputs
(`<material>/TENDL-2017_<case>.i`, `.out`, `.nuclides`, `<case>.exp` and `<case>_fluxes`):

```bash
uv run python scripts/bench.py convert fns --source path/to/fns
```

For the fission decay heat, the original file is the CoNDERC fission archive (`fission.zip`, from the fission section
of www-nds.iaea.org/conderc; download it with a web browser). Its cases have a fission source, so they need the
fission yields, and no reaction data:

```bash
uv run python scripts/bench.py convert fission_decay_heat --source path/to/fission.zip
uv run python scripts/bench.py run fission_decay_heat --decay-data data/jeff311.dec \
    --fission-yields data/jeff311.nfy --output results.csv
```

The C/E summary plots for the reference results (JEFF-3.1.1 decay data and fission yields) are in
[benchmarks/fission_decay_heat/results](benchmarks/fission_decay_heat/results). With JEFF-3.1.1, all 18 cases of the total
decay heat are within 10 % of the experiment. The beta heat of MacMahon (U235) is 19-28 % below NIS.

For IRDFF-II, the original files are the Cf-252 and U-235 spectra of the IRDFF-II spectra page
(nds.iaea.org/IRDFF/spectra.html: `irdff_sp_Cf252_ln.g` and `irdff_sp_U235_e80.g`, or the pointwise `.endf`) and,
optionally, their `_RR_UNC.pdf` listings (the cross sections that IRDFF-II calculates). Download them with a web
browser into one folder. The measured values are in
[benchmarks/irdff2/measured.csv](benchmarks/irdff2/measured.csv), copied from Tables 18 and 20 of the IRDFF-II paper
(A. Trkov et al., Nuclear Data Sheets 163 (2020) 1). Each case is one reaction in one spectrum, so it tests the
reaction data of one reaction (and its isomer data). The cases have no deck: run them with pynis.

```bash
uv run python scripts/bench.py convert irdff2 --source path/to/irdff
uv run python scripts/bench.py run irdff2 --decay-data data/jeff311.dec --reaction-data data/jeff4.reac \
    --output results.csv
```

With JEFF-4.0, 82 % of the 87 cases are within 10 % of the experiment, and 90 % within 20 %
([summary plot](benchmarks/irdff2/results/irdff2_summary.png)). The largest differences are the isomers Hg199m
(C/E 0.4), In116m from In115(n,g) (0.7) and Pb204m (0.8), and Si28(n,p) (1.2-1.3). The He4 production of Li6 and
B10 agrees with the experiment within 5 %: it needs the inelastic levels that break up (Li6 -> d + alpha) and the
decay of Be8 (B10 (n,t) -> Be8 -> 2 He4).

For EXFOR at 14 MeV, the original files are the EXFOR tables of the IAEA (github.com/IAEA-NDS/exfortables_py). Each
case is one reaction of a nuclide of the FNS foils (e.g. `Fe56/Mn56`), with all its EXFOR data sets from 13.5 to
15 MeV: 1162 reactions, 6800 data sets, 14800 values. The values are used as EXFOR gives them; the rules to select
the data sets, and how to get the files, are in [benchmarks/README.md](benchmarks/README.md#exfor14). NIS gives the
cross section at the energy of each value (the value of its group). The cases have no deck: run them with pynis.

```bash
uv run python scripts/bench.py convert exfor14 --source path/to/exfortables_py --decay-data data/jeff311.dec
uv run python scripts/bench.py run exfor14 --decay-data data/jeff311.dec --reaction-data data/jeff4.reac \
    --jobs 4 --output results.csv
uv run python scripts/bench.py plot results.csv --cases-dir plots     # one plot for each reaction, over the energy
```

With JEFF-4.0, the main reactions agree well, e.g. Fe56(n,p)Mn56 (C/E 0.99), Al27(n,a)Na24 (0.98) and
Nb93(n,2n)Nb92m (0.98) ([plots](benchmarks/exfor14/results)). For the 335 reactions above 100 mb, 45 % are within
10 % of the experiment and 65 % within 20 %. JEFF-4.0 has no data for 35 reactions (small ones, such as
Zr94(n,He3)Sr92). Two limits of the data make the largest differences:

- isomers that JEFF-4.0 does not split, as it has no MF=9 or MF=10 for the reaction: Co59(n,2n) gives all its Co58 in
  the ground state (Co58g C/E 2.8, Co58m 0), also Au197(n,2n)Au196n and Au197(n,n')Au197m.
- the gas production where JEFF-4.0 gives a reaction only in MT=5 (n,anything): the NIS data has the residual
  nucleus of MT=5 (from MF=10), but not the light particles. Fe56 gives Cr53 in MT=5, so its He4 production is 6 %
  of the experiment.

**Change a case:** edit the case file `<case>.json`, then make the decks again (do not edit a deck):

```bash
uv run python scripts/bench.py decks
```
