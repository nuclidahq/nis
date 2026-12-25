# NIS

**NIS (Nuclear Inventory Simulator)** calculates how the nuclides in a material change with radioactive decay,
neutron irradiation and fission. After each time step, it gives:

- the atoms of each nuclide,
- the activity (Bq),
- the decay heat (W).

You can use NIS in Python, with the package `nispy`, or from the command line, with the program `nis`.

![The fission products of U-235 on the chart of the nuclides, from 1 second to 1000 years](images/fission_burst_chart.gif)

## A first look

```bash
pip install nispy
```

Irradiate 1 kg of natural tungsten with 14 MeV neutrons for one year, then let it cool:

```python
import nispy as nis

tungsten = nis.Material("W", mass="1 kg")
result = nis.irradiate(tungsten, spectrum="14 MeV", flux=1e14, time="1 y", cooling=["1 d", "1 y"])
print(result)
```

```text
W (1000 g), 14 MeV at 1e+14 n/cm²/s for 1 y, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  end of irradiation         4.7696e+14   1.0733e+01  W185 (38 %)
  1 d                        3.4255e+14   5.2605e+00  W185 (53 %)
  1 y                        2.6416e+13   3.1271e-01  W181 (75 %)
```

Look at the nuclear data, change it, and compare:

```python
lib = nis.Library("jeff4")
print(lib.reaction("W182", "n,2n"))                 # the values that NIS uses
print(lib.decay_chain("W181"))

higher = lib.copy("W182(n,2n) +10 %")
higher.reaction("W182", "n,2n").scale(1.1)
print(nis.compare(tungsten, [lib, higher], spectrum="14 MeV", flux=1e14, time="1 y", cooling=["1 y"]))
```

The NIS data release gives the nuclear data: NIS downloads it the first time that you need it.

## Where to go

| You want to | Read |
|---|---|
| install NIS | [Install](install.md) |
| do a first calculation | [Quick start](quickstart.md) |
| see short examples | [Examples](examples.md) |
| irradiate a material, or let it decay, in a few lines | [Calculations in a few lines](guide/calculations.md) |
| see a half-life, a decay chain or a cross section | [Nuclear data in Python](guide/library.md) |
| change a cross section and compare the results | [Change the data, and compare](guide/what-if.md) |
| know the names, the units and the sink | [Basic concepts](guide/concepts.md) |
| use the core functions: matrices, models and steps | [Irradiation and cooling](guide/irradiation.md) |
| calculate fission products | [Fission](guide/fission.md) |
| change the core data | [Change the nuclear data](guide/change-data.md) |
| run NIS with no Python | [The nis program](guide/command-line.md) |
| find a function | [Python API](reference/index.md) |
| know how NIS calculates, and its limits | [Method and limits](method.md) |

```{toctree}
:hidden:
:caption: Start

install
quickstart
examples
```

```{toctree}
:hidden:
:caption: User guide

guide/calculations
guide/library
guide/what-if
guide/concepts
guide/nuclear-data
guide/irradiation
guide/fission
guide/change-data
guide/checks
guide/command-line
guide/input-files
```

```{toctree}
:hidden:
:caption: Reference

reference/index
method
```

```{toctree}
:hidden:
:caption: Project

benchmarks
developers
```
