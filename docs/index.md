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

```python
import nispy as nis

core = nis.core
files = nis.data.download("jeff4", parts=["decay"])
decay_data = core.decay_data_from_file(files["decay"])

model = core.BasicModel()
model.nuclides = {"Co60": 1e20}                       # atoms at the start
model.steps = [core.TimeStep(5 * 365.25 * 86400)]     # 5 years of decay

results = core.compute_steps(model, core.decay_mat(decay_data))
print(results[-1].nuclides["Co60"])                   # atoms after 5 years
```

## Where to go

| You want to | Read |
|---|---|
| install NIS | [Install](install.md) |
| do a first calculation | [Quick start](quickstart.md) |
| know the names, the units and the sink | [Basic concepts](guide/concepts.md) |
| irradiate a material with neutrons | [Irradiation and cooling](guide/irradiation.md) |
| calculate fission products | [Fission](guide/fission.md) |
| change a half-life or a cross section | [Change the nuclear data](guide/change-data.md) |
| run NIS with no Python | [The nis program](guide/command-line.md) |
| find a function | [Python API](reference/index.md) |
| know how NIS calculates, and its limits | [Method and limits](method.md) |

```{toctree}
:hidden:
:caption: Start

install
quickstart
```

```{toctree}
:hidden:
:caption: User guide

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
