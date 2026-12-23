# Quick start

This page does two calculations, a neutron irradiation and a decay chain, in two ways:

- [with the simple API](#with-the-simple-api): a few lines, for the usual calculations,
- [with the core functions](#with-the-core-functions): each step, with all the control.

The results are the same. You need `nispy` (see [Install](install.md)) and an internet connection for the first run.

## With the simple API

### A neutron irradiation

Irradiate Fe-56 with 14 MeV neutrons for 5 minutes, then let it cool for 3 hours.

```python
import nispy as nis

iron = nis.Material(atoms={"Fe56": 1e22})
result = nis.irradiate(iron, spectrum="14 MeV", flux=1e10, time="5 min", cooling=["1 h", "2 h", "3 h"])
print(result)
```

```text
Fe56 (0.9288 g), 14 MeV at 1e+10 n/cm²/s for 5 min, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  end of irradiation         2.5265e+05   1.0133e-07  Mn56 (100 %)
  1 h                        1.9313e+05   7.7444e-08  Mn56 (100 %)
  2 h                        1.4763e+05   5.9191e-08  Mn56 (100 %)
  3 h                        1.1286e+05   4.5240e-08  Mn56 (100 %)
```

- The first run downloads the JEFF-4.0 data: about 110 MB. The next runs use the same files.
- The flux is in n/cm²/s.
- The cooling times are from the end of the irradiation.

`top()` gives the main nuclides:

```python
print(result.top(3))
```

```text
3 h: activity 1.1286e+05 Bq
  nuclide              Bq       %  half-life
  Mn56         1.1276e+05   99.91  2.579 h
  Fe55         9.9281e+01    0.09  2.747 y
  Mn54         7.5542e-11    0.00  312.2 d
```

### A decay chain

Start with 1000 Bq of Rn-222, and let it decay for 4 hours. A `Library` gives the decay constant, to change the
activity to atoms:

```python
lib = nis.Library("jeff4")
radon = nis.Material(atoms={"Rn222": 1000.0 / lib.nuclide("Rn222").decay_constant})
result = nis.decay(radon, ["1 h", "2 h", "4 h"])
print(result)
```

```text
Rn222 (1.757e-13 g), decay, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  1 h                        3.7236e+03   2.7101e-09  Po218 (27 %)
  2 h                        4.6060e+03   3.2819e-09  Po218 (21 %)
  4 h                        4.8561e+03   3.4528e-09  Pb214 (20 %)
```

The activity increases, because the daughters of Rn-222 have short half-lives. Print the chain to see them:

```python
print(lib.decay_chain("Rn222", min_branching=0.01))
```

```text
Rn222 (3.823 d)
└── α 100 % -> Po218 (3.071 min)
    └── α 99.98 % -> Pb214 (26.92 min)
        └── β- 100 % -> Bi214 (19.8 min)
            └── β- 99.98 % -> Po214 (162.3 µs)
                └── α 100 % -> Pb210 (22.23 y)
                    └── β- 100 % -> Bi210 (5.011 d)
                        └── β- 100 % -> Po210 (138.4 d)
                            └── α 100 % -> Pb206 (stable)
```

There are more examples in [Examples](examples.md), and all the options in
[Calculations in a few lines](guide/calculations.md).

## With the core functions

The core functions show each part of a calculation: the nuclear data, the matrices, the model and the results. Use
them when you need more control, or speed for many runs. See [Basic concepts](guide/concepts.md).

### A decay chain

Start with 1000 Bq of Rn-222, and calculate its daughters for 4 hours.

**1. Get the decay data.** The first call downloads the file. The next calls use the same file again.

```python
import nispy as nis

core = nis.core

files = nis.data.download("jeff4", parts=["decay"])
decay_data = core.decay_data_from_file(files["decay"])
```

**2. Make the decay matrix.** It contains the rate of each decay, from each parent to each daughter.

```python
decay_mat = core.decay_mat(decay_data)
```

**3. Describe the problem.** A model has the atoms at the start and the time steps. NIS uses atoms, so change the
activity to atoms with the decay constant.

```python
rn222 = decay_data[nis.zai.get_from_name("Rn222")]

model = core.BasicModel()
model.nuclides = {"Rn222": 1000.0 / rn222.decay_constant}      # atoms
model.steps = [core.TimeStep(120.0) for _ in range(120)]       # 120 steps of 2 minutes
```

**4. Solve.** There is one result for each step.

```python
results = core.compute_steps(model, decay_mat)
print(f"{results[-1].nuclides['Pb214']:.4e} atoms of Pb214")
```

```text
2.2670e+06 atoms of Pb214
```

**5. Get the activity and the decay heat.** They need the inventory as a vector.

```python
energy_data = core.decay_energy_data(decay_data)
inventory = core.vector_from_inventory(results[-1].nuclides)

print(f"{core.compute_activity(energy_data, inventory):.1f} Bq")
print(f"{core.compute_decay_heat(energy_data, inventory).total:.3e} W")
```

```text
4856.1 Bq
3.453e-09 W
```

![The activity of Rn-222 and its daughters](images/radon_chain.png)

The script with the plot is
[radon_chain.py](https://github.com/nuclidahq/nis/blob/main/examples/python/radon_chain.py).

### A neutron irradiation

Irradiate Fe-56 with 14 MeV neutrons for 5 minutes, then let it cool for 3 hours.

**1. Get the cross sections.** This download is 106 MB, and the file is about 900 MB on the disk.

```python
files = nis.data.download("jeff4", parts=["decay", "reactions"])
reaction_data = core.reaction_data_from_file(files["reactions"])
```

**2. Give the neutron spectrum**, and make the reaction matrix from it. This spectrum has one group,
from 13.8 to 14.2 MeV.

```python
spectrum = core.Spectrum([1.38e7, 1.42e7], [1.0])      # group bounds (eV), one value for each group
reaction_mat = core.reaction_mat(reaction_data, spectrum)
```

**3. Solve the steps.** The second number of a step is the flux in n/m²/s. A flux of 0 is cooling.

```python
model = core.BasicModel()
model.nuclides = {"Fe56": 1e22}
model.spectrum = spectrum
model.steps = [core.TimeStep(300.0, 1e14)] + [core.TimeStep(3600.0, 0.0)] * 3

results = core.compute_steps(model, decay_mat, reaction_mat)

time = 0.0
for step, result in zip(model.steps, results):
    time += step.dt
    inventory = core.vector_from_inventory(result.nuclides)
    activity = core.compute_activity(energy_data, inventory)
    heat = core.compute_decay_heat(energy_data, inventory)
    print(f"{time:7.0f} s  Mn56 {result.nuclides['Mn56']:.3e}  {activity:.3e} Bq  {heat.total:.3e} W")
```

```text
    300 s  Mn56 3.383e+09  2.527e+05 Bq  1.013e-07 W
   3900 s  Mn56 2.585e+09  1.931e+05 Bq  7.745e-08 W
   7500 s  Mn56 1.976e+09  1.476e+05 Bq  5.919e-08 W
  11100 s  Mn56 1.510e+09  1.129e+05 Bq  4.524e-08 W
```

Most of the activity is Mn-56, from the reaction Fe-56 (n,p). Its half-life is 2.6 hours.

## Next

- [Examples](examples.md): short examples with the simple API.
- [Nuclear data in Python](guide/library.md): half-lives, decay chains and cross sections.
- [Basic concepts](guide/concepts.md): the names of the nuclides, the units and the sink.
- [Irradiation and cooling](guide/irradiation.md): more about the spectrum and the steps.
- [Fission](guide/fission.md): make the fission products.
