# Quick start

This page does two calculations: a decay chain, then a neutron irradiation. You need `nispy`
(see [Install](install.md)) and an internet connection for the first run.

## A decay chain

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

## A neutron irradiation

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

- [Basic concepts](guide/concepts.md): the names of the nuclides, the units and the sink.
- [Irradiation and cooling](guide/irradiation.md): more about the spectrum and the steps.
- [Fission](guide/fission.md): make the fission products.
