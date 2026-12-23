# Irradiation and cooling

An irradiation needs three things more than a decay calculation: the cross sections, a neutron spectrum, and a flux for
each step.

```python
import nispy as nis

core = nis.core
files = nis.data.download("jeff4", parts=["decay", "reactions"])
decay_data = core.decay_data_from_file(files["decay"])
decay_mat = core.decay_mat(decay_data)
reaction_data = core.reaction_data_from_file(files["reactions"])
```

## The spectrum

A `Spectrum` has the bounds of the energy groups in eV, from low to high, and one value for each group. So there is one
more bound than values.

```python
spectrum = core.Spectrum([1e-5, 0.5, 1e5, 2e7],      # 4 bounds (eV)
                         [3e13, 1e13, 2e13])         # 3 groups (n/cm²/s)
```

Each value is the flux **in the group**. It is not the flux per eV.

You can use any group structure. NIS changes the spectrum to the groups of the cross sections: it assumes that the
flux in a group is constant in lethargy. Use small groups where the cross sections change quickly.

A `Spectrum` with an incorrect number of values gives a `ValueError`.

## The reaction matrix

```python
reaction_mat = core.reaction_mat(reaction_data, spectrum)
```

The matrix has the rate of each reaction (1/s) for this spectrum. For a different flux of a step, you do not make it
again.

:::{warning}
Make the matrix again each time that you change the spectrum, also if only its total changes. `compute_steps` uses the
total of `model.spectrum` to scale the matrix. If the matrix is from a different spectrum, the result is incorrect, and
there is no error.
:::

## The steps

A `TimeStep` has a length in seconds and a flux in **n/m²/s**:

| Step | Meaning |
|---|---|
| `TimeStep(3600.0, 1e17)` | 1 hour, the spectrum is scaled to a total of 10¹⁷ n/m²/s |
| `TimeStep(3600.0, 0.0)` | 1 hour of cooling, decay only |
| `TimeStep(3600.0)` | 1 hour with the spectrum as you gave it |

If a step has a flux, the spectrum gives only the shape, and its total is not important.

```python
model = core.BasicModel()
model.nuclides = {"Co59": 1e20}
model.spectrum = spectrum                       # the same spectrum as for reaction_mat
model.steps = [core.TimeStep(3600.0, 1e17),     # 1 hour of irradiation
               core.TimeStep(86400.0, 0.0),     # 1 day of cooling
               core.TimeStep(3600.0)]           # 1 hour, 6e13 n/cm²/s

results = core.compute_steps(model, decay_mat, reaction_mat)
print([f"{r.nuclides['Co60']:.4e}" for r in results])
```

```text
['6.2290e+14', '6.2268e+14', '4.3600e+15']
```

Each step starts from the result of the step before. `results[i]` is the inventory at the end of `model.steps[i]`.

:::{note}
Give `reaction_mat` to `compute_steps`. If you do not, all the steps are decay only, also the steps with a flux.
:::

## The activity and the decay heat

```python
energy_data = core.decay_energy_data(decay_data)
inventory = core.vector_from_inventory(results[-1].nuclides)

activity = core.compute_activity(energy_data, inventory)       # Bq
heat = core.compute_decay_heat(energy_data, inventory)         # W
print(heat.total, heat.light_particle, heat.electromagnetic, heat.heavy_particle)
```

The decay heat has three parts:

| Part | Radiation |
|---|---|
| `light_particle` | beta particles, electrons and positrons |
| `electromagnetic` | gamma rays and X-rays |
| `heavy_particle` | alpha particles, protons, neutrons, fission fragments and recoil |

The energy of the neutrinos is not included.

To find the nuclides that give the most activity:

```python
import numpy as np

activities = core.compute_activities(energy_data, inventory)     # Bq, one for each nuclide
zais = nis.data.ALL_ZAIS()
for i in np.argsort(activities)[::-1][:3]:
    print(nis.zai.get_name_from(zais[i]), f"{activities[i]:.3e} Bq")
```

```text
Co60 1.817e+07 Bq
Mn56 1.822e+06 Bq
Co61 5.071e+05 Bq
```

## A spectrum that changes

A model has one spectrum. If the shape changes, for example when a sample moves, use one model for each spectrum. Start
the second model from the last result of the first:

```python
fast = core.Spectrum([1e5, 2e7], [1.0])

second = core.BasicModel()
second.nuclides = results[-1].nuclides
second.spectrum = fast
second.steps = [core.TimeStep(3600.0, 1e17)]
more = core.compute_steps(second, decay_mat, core.reaction_mat(reaction_data, fast))
```

## The production of isomers

If the library has the data, NIS divides a reaction between the ground state and the isomers of the product. For
example, Ag-109 (n,γ) makes Ag-110 and Ag-110m. If the library does not have the data, all the product is in the ground
state. See [Method and limits](../method.md#limits).
