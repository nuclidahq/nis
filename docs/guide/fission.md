# Fission

Fission needs **fission yields**: how many atoms of each product one fission makes. If you give no yields, the
fissile nuclide is lost at the correct rate, but its products go to [the sink](concepts.md#the-sink).

## Neutron induced fission

Give the yields (`"nfy"`) to `reaction_mat`:

```python
import nispy as nis

core = nis.core
files = nis.data.download("jeff4")
name = nis.zai.get_from_name

decay_mat = core.decay_mat_from_file(files["decay"])
reaction_data = core.reaction_data_from_file(files["reactions"])
yields = core.fission_yields_from_file(files["nfy"])

spectrum = core.Spectrum([0.02, 0.03], [1e14])                    # a thermal spectrum
reaction_mat = core.reaction_mat(reaction_data, spectrum, yields)

model = core.BasicModel()
model.nuclides = {"U235": 1e20}
model.spectrum = spectrum
model.steps = [core.TimeStep(3600.0)]
result = core.compute_steps(model, decay_mat, reaction_mat)[0]

print(f"Cs137 {result.nuclides['Cs137']:.3e}")
print(f"Xe135 {result.nuclides['Xe135']:.3e}")
```

```text
Cs137 1.222e+15
Xe135 7.028e+13
```

The yields must be **independent** yields (ENDF MF=8, MT=454). The decay data then makes the remaining part of each
decay chain.

### The energy of the neutrons

A library gives the yields at a few neutron energies:

```python
print(yields[name("U235")].energies)      # eV
```

```text
[0.0253, 400000.0, 14000000.0]
```

NIS interpolates between these energies for each group of the fission cross section, and weights the groups by their
fission rate. So a thermal spectrum uses the thermal yields, and a 14 MeV spectrum uses the 14 MeV yields.

A nuclide with no yields in the file goes to the sink.

(spontaneous-fission)=
## Spontaneous fission

Give the spontaneous fission yields (`"sfy"`) to `decay_mat`:

```python
sf_yields = core.fission_yields_from_file(files["sfy"])
decay_mat = core.decay_mat_from_file(files["decay"], sf_yields)
```

With no `sf_yields`, spontaneous fission goes to the sink.

## A fission pulse

You can also start from the products of a known number of fissions. Then you need no cross sections and no spectrum.
This example is the decay heat after 10²⁰ fissions of U-235 at the same time:

```python
energy_data = core.decay_energy_data_from_file(files["decay"])
thermal = yields[name("U235")].yields[0]            # {product ZAI: yield} at the first energy

model = core.BasicModel()
model.nuclides = {nis.zai.get_name_from(zai): 1e20 * y for zai, y in thermal.items()}
model.steps = [core.TimeStep(10.0), core.TimeStep(990.0), core.TimeStep(99000.0)]

time = 0.0
for step, result in zip(model.steps, core.compute_steps(model, decay_mat)):
    time += step.dt
    inventory = core.vector_from_inventory(result.nuclides)
    print(f"{time:8.0f} s  {core.compute_decay_heat(energy_data, inventory).total:.3e} W")
```

```text
      10 s  2.224e+06 W
    1000 s  1.468e+04 W
  100000 s  4.268e+01 W
```

![The decay heat of the U-235 fission products](../images/fission_burst_heat.png)

The script for this plot, and for the animation of the first page, is
[fission_burst.py](https://github.com/nuclidahq/nis/blob/main/examples/python/fission_burst.py).
