# Change the nuclear data

You can read the data from a file, change it, or make it by hand. Then make the matrices from it. This is useful for
a sensitivity study, or to add a nuclide.

| Data | Type | Make the matrix with |
|---|---|---|
| Decay | `DecayData`: a dictionary of `DecayNuclide`, by ZAI | `decay_mat`, `decay_energy_data` |
| Cross sections | `ReactionData`: a list of `CrossSection` | `reaction_mat` |
| Fission yields | `FissionYieldData`: a dictionary of `FissionYields`, by parent ZAI | `reaction_mat`, `decay_mat` |

A change in the data does not change a matrix that you made before. Make the matrix again after a change.

:::{tip}
For a few changes, the simple API is easier: `lib.reaction("Co59", "n,g").scale(1.05)`, then `nis.compare`. See
[Change the data, and compare](what-if.md).
:::

## Decay data

```python
import nispy as nis

core = nis.core
name = nis.zai.get_from_name
files = nis.data.download("jeff4")

decay_data = core.decay_data_from_file(files["decay"])
co60 = decay_data[name("Co60")]
print(co60.half_life, list(co60.modes))

co60.half_life = 1.6e8                          # s, changes decay_data too
co60.modes = [core.DecayMode(rtyp=1, branching_ratio=0.9),      # beta-
              core.DecayMode(rtyp=10, branching_ratio=0.1)]     # unknown, to the sink
co60.modes[0].branching_ratio = 0.95            # change one mode
print(co60.total_branching_ratio)               # NIS does not check that this is 1

decay_mat = core.decay_mat(decay_data)
energy_data = core.decay_energy_data(decay_data)
```

`rtyp` is the ENDF number of the decay type:

| `rtyp` | Decay | `rtyp` | Decay |
|---|---|---|---|
| 0 | gamma | 5 | neutron emission |
| 1 | beta- | 6 | spontaneous fission |
| 2 | beta+ and electron capture | 7 | proton emission |
| 3 | isomeric transition | 10 | unknown, to the sink |
| 4 | alpha | | |

More digits are more decays, one after the other: 1.5 is beta-, then a neutron.

### Decay data made by hand

You need no data files for a small problem:

```python
decay_data = core.DecayData()
decay_data[name("H3")] = core.DecayNuclide(
    half_life=12.32 * 365.25 * 86400,           # s
    modes=[core.DecayMode(rtyp=1, branching_ratio=1.0)],
    light_particle=5.68e3)                      # the average beta energy (eV), for the decay heat
decay_data[name("He3")] = core.DecayNuclide()   # stable
decay_mat = core.decay_mat(decay_data)
```

The full example is
[tritium_decay.py](https://github.com/nuclidahq/nis/blob/main/examples/python/tritium_decay.py). It compares the
result with the analytic solution.

## Cross sections

A `CrossSection` is for one parent and one reaction. The reaction is an ENDF MT number, for example 102 for (n,γ).
See [the list of reactions](../method.md#the-reactions).

```python
reaction_data = core.reaction_data_from_file(files["reactions"])
fe56 = name("Fe56")

for xs in reaction_data.find(fe56, 102):              # change (n,g)
    xs.values = 1.1 * xs.values

reaction_data.remove_reactions(fe56, 103)             # remove (n,p)

reaction_data.append(core.CrossSection(               # add (n,a)
    fe56, 107, energies=[1e6, 2e7], values=[0.05, 0.05]))

spectrum = core.Spectrum([1e-5, 1e6, 2e7], [1.0, 1.0])
reaction_mat = core.reaction_mat(reaction_data, spectrum)
```

`energies` are the group bounds in eV. `values` are in barns. The two lists have the same length: `values[g]` is for
the group from `energies[g]` to `energies[g+1]`, and the last value is not used.

If you `append` a reaction that the data has already, NIS adds the two rates. Remove the old one first.

## Fission yields

```python
yields = core.fission_yields_from_file(files["nfy"])
u235 = name("U235")
yields[u235] = core.FissionYields(
    u235,
    energies=[0.0253],                                      # eV
    yields=[{name("Ba140"): 0.06, name("Sr94"): 0.06}])     # one dictionary for each energy
reaction_mat = core.reaction_mat(reaction_data, spectrum, yields)
```

## What is a copy, and what is not

| Not a copy: a change to it changes the data | A copy: set it as a whole |
|---|---|
| `decay_data[zai]` | `xs.energies`, `xs.values` |
| `nuclide.modes` | `fission_yields.energies`, `fission_yields.yields` |
| `reaction_data[i]`, `reaction_data.find(...)` | |
| `yields[zai]` | |

```python
xs = reaction_data[0]
xs.values = 2.0 * xs.values      # correct
xs.values[0] = 5.0               # no effect: it changes a copy
```

- Each read of `xs.values` makes a new copy. In a loop, read it one time into a variable.
- Do not keep an item of `reaction_data` after you add or remove items. Get it again with `find`.
