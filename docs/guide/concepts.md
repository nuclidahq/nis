# Basic concepts

## A calculation in four parts

| Part | Object | What it is |
|---|---|---|
| Nuclear data | `DecayData`, `ReactionData`, `FissionYieldData` | half-lives, cross sections and fission yields, from a file or made by hand |
| Matrices | `decay_mat`, `reaction_mat` | the rate (1/s) from each parent to each daughter |
| Model | `BasicModel` | the atoms at the start, the time steps and the neutron spectrum |
| Results | a list of `ModelResult` | the atoms of each nuclide after each step |

The matrices do not depend on the atoms or on the times. Make them one time, then use them for many models.

## The names of the nuclides

A name is the symbol of the element, then the mass number: `H3`, `Fe56`, `U235`. An isomer has a letter at the end:

| State | Letter | Example |
|---|---|---|
| ground state | none | `Ag110` |
| first isomer | `m` | `Ag110m` |
| second isomer | `n` | `Hf178n` |

Capital letters are not important: `u235` is the same as `U235`. Do not use a hyphen in the core functions: `U-235`
is not a correct name there. The [simple API](calculations.md) accepts `U-235` too.

:::{warning}
If NIS does not know a name, `compute_steps` gives a Python warning, and does not use the atoms of that nuclide.
[`check_input`](checks.md#check-a-model) finds an incorrect name before the run.
:::

## ZAI numbers

The nuclear data uses a number for each nuclide, the ZAI: `Z × 10000 + A × 10 + I`. `I` is 0 for the ground state,
1 for the first isomer, and so on.

```python
import nispy as nis

nis.zai.get_from_name("Ag110m")     # 471101
nis.zai.get_name_from(471101)       # 'Ag110m'
nis.zai.decompose(471101)           # (47, 110, 1)
nis.zai.make(47, 110, 1)            # 471101
```

A `ModelResult` uses names. `DecayData`, `ReactionData` and `FissionYieldData` use ZAI numbers.

## Units

| Quantity | Unit |
|---|---|
| amount of a nuclide | atoms |
| time, half-life | s |
| flux of a **step** | n/**m²**/s |
| values of a **spectrum** | n/**cm²**/s in each group |
| energy | eV |
| cross section | barn |
| activity | Bq |
| decay heat | W |

:::{warning}
The flux of a step and the spectrum have different units. 1 n/cm²/s is 10⁴ n/m²/s.
:::

(the-sink)=
## The nuclides and the sink

NIS follows 4131 nuclides. `nis.data.ALL_ZAIS()` gives the list. All the other products go to the **sink**, so that
the loss of the parent is correct. For example, the products of fission go to the sink if you give no fission yields.

If the sink has atoms, they are in the results with the name `SINK`:

```python
in_sink = result.nuclides.get("SINK", 0.0)
```

The sink has no activity and no decay heat. Its atoms do not go to the next step.

## Inventories: names or vectors

A result is a dictionary from the name to the atoms. It contains only the nuclides with more than 0 atoms, so use
`get`:

```python
atoms = result.nuclides.get("Co60", 0.0)
```

The functions for the activity and the decay heat need a vector. `vector_from_inventory` makes it:

```python
core = nis.core
inventory = core.vector_from_inventory(result.nuclides)
```

The vector has the order of `nis.data.ALL_ZAIS()`, and the sink is the last item.

## Copies

`model.nuclides`, `model.steps` and `result.nuclides` give a **copy**. Set them as a whole:

```python
model.nuclides = {"Co59": 1e22, "Fe56": 1e20}      # correct
model.nuclides["Fe56"] = 1e20                      # no effect: it changes a copy
model.steps.append(core.TimeStep(60.0))            # no effect: it changes a copy
```
