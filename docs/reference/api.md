# nispy: the simple API

The classes and functions at the top of the package. See [Calculations in a few lines](../guide/calculations.md),
[Nuclear data in Python](../guide/library.md) and [Change the data, and compare](../guide/what-if.md) for examples.

:::{py:module} nispy
:::

In the signatures:

- a *time* is seconds, or a text with a unit: `"30 s"`, `"5 min"`, `"8 h"`, `"2.7 d"`, `"1 w"`, `"10 y"`. The units
  are not case sensitive (`"1 H"` is `"1 h"`), and a number as a text (`"3600"`) is seconds.
- a *mass* is grams, or a text with a unit: `"1 ug"`, `"100 mg"`, `"10 g"`, `"1 kg"`, `"1 t"`.
- a *nuclide* is a name such as `"Co60"`, `"co-60"` or `"Ag110m"`.
- a *spectrum* is a name such as `"thermal"`, `"fission"`, `"dt"`, `"14 MeV"`, a tuple `(bounds, values)`, or a
  {py:class}`nispy.core.Spectrum`. See {py:func}`spectrum`.
- a *library* is a library name such as `"jeff4"`, or a {py:class}`Library`.

## Calculations

::::{py:function} irradiate(material: Material, spectrum=None, flux: float = None, time=None, cooling=(), *, library="jeff4", schedule: Schedule = None) -> Result
Irradiate a material, then let it cool. Give `spectrum`, `flux` and `time` for one irradiation, or a `schedule`.

:param material: the material at the start.
:param spectrum: the neutron spectrum. With a `schedule`, it is used for the steps that have no spectrum.
:param flux: the neutron flux in n/cm²/s.
:param time: the irradiation time, above 0.
:param cooling: the cooling times, from the end of the irradiation: a list, or one time.
:param library: the nuclear data.
:param schedule: the steps, in place of `flux`, `time` and `cooling`.
:raises ValueError: if a value is missing or not correct (a flux or a time of 0 or less), or if `flux`, `time`
  or `cooling` are given with a `schedule`.
:raises TypeError: if `material` is not a {py:class}`Material`.
::::

::::{py:function} decay(material: Material, times, *, library="jeff4") -> Result
Let a material decay, with no irradiation. It needs only the decay data.

:param material: the material at the start.
:param times: the times, from the start: a list, or one time.
:param library: the nuclear data.
::::

::::{py:function} compare(material: Material, libraries, **kwargs) -> Comparison
Do the same calculation with each library.

:param material: the material at the start.
:param libraries: a dictionary of names and libraries, or a list of libraries (the names are their titles). Two or more.
:param kwargs: the arguments of {py:func}`irradiate`, with no `library` (that is an error).
:raises ValueError: if there are fewer than 2 libraries, or if two libraries in a list have the same title.
::::

::::{py:function} sensitivity(material: Material, by: str = "heat", nuclides=None, spectrum=None, flux: float = None, time=None, cooling=None, *, library="jeff4", schedule: Schedule = None) -> Sensitivity
The sensitivity of one result to all the inputs, by the adjoint method. It does one forward and one backward
calculation for all the cross sections, half-lives, start atoms, groups of the spectrum, the flux and the times
together. It takes about as long as 30 irradiations, but a finite difference needs 2 irradiations for each input. The result is in % per %: +0.5 means that 1 % more of the input gives
0.5 % more of the result.

:param material: the material at the start.
:param by: the result: `"activity"` (Bq), `"heat"` (W) or `"atoms"`.
:param nuclides: only these nuclides in the result, for example `"Co60"` or `["Co60", "Co58"]`. `None` is all the
  nuclides. Necessary for `by="atoms"`.
:param cooling: one time after the end of the irradiation: the time of the result. `None` is the end of the
  irradiation.
:param schedule: the steps, in place of `flux`, `time` and `cooling`. All the irradiation steps must have the same
  spectrum. The result is at the end of the schedule.
:raises ValueError: if the result is 0, if `by="atoms"` has no `nuclides`, if `cooling` has more than one time, or
  if the steps have different spectra.

The other parameters are those of {py:func}`irradiate`. The sensitivities are for small changes (the first order).
For a large change, do the calculation again with a changed {py:class}`Library`.
::::

::::{py:function} spectrum(kind, values=None) -> nispy.core.Spectrum
Make a neutron spectrum. Only the shape is used: the flux of a step gives the size.

| `kind` | Spectrum |
|---|---|
| `"thermal"`, `"maxwellian"` | a Maxwellian, kT = 0.0253 eV: 600 groups from 1e-5 eV to 20 MeV |
| `"fission"`, `"watt"` | the Watt spectrum of U-235 (a = 0.988 MeV, b = 2.249 /MeV): 600 groups |
| `"dt"`, `"fusion"` | 14.1 MeV, one group |
| `"dd"` | 2.45 MeV, one group |
| `"14 MeV"`, `"500 keV"`, `"0.0253 eV"`, or a number (eV) | one group, ±0.5 % around the energy |
| `bounds`, with `values` | the group bounds (eV, one more than the values), and the value of each group |

:raises ValueError: if the text is not a spectrum, or if the bounds do not go up, or a value is below 0.
::::

## Materials and schedules

::::{py:class} Material(composition=None, mass=None, *, fractions="mass", atoms: dict = None, name: str = None)
A material: the atoms of each nuclide. Give a composition and a mass, or the atoms.

:param composition: an element (`"W"`), a nuclide (`"W184"`), or a dictionary of elements and nuclides with their
  fractions. An element has its natural isotopes. The fractions are normalised.
:param mass: the mass of the material.
:param fractions: `"mass"` or `"atom"`: the kind of the fractions.
:param atoms: the atoms of each nuclide, in place of a composition and a mass.
:param name: the name in the results. The default is the composition, as NIS writes it (`"fe"` gives `"Fe"`).
:raises ValueError: if a value is not correct, if there are no atoms, or if an element has no natural isotopes
  (then give a nuclide, for example `"Tc99"`).

:::{py:attribute} atoms
:type: dict[str, float]

The atoms of each nuclide, by name.
:::

:::{py:attribute} mass
:type: float

The mass in grams.
:::

:::{py:attribute} name
:type: str
:::
::::

::::{py:class} Schedule()
The steps of an irradiation, in order. Each method adds a step and returns the schedule, so you can chain them.

:::{py:method} irradiate(time, flux: float, spectrum=None, label: str = None) -> Schedule
Add an irradiation step: `time` is the length of the step. The flux is in n/cm²/s. With no spectrum, the step uses
the spectrum of {py:func}`~nispy.irradiate`. The default label is `"irradiate 1 d"`.
:::

:::{py:method} cool(time, label: str = None) -> Schedule
Add a cooling step, with no neutrons: `time` is the length of the step, so `cool("1 d").cool("1 d")` is 2 days of
cooling. The default label is `"cool 1 d"`.
:::

Each result has its own label. If a label is there already, the next one gets `(2)`, then `(3)`: `"cool 1 d (2)"`.

:::{py:attribute} steps
:type: list

The steps: `Step(duration, flux, spectrum, label)`, with the duration in s and the flux in n/cm²/s.
:::
::::

## Results

::::{py:class} Result
The results of a calculation: one {py:class}`Snapshot` for each time. `print(result)` gives a table.
`len(result)`, `result[i]` (by index) and `for snapshot in result` work as for a list.

A result keeps the decay data of its calculation: if you change the library after the calculation, the result does
not change.

:::{py:attribute} labels
:type: list[str]

The label of each time, for example `"end of irradiation"` or `"1 d"`.
:::

:::{py:attribute} times
:type: numpy.ndarray

The time from the start (s) of each snapshot.
:::

:::{py:attribute} activity
:type: numpy.ndarray

The total activity (Bq) at each time.
:::

:::{py:attribute} heat
:type: numpy.ndarray

The total decay heat (W) at each time.
:::

:::{py:method} at(when) -> Snapshot
One snapshot: by its label (`"end of irradiation"`, `"1 d"`), or by a time (`"24 h"`, or `86400` seconds). A time is
the cooling time, else the time from the start. A number is seconds, not an index: use `result[i]` for an index.

:raises KeyError: if there is no such snapshot.
:::

:::{py:method} of(nuclide, by: str = "activity") -> numpy.ndarray
The value of one nuclide at each time: `result.of("Co60")`. 0 where there is none.
:::

:::{py:method} top(n: int = 10, by: str = "activity", at=None) -> Table
The `n` main nuclides at one time (see {py:meth}`at`), at the last time if `at` is `None`. `by` is `"activity"`,
`"heat"` or `"atoms"`.
:::

:::{py:method} to_pandas(by: str = "activity") -> pandas.DataFrame
A table with one row for each nuclide and one column for each time. It needs `pandas`.
:::

:::{py:method} plot(axes=None)
Plot the activity and the decay heat. It needs `matplotlib`. Returns the two axes.
:::
::::

::::{py:class} Snapshot
The material at one time.

:::{py:attribute} label
:type: str
:::

:::{py:attribute} time
:type: float

The time from the start (s).
:::

:::{py:attribute} cooling
:type: float | None

The time from the end of the last irradiation (s), or from the start if there was no irradiation, for example in
{py:func}`decay`. `None` during an irradiation.
:::

:::{py:attribute} atoms
:type: dict[str, float]

The atoms of each nuclide.
:::

:::{py:attribute} sink
:type: float

The atoms that went to the sink from the start: the products that NIS does not follow.
:::

:::{py:attribute} activity
:type: float

The total activity (Bq).
:::

:::{py:attribute} heat
:type: float

The total decay heat (W).
:::

:::{py:method} by_nuclide(by: str = "activity") -> dict[str, float]
The value of each nuclide, largest first. `by` is `"activity"` (Bq), `"heat"` (W) or `"atoms"`. Only the nuclides
above 0 are in it.
:::

:::{py:method} of(nuclide, by: str = "activity") -> float
The value of one nuclide: 0 if there is none.
:::

:::{py:method} top(n: int = 10, by: str = "activity") -> Table
The `n` main nuclides, as a table.
:::
::::

::::{py:class} Table
A list of rows `Row(nuclide, value, fraction, half_life)`, largest first. `print(table)` gives a table.
::::

::::{py:class} ComparisonTable
A list of rows `ComparisonRow(nuclide, values, ratios)`. `values` is a dictionary: the value of each library, or `None`
if the library does not make the nuclide. `ratios` is a dictionary: for each library after the first, the ratio to the
first library, or `None`. `print(table)` gives a table.
::::

::::{py:class} Comparison
The results of {py:func}`compare`. `print(comparison)` gives the activity and the heat of each library at each time,
with the ratio to the first library.

:::{py:method} __getitem__(name) -> Result
The result of one library. `len(comparison)`, `name in comparison`, `for name in comparison` and
`comparison.items()` work as for a dictionary.
:::

:::{py:attribute} names
:type: list[str]

The names of the libraries. The first one is the base of the ratios.
:::

:::{py:method} top(n: int = 10, by: str = "activity", at=None) -> ComparisonTable
The main nuclides at one time (the last time if `at` is `None`), with the value of each library and the ratios.
:::

:::{py:method} plot(by: str = "activity", axes=None)
Plot the values of each library, and the ratio to the first. `by` is `"activity"` or `"heat"`. It needs
`matplotlib`. Returns the two axes.
:::
::::

::::{py:class} Sensitivity
The result of {py:func}`sensitivity`. All the values are in % per %. `print(sensitivity)` gives the main values.

:::{py:attribute} value
:type: float

The result J, in `units`. It is the same as the result of {py:func}`irradiate`.
:::

:::{py:attribute} units
:type: str

`"Bq"`, `"W"` or `"atoms"`.
:::

:::{py:attribute} flux
:type: float

All the irradiation fluxes 1 % higher, with the same spectrum shape.
:::

:::{py:attribute} irradiation_time
:type: float

All the irradiation steps 1 % longer.
:::

:::{py:attribute} cooling_time
:type: float

All the cooling steps 1 % longer. It is 0 if there is no cooling.
:::

:::{py:method} reactions(n: int = 10) -> SensitivityTable
The n cross sections with the largest sensitivity: all the values of one cross section 1 % higher. This is the same
change as `library.reaction(nuclide, reaction, state).scale(1.01)`. A cross section that the data splits by final
state has one row for each state, for example `"Co59(n,g) state 1"`. A row of (n,x) (MT=5) is all its products.
:::

:::{py:method} half_lives(n: int = 10) -> SensitivityTable
The n nuclides whose half-life changes the result most: one half-life 1 % longer.
:::

:::{py:method} atoms(n: int = 10) -> SensitivityTable
The nuclides of the material: their atoms at the start 1 % higher. The result is linear in the atoms, so the sum of
all the rows is 1.
:::

:::{py:method} spectrum() -> tuple
`(bounds, values)`: the group bounds in eV, and for each group the % change of the result when the flux of the group
is 1 % of the total flux higher. Use it to find the energies that make the result.
:::

:::{py:method} cross_section(nuclide, reaction, state: int = None, product=None) -> tuple
`(energies, values)`: the sensitivity to the value of each group of one cross section, on the energies of the data.
The sum of the values is the row of {py:meth}`reactions`. `state` is the final state of a cross section that the
data splits by state. `product` is for (n,x) (MT=5), which has one cross section for each product: a name or a
ZAI, for example `cross_section("W182", "n,x", product="H3")`.

:raises ValueError: if the library does not have the cross section, or if (n,x) has more than one product and
  `product` is not given.
:::
::::

::::{py:class} SensitivityTable
A list of rows `SensitivityRow(name, sensitivity)`, largest first (by size). `dict(table)` gives the values by name.
`print(table)` gives a table.
::::

## Nuclear data

::::{py:class} Library(name: str = None, *, decay=None, reactions=None, yields=None, sf_yields=None, title: str = None)
The nuclear data for a calculation. Each part is a library name or a file. With a `name`, each part that the library
has comes from it. Give `False` to leave a part out.

:param name: a library name: `"jeff4"`, `"jeff311"`, `"endfbvii1"`, `"endfbviii0"` or `"endfbviii1"`.
:param decay: the decay data.
:param reactions: the cross sections.
:param yields: the neutron fission yields.
:param sf_yields: the spontaneous fission yields.
:param title: the name in the results.
:raises ValueError: if a library or a part does not exist.

:::{py:attribute} title
:type: str
:::

:::{py:method} nuclide(nuclide) -> Nuclide
The decay data of a nuclide.
:::

:::{py:method} decay_chain(nuclide, min_branching: float = 0.0, max_depth: int = 50) -> DecayChain
All the daughters of a nuclide. Leave out the branches below `min_branching` (0 to 1).
:::

:::{py:method} reactions(nuclide) -> list[Reaction]
All the neutron reactions of a nuclide.
:::

:::{py:method} reaction(nuclide, reaction, state: int = None) -> Reaction
One reaction: a name such as `"n,g"`, `"n,2n"`, `"n,p"`, or an MT number. With a `state` (0 ground state, 1 first
isomer), only the part to that final state. For (n,x) (MT 5), which has more than one product, the state is the final
state of each product.

:raises ValueError: if the nuclide does not have the reaction. The message gives the reactions that it has.
:::

:::{py:method} add_reaction(nuclide, reaction, energies, values, state: int = None) -> Reaction
Add a reaction that is not in the data. `energies` are the group bounds (eV), one more than the `values` (b).

:raises ValueError: if the reaction is in the data.
:::

:::{py:method} copy(title: str = None) -> Library
A copy with the same changes. A change of the copy does not change this library.
:::

:::{py:method} edit(part: str, change) -> Library
Change the core data of a part with a function `change(data)`. `part` is `"decay"`, `"reactions"`, `"yields"` or
`"sf_yields"`.
:::

:::{py:method} core_data(part: str)
The core data of a part, to read: `core.DecayData`, `core.ReactionData` or `core.FissionYieldData`. Do not change it:
use `edit()`, so that only this library changes.
:::

:::{py:method} decay_mat()
The core decay matrix, with the spontaneous fission yields if the library has them.
:::

:::{py:method} reaction_mat(spectrum)
The core reaction matrix for a spectrum, with the fission yields if the library has them.
:::

:::{py:method} energy_data()
The core decay energy data.
:::

:::{py:method} path(part: str) -> pathlib.Path
The file of a part, downloaded if necessary.
:::
::::

::::{py:class} Nuclide
The decay data of a nuclide in a library. Get it with {py:meth}`Library.nuclide`. Two `Nuclide` objects are equal if they are the same
nuclide of the same library.

:::{py:attribute} half_life
:type: float

The half-life (s): `inf` if stable. Set it (a time) to change the library.

:raises ValueError: (when set) if the time is 0 or not finite.

A nuclide with no decay modes, such as a stable nuclide, decays to the sink if you give it a half-life. NIS gives a
warning.
:::

:::{py:attribute} decay_constant
:type: float

The decay constant (1/s).
:::

:::{py:attribute} stable
:type: bool
:::

:::{py:attribute} in_data
:type: bool

`False` if the decay data does not have the nuclide.
:::

:::{py:attribute} modes
:type: list

The decay branches: `DecayBranch(mode, daughter, branching)`. The daughter of spontaneous fission is `"SINK"`, the
same as the products of a {py:class}`Reaction`.
:::

:::{py:attribute} energies
:type: dict[str, float]

The mean decay energies (eV): `"light"`, `"electromagnetic"` and `"heavy"`.
:::

:::{py:method} decay_chain(min_branching: float = 0.0, max_depth: int = 50) -> DecayChain
:::

:::{py:method} reactions() -> list[Reaction]
:::
::::

::::{py:class} DecayChain
A decay chain. `print(chain)` gives a tree. `len(chain)`, `"Ra226" in chain` and `for name in chain` work.

:::{py:attribute} nuclides
:type: list[str]

All the nuclides, the parent first.
:::

:::{py:attribute} links
:type: list

The decays: `DecayLink(parent, daughter, mode, branching)`.
:::

:::{py:method} daughters(nuclide) -> list
The links from one nuclide.
:::
::::

::::{py:class} Reaction
A neutron reaction of a nuclide in a library, as NIS uses it. The values are in barns, the energies in eV. Two
`Reaction` objects are equal if they are the same reaction (and state) of the same nuclide of the same library.

:::{py:attribute} name
:type: str

For example `"Fe56(n,p)"`.
:::

:::{py:attribute} zai
:type: int

The ZAI of the target.
:::

:::{py:attribute} mt
:type: int

The ENDF MT number.
:::

:::{py:attribute} states
:type: list[int]

The final states of the product.
:::

:::{py:attribute} products
:type: list[str]

The product of each final state, in the order of {py:attr}`states`: `"SINK"` if NIS does not follow it. For (n,x)
(MT 5), all the products.
:::

:::{py:attribute} energies
:type: numpy.ndarray

The group bounds (eV): one more than the values.
:::

:::{py:attribute} values
:type: numpy.ndarray

The cross section of each group (b): `values[g]` is for the group from `energies[g]` to `energies[g + 1]`. Set it,
with one value for each group, to change the library.

:raises ValueError: (when set) if the number of values is not the number of groups, or if a value is below 0.
:::

:::{py:method} at(energy) -> float
The cross section (b) at one energy: a number in eV, or a text such as `"14 MeV"` or `"0.0253 eV"`.
:::

:::{py:method} average(spectrum) -> float
The mean cross section (b) in a spectrum.
:::

:::{py:method} branching(spectrum) -> dict[str, float]
The fraction of each product in a spectrum.
:::

:::{py:method} scale(factor: float) -> Reaction
Multiply the cross section by a factor. With no state, the total and the cross sections of the states.

:raises ValueError: if the factor is below 0.
:::

:::{py:method} remove() -> None
Remove the reaction from the library.
:::

:::{py:method} plot(ax=None, **kwargs)
Plot the cross section on log axes: the total, and each final state. It needs `matplotlib`. Returns the axes.
:::
::::
