# nispy.core

:::{py:module} nispy.core
:::

## The model

::::{py:class} BasicModel()
The problem to solve. Set each attribute as a whole: `nuclides` and `steps` give a copy when you read them.

:::{py:attribute} nuclides
:type: dict[str, float]

The atoms of each nuclide at the start, by name.
:::

:::{py:attribute} steps
:type: list[TimeStep]

The time steps, in order.
:::

:::{py:attribute} spectrum
:type: Spectrum | None

The neutron spectrum, or `None`. {py:func}`compute_steps` uses only its total. The reaction rates come from `reaction_mat`, so make
`reaction_mat` from the same spectrum.
:::

:::{py:attribute} dt
:type: float

The length of the step (s) for {py:func}`compute_inventory`. {py:func}`compute_steps` uses it only if `steps` is empty.
:::
::::

::::{py:class} TimeStep(dt: float, flux: float | None = None)
One irradiation or cooling step.

:::{py:attribute} dt
:type: float

The length of the step (s).
:::

:::{py:attribute} flux
:type: float | None

The total flux (n/m²/s). 0 is cooling. `None` uses the spectrum as it is given.
:::
::::

::::{py:class} Spectrum(x: list[float], y: list[float])
A neutron spectrum in energy groups. It must have one more bound than values, else it raises a `ValueError`.

:::{py:attribute} x
:type: list[float]

The bounds of the groups (eV), from low to high. Read only.
:::

:::{py:attribute} y
:type: list[float]

The flux in each group (n/cm²/s). Read only.
:::
::::

## Solve

::::{py:function} compute_steps(model: BasicModel, decay_mat, reaction_mat=None, spectrum_total=None, solver=None, on_failure=None) -> list[ModelResult]
Solve each step of the model, each from the result of the step before. There is one result for each step.

The matrix of a step is `decay_mat + reaction_mat * flux_scale(step, spectrum_total)`.

:param model: the model.
:param decay_mat: the matrix from {py:func}`decay_mat`.
:param reaction_mat: the matrix from {py:func}`reaction_mat`. `None` is decay only.
:param spectrum_total: the total of the spectrum of `reaction_mat` (n/cm²/s). `None` is the total of `model.spectrum`.
:param solver: a function `solver(matrix, n0, dt)` that gives the vector of atoms after `dt` seconds. In the matrix, the row is the
  parent and the column is the daughter. It has only the nuclides that can get atoms. `None` is {py:func}`solver_cram48`.
:param on_failure: a function that gets a {py:class}`StepFailure` and gives a {py:class}`FailureAction`.
  See [When a step fails](../guide/checks.md#when-a-step-fails).
:raises ValueError: if a step has a flux, but there is no spectrum, or if the matrices have different sizes.

A nuclide name that NIS does not know gives a `UserWarning`, and its atoms are not used. Two names of the same nuclide
(e.g. `Co59` and `co59`) give a `UserWarning` too, and the atoms of only one of them are used.
::::

::::{py:function} compute_inventory(model: BasicModel, matrix, solver) -> ModelResult
Solve one step of length `model.dt`, with the matrix that you give. It ignores `model.steps` and `model.spectrum`.
All three arguments are positional and necessary: use {py:func}`solver_cram48` as the solver.
::::

:::{py:function} solver_cram48(matrix, n0, dt: float)
The CRAM48 solver: the vector of atoms after `dt` seconds, from the vector `n0`. See [The solver](../method.md#the-solver).
:::

:::{py:function} solve_reachable(matrix, n0, dt: float, solver)
Solve only for the nuclides that can get atoms from `n0`. All the others stay at 0. This is faster than the solver alone.
:::

:::{py:function} reachable_indices(matrix, n0) -> list[int]
The indices of the nuclides that can get atoms from `n0`.
:::

:::{py:function} time_steps(model: BasicModel) -> list[TimeStep]
The steps of the model. A model with no steps has one step of `model.dt`.
:::

:::{py:function} flux_scale(step: TimeStep, spectrum_total: float) -> float
The factor for the reaction matrix in a step: `step.flux * 1e-4 / spectrum_total`. It is 0 for cooling, and 1 for a step
with no flux.
:::

## The results

::::{py:class} ModelResult()
The inventory at the end of a step.

:::{py:attribute} nuclides
:type: dict[str, float]

The atoms of each nuclide by name, only those above 0. The name of [the sink](../guide/concepts.md#the-sink) is `"SINK"`.
:::
::::

:::{py:function} filter_nuclides(result: ModelResult, threshold: float) -> ModelResult
The result with only the nuclides that have at least `threshold` atoms.
:::

:::{py:function} vector_from_inventory(nuclides: dict[str, float])
The vector of atoms, in the order of {py:func}`nispy.data.ALL_ZAIS`. It ignores the names that NIS does not know, with no warning.
:::

:::{py:function} compute_activity(energy_data: DecayEnergyData, inventory) -> float
The total activity (Bq) of a vector of atoms.
:::

:::{py:function} compute_activities(energy_data: DecayEnergyData, inventory)
The activity (Bq) of each nuclide, as a vector.
:::

:::{py:function} compute_decay_heat(energy_data: DecayEnergyData, inventory) -> DecayHeat
The decay heat (W) of a vector of atoms.
:::

::::{py:class} DecayHeat()
The decay heat (W), without the neutrinos.

:::{py:attribute} total
:type: float

The sum of the three parts. Read only.
:::

:::{py:attribute} light_particle
:type: float

Beta particles, electrons and positrons.
:::

:::{py:attribute} electromagnetic
:type: float

Gamma rays and X-rays.
:::

:::{py:attribute} heavy_particle
:type: float

Alpha particles, protons, neutrons, fission fragments and recoil.
:::
::::

## Decay data

:::{py:function} decay_data_from_file(filename: str) -> DecayData
Read all the nuclides of an ENDF decay file (MF=8, MT=457).
:::

:::{py:function} decay_mat(decay_data: DecayData, sf_yields: FissionYieldData | None = None)
The decay matrix (1/s). With `sf_yields`, spontaneous fission makes the fission products. Without them, it goes to the
sink.
:::

:::{py:function} decay_mat_from_file(filename: str, sf_yields: FissionYieldData | None = None)
{py:func}`decay_data_from_file` and {py:func}`decay_mat` in one call.
:::

:::{py:function} decay_energy_data(decay_data: DecayData) -> DecayEnergyData
The decay constants and the decay energies, for the activity and the decay heat.
:::

:::{py:function} decay_energy_data_from_file(filename: str) -> DecayEnergyData
{py:func}`decay_data_from_file` and {py:func}`decay_energy_data` in one call.
:::

:::{py:class} DecayData()
A dictionary of {py:class}`DecayNuclide` by ZAI. `decay_data[zai]` is not a copy: a change to it changes the data.
:::

::::{py:class} DecayNuclide(half_life: float, modes: list[DecayMode] = [], light_particle: float = 0.0, electromagnetic: float = 0.0, heavy_particle: float = 0.0)
The decay data of one nuclide. `DecayNuclide()` is a stable nuclide.

:::{py:attribute} half_life
:type: float

The half-life (s). Infinity or 0 is stable.
:::

:::{py:attribute} modes
:type: list[DecayMode]

The decay modes. This is not a copy.
:::

:::{py:attribute} light_particle
:type: float

The average energy of beta particles and electrons for one decay (eV).
:::

:::{py:attribute} electromagnetic
:type: float

The average energy of gamma rays and X-rays for one decay (eV).
:::

:::{py:attribute} heavy_particle
:type: float

The average energy of alpha particles and other heavy particles for one decay (eV).
:::

:::{py:attribute} decay_constant
:type: float

The decay constant (1/s), 0 for a stable nuclide. If you set it, the half-life changes.
:::

:::{py:attribute} is_stable
:type: bool

True if the nuclide does not decay. Read only.
:::

:::{py:attribute} total_branching_ratio
:type: float

The sum of the branching ratios, 1 for good data. Read only.
:::
::::

::::{py:class} DecayMode(rtyp: float, branching_ratio: float, final_state: int = 0)
One decay mode of a nuclide.

:::{py:attribute} rtyp
:type: float

The ENDF number of the decay type. See [the table](../guide/change-data.md#decay-data).
:::

:::{py:attribute} branching_ratio
:type: float

The fraction of the decays that use this mode.
:::

:::{py:attribute} final_state
:type: int

The isomeric state of the daughter.
:::
::::

::::{py:class} DecayEnergyData()
The data for the activity and the decay heat. Each attribute is a vector, in the order of
{py:func}`nispy.data.ALL_ZAIS`, and is 0 for a stable nuclide.

:::{py:attribute} decay_constants

The decay constants (1/s).
:::

:::{py:attribute} light_particle

The average energy for one decay (eV), as in {py:class}`DecayNuclide`.
:::

:::{py:attribute} electromagnetic

The average energy for one decay (eV), as in {py:class}`DecayNuclide`.
:::

:::{py:attribute} heavy_particle

The average energy for one decay (eV), as in {py:class}`DecayNuclide`.
:::
::::

:::{py:function} decay_products(parent_zai: int, rtyp: float, final_state: int = 0) -> tuple[int, list[int]]
The products of a decay: the ZAI of the daughter, and a list of the ZAI of the emitted particles. A daughter of -1 is the
sink.
:::

:::{py:function} expand_rtypes(rtyp: float) -> list[int]
The decays of an `rtyp`, one after the other: 1.5 gives `[1, 5]`.
:::

## Cross sections

:::{py:function} reaction_data_from_file(filename: str) -> ReactionData
Read the cross sections of an ENDF file or of a cache. The function finds the type of the file.
:::

:::{py:function} reaction_mat(reaction_data: ReactionData, spectrum: Spectrum, fission_yields: FissionYieldData | None = None)
The reaction matrix (1/s) for a spectrum. With `fission_yields`, fission makes the fission products. Without them, it goes to
the sink.
:::

:::{py:function} reaction_mat_from_file(filename: str, spectrum: Spectrum, fission_yields: FissionYieldData | None = None)
{py:func}`reaction_data_from_file` and {py:func}`reaction_mat` in one call.
:::

:::{py:function} write_reaction_cache(reaction_data: ReactionData, filename: str) -> None
Write the cross sections to a binary cache. {py:func}`reaction_data_from_file` reads it much faster than the ENDF file.
:::

:::{py:function} is_reaction_cache(filename: str) -> bool
True if the file is a cache.
:::

::::{py:class} ReactionData()
A list of {py:class}`CrossSection`. `reaction_data[i]` is not a copy: a change to it changes the data.

:::{py:method} find(parent_zai: int, mt_number: int | None = None) -> list[CrossSection]
The cross sections of a parent, or of one reaction of the parent. They are not copies.
:::

:::{py:method} remove_reactions(parent_zai: int, mt_number: int | None = None) -> int
Remove the cross sections of a parent, or of one reaction of the parent. Returns how many are removed.
:::
::::

::::{py:class} CrossSection(parent_zai: int, mt_number: int, energies: list[float], values: list[float], final_state: int = ALL_STATES, product_za: int = 0)
The cross section of one reaction of one parent, in energy groups.

:::{py:attribute} parent_zai
:type: int

The ZAI of the target.
:::

:::{py:attribute} mt_number
:type: int

The ENDF number of the reaction. See [the reactions](../method.md#the-reactions).
:::

:::{py:attribute} energies

The bounds of the groups (eV), as a NumPy array. This is a copy: set it as a whole.
:::

:::{py:attribute} values

The cross section (barn) from `energies[g]` to `energies[g+1]`, as a NumPy array. This is a copy: set it as a whole. It has the
same length as `energies`, and the last value is not used.
:::

:::{py:attribute} final_state
:type: int

The isomeric state of the product, or {py:data}`ALL_STATES` for the total of the reaction.
:::

:::{py:attribute} product_za
:type: int

Only for MT 5: the product, as `Z × 1000 + A`.
:::
::::

:::{py:function} reaction_products(parent_zai: int, mt_number: int, final_state: int = 0) -> tuple[int, list[int]]
The products of a reaction: the ZAI of the residual nuclide, and a list of the ZAI of the emitted charged particles. A
residual of -1 is the sink.
:::

:::{py:function} is_reaction_mt(mt_number: int) -> bool
True if NIS uses the total of this reaction. MT 4 and MT 5 give False: NIS uses them only for each product.
:::

:::{py:function} collapse_cross_section(spectrum: Spectrum, energies: list[float], values: list[float]) -> float
The rate of a reaction (1/s) for one atom in the spectrum. All three arguments are positional.
:::

:::{py:function} convert_by_lethargy(spectrum: Spectrum, bounds: list[float]) -> Spectrum
The spectrum in other groups. The flux of a group is divided in proportion to lethargy. NIS uses this for the reaction rates.
:::

:::{py:function} convert_by_energy(spectrum: Spectrum, bounds: list[float]) -> Spectrum
The spectrum in other groups. The flux of a group is divided in proportion to energy.
:::

:::{py:data} ALL_STATES
:type: int

The `final_state` of a cross section that is the total of the reaction (-1).
:::

:::{py:data} FISSION_MT
:type: int

18, fission.
:::

:::{py:data} INELASTIC_MT
:type: int

4, inelastic scattering. NIS uses it only for the production of isomers.
:::

:::{py:data} ANYTHING_MT
:type: int

5, (n,anything).
:::

## Fission yields

:::{py:function} fission_yields_from_file(filename: str) -> FissionYieldData
Read the independent yields of an ENDF file (MF=8, MT=454), for neutron induced or spontaneous fission.
:::

:::{py:class} FissionYieldData()
A dictionary of {py:class}`FissionYields` by the ZAI of the parent. `fission_yields[zai]` is not a copy.
:::

::::{py:class} FissionYields(parent_zai: int, energies: list[float], yields: list[dict[int, float]])
The independent yields of one parent.

:::{py:attribute} parent_zai
:type: int

The ZAI of the nuclide that has the fission.
:::

:::{py:attribute} energies
:type: list[float]

The energies of the neutrons (eV), from low to high. This is a copy: set it as a whole.
:::

:::{py:attribute} yields
:type: list[dict[int, float]]

For each energy, the yield of each product by ZAI. This is a copy: set it as a whole.
:::
::::

:::{py:function} fission_yields_at_energy(yields: FissionYields, energy: float) -> dict[int, float]
The yields for a neutron energy (eV): a linear interpolation, or the nearest energy outside the range.
:::

:::{py:function} fission_yield_energy_weights(energies: list[float], energy: float) -> list[float]
The weight of each yield energy for a fission at `energy`.
:::

:::{py:function} weighted_fission_yields(yields: FissionYields, bounds: list[float], group_rates: list[float]) -> dict[int, float]
The average yields for the fission rate in each energy group.
:::

## Input files

These functions use the same code as the `nis` program. See [Input files](../guide/input-files.md).

:::{py:function} read_input_file(filename: str) -> tuple[BasicModel, float | None]
Read a JSON or text input. Gives the model and the threshold.

:raises ValueError: if the file cannot be read, or if the input is not correct.
:::

:::{py:function} write_input_file(model: BasicModel, filename: str, threshold: float | None = None) -> None
Write an input: JSON if the name ends in `.json`, else text. The text format does not have the threshold.

:raises ValueError: if the file cannot be opened.
:raises RuntimeError: if the file cannot be written completely, e.g. the disk is full.
:::

:::{py:function} model_from_json(text: str) -> tuple[BasicModel, float | None]
The model and the threshold of a JSON text.
:::

:::{py:function} model_to_json(model: BasicModel, threshold: float | None = None) -> str
The model as JSON.
:::

:::{py:function} model_from_text(text: str) -> BasicModel
The model of an input in the text format.
:::

:::{py:function} model_to_text(model: BasicModel) -> str
The model in the text format.
:::

## Checks and failures

:::{py:function} check_input(model: BasicModel, high_flux: float = 1e19) -> list[tuple[str, str]]
Check a model before a run. Gives a list of `(level, message)`, where the level is `"error"` or `"warning"`. A flux above
`high_flux` (n/m²/s) gives a warning. See [Check a model](../guide/checks.md#check-a-model).
:::

::::{py:class} StepFailure
A step that failed. {py:func}`compute_steps` gives it to `on_failure`. All the attributes are read only.

:::{py:attribute} kind

`StepFailure.Kind.SolverError` if the solver gave an error, or `StepFailure.Kind.NotFinite` if it gave atoms that are `nan` or
`inf`.
:::

:::{py:attribute} step
:type: int

The number of the step. The first step is 1.
:::

:::{py:attribute} steps
:type: int

The number of steps of the model.
:::

:::{py:attribute} time_step
:type: TimeStep

The step.
:::

:::{py:attribute} not_finite
:type: int

The number of nuclides with `nan` or `inf`.
:::

:::{py:attribute} message
:type: str

The description of the failure.
:::
::::

::::{py:class} FailureAction
What {py:func}`compute_steps` does after a failure.

:::{py:attribute} Throw

Raise a `RuntimeError` that gives the step.
:::

:::{py:attribute} Stop

Return the results of the steps before.
:::

:::{py:attribute} Continue

Set the `nan` and `inf` atoms to 0, and go on.
:::

:::{py:attribute} Keep

Use the result as it is, and go on.
:::
::::
