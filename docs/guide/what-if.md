# Change the data, and compare

Change a cross section or a half-life in a copy of a library, then compare the results with the original. You can
also compare two libraries. This shows how much a result depends on the nuclear data.

```python
import nispy as nis

lib = nis.Library("jeff4")
changed = lib.copy("Co59(n,g) +5 %")
changed.reaction("Co59", "n,g").scale(1.05)

comparison = nis.compare(nis.Material("Co59", mass="1 g"), {"JEFF-4.0": lib, "+5 %": changed},
                         spectrum="thermal", flux=1e12, time="1 y", cooling=["1 y"])
print(comparison)
```

```text
Co59 (1 g), thermal at 1e+12 n/cm²/s for 1 y
  activity (Bq)                        JEFF-4.0                 +5 %     ratio
  end of irradiation                 4.1487e+10           4.3560e+10    1.0500
  1 y                                3.6359e+10           3.8176e+10    1.0500
  heat (W)                             JEFF-4.0                 +5 %     ratio
  end of irradiation                 1.7279e-02           1.8142e-02    1.0500
  1 y                                1.5148e-02           1.5905e-02    1.0500
  ratio: to JEFF-4.0
```

## Copies

A change applies only to the library that you change. Change a copy, and keep the original:

```python
lib = nis.Library("jeff4")
test = lib.copy("my test")       # the title is the name in the results
```

- A copy has the changes of the original, then its own changes.
- The data of a library is not copied until you change it. A change of the cross sections reads the file of the
  cross sections again (a few seconds for JEFF-4.0).
- After a change, the library makes its matrices again. The other libraries do not change.

## Change a cross section

| Change | Code |
|---|---|
| multiply by a factor (0 or more) | `lib.reaction("W182", "n,2n").scale(1.1)` |
| multiply one final state only | `lib.reaction("Ag109", "n,g", state=1).scale(1.2)` |
| give new values | `lib.reaction("Fe56", "n,p").values = new_values` |
| remove the reaction | `lib.reaction("Fe56", "n,p").remove()` |
| add a reaction | `lib.add_reaction("W184", "n,t", bounds, values)` |

### Scale

`scale()` multiplies the cross section at all the energies. With no state, it multiplies the total and the cross
sections of the states, so the fractions of the products stay the same.

```python
changed = lib.copy()
changed.reaction("Co59", "n,g").scale(1.05)
print(lib.reaction("Co59", "n,g").at(0.0253), changed.reaction("Co59", "n,g").at(0.0253))
```

```text
36.8821424 38.72624952
```

### New values

Set `values` to change the value of each group. The energies stay the same. `values` has one value for each group:
`values[g]` is for the group from `energies[g]` to `energies[g + 1]`, so there is one more energy than values.
The values must be 0 or more.

```python
reaction = test.reaction("Fe56", "n,p")
values = reaction.values.copy()
values[reaction.energies[:-1] >= 1.5e7] = 0.0      # no (n,p) in the groups from 15 MeV
reaction.values = values
```

### Remove

```python
lib = nis.Library("jeff4")
no_np = lib.copy("no Fe56(n,p)")
no_np.reaction("Fe56", "n,p").remove()
comparison = nis.compare(nis.Material("Fe", mass="1 kg"), [lib, no_np], spectrum="14 MeV", flux=1e12,
                         time="1 h", cooling=["1 h"])
print(comparison)
```

```text
Fe (1000 g), 14 MeV at 1e+12 n/cm²/s for 1 h
  activity (Bq)                        JEFF-4.0         no Fe56(n,p)     ratio
  end of irradiation                 2.8039e+11           1.4488e+10    0.0517
  1 h                                2.0370e+11           4.7243e+08    0.0023
  heat (W)                             JEFF-4.0         no Fe56(n,p)     ratio
  end of irradiation                 1.0985e-01           3.1723e-03    0.0289
  1 h                                8.1650e-02           1.1409e-04    0.0014
  ratio: to JEFF-4.0
```

Thus 95 % of the activity of iron after a short 14 MeV irradiation comes from one reaction: Fe-56 (n,p) to Mn-56.

### Add a reaction

`add_reaction()` adds a reaction that the data does not have. Give the group bounds in eV, and one value in barns for
each group:

```python
mine = nis.Library("jeff4", title="mine")
mine.add_reaction("W184", "n,t", [1e7, 2e7], [0.001])      # 1 mb from 10 to 20 MeV
print(mine.reaction("W184", "n,t"))
```

```text
W184(n,t) -> Ta182: 0.001 b at 14.1 MeV, 0 b at 0.0253 eV (mine)
```

If the reaction is in the data, `add_reaction()` gives an error. Use `values` or `scale()` to change it.

## Change a half-life

Set `half_life` to seconds, or to a text with a unit, above 0. The decay constant changes with it. A nuclide with
no decay modes (for example a stable nuclide) then decays to the sink, and NIS gives a warning.

```python
lib = nis.Library("jeff4")
slower = lib.copy("Co60 6 y")
slower.nuclide("Co60").half_life = "6 y"
print(slower.nuclide("Co60"))

comparison = nis.compare(nis.Material("Co60", mass="1 g"), {"JEFF-4.0": lib, "6 y": slower},
                         schedule=nis.Schedule().cool("10 y"))
print(comparison)
```

```text
Co60: half-life 6 y, β- 100 % -> Ni60
Co60 (1 g), Schedule(cool 10 y)
  activity (Bq)                        JEFF-4.0                  6 y     ratio
  cool 10 y                          1.1229e+13           1.1573e+13    1.0307
  heat (W)                             JEFF-4.0                  6 y     ratio
  cool 10 y                          4.6781e+00           4.8217e+00    1.0307
  ratio: to JEFF-4.0
```

## Other changes

`edit(part, change)` gives you the core data of a part. `change` is a function that changes the data. The part is
`"decay"` (a `core.DecayData`), `"reactions"` (a `core.ReactionData`), `"yields"` or `"sf_yields"` (a
`core.FissionYieldData`). See [Change the nuclear data](change-data.md) for the core data.

This example makes the gamma energy of Co-60 10 % higher:

```python
lib = nis.Library("jeff4")
more_gamma = lib.copy("Co60 gamma +10 %")

def co60_gamma(decay_data):
    co60 = decay_data[nis.zai.get_from_name("Co60")]
    co60.electromagnetic = 1.1 * co60.electromagnetic       # mean gamma and x-ray energy (eV)

more_gamma.edit("decay", co60_gamma)
comparison = nis.compare(nis.Material("Co60", mass="1 g"), {"JEFF-4.0": lib, "gamma +10 %": more_gamma},
                         schedule=nis.Schedule().cool("1 d"))
print(comparison)
```

```text
Co60 (1 g), Schedule(cool 1 d)
  activity (Bq)                        JEFF-4.0          gamma +10 %     ratio
  cool 1 d                           4.1809e+13           4.1809e+13    1.0000
  heat (W)                             JEFF-4.0          gamma +10 %     ratio
  cool 1 d                           1.7419e+01           1.9096e+01    1.0963
  ratio: to JEFF-4.0
```

The activity does not change. The heat increases by 9.6 %, because the gamma rays make 96 % of the decay energy of
Co-60.

A copy keeps the edits of the original, so you can make copies after an `edit()` too.

## Compare

{py:func}`~nispy.compare` does the same calculation with each library. Give the libraries as a dictionary (the keys
are the names in the table) or as a list (the names are the titles of the libraries). The other arguments are the
same as for {py:func}`~nispy.irradiate`.

The ratio is to the first library. With more than two libraries, the columns are `ratio 2`, `ratio 3`, and so on.

### Two libraries

```python
steel = nis.Material({"Fe": 0.70, "Cr": 0.18, "Ni": 0.10, "Mn": 0.02}, mass="1 kg", name="steel")
libraries = {
    "JEFF-4.0": "jeff4",
    "ENDF/B-VIII.0 decay": nis.Library(decay="endfbviii0", reactions="jeff4"),
}
comparison = nis.compare(steel, libraries, spectrum="dt", flux=1e14, time="1 y", cooling=["1 d", "10 y"])
print(comparison)
```

```text
steel (1000 g), dt at 1e+14 n/cm²/s for 1 y
  activity (Bq)                        JEFF-4.0  ENDF/B-VIII.0 decay     ratio
  end of irradiation                 3.0749e+14           3.0757e+14    1.0002
  1 d                                1.9503e+14           1.9510e+14    1.0004
  10 y                               5.7108e+12           5.7009e+12    0.9983
  heat (W)                             JEFF-4.0  ENDF/B-VIII.0 decay     ratio
  end of irradiation                 4.6606e+01           4.6848e+01    1.0052
  1 d                                7.6599e+00           7.6624e+00    1.0003
  10 y                               6.0713e-02           6.0865e-02    1.0025
  ratio: to JEFF-4.0
```

### The nuclides that are different

`top()` gives the main nuclides with the value of each library:

```python
print(comparison.top(4, at="10 y"))
```

```text
10 y: activity (Bq)
  nuclide                JEFF-4.0  ENDF/B-VIII.0 decay     ratio
  Fe55                 5.5659e+12           5.5561e+12    0.9982
  Co60                 1.3182e+11           1.3182e+11    1.0000
  Mn54                 5.0200e+09           5.0032e+09    0.9967
  Ni63                 4.8865e+09           4.7744e+09    0.9771
```

A nuclide that one library does not make has `-` in its column.

### The results of one library

The table is a list of rows: `row.nuclide`, `row.values` (a value for each library, or `None`) and `row.ratios`
(the ratio to the first library, for each other library):

```python
table = comparison.top(4, at="10 y")
for row in table:
    print(row.nuclide, row.ratios["ENDF/B-VIII.0 decay"])
```

`comparison["JEFF-4.0"]` is the {py:class}`~nispy.Result` of that library, with all its methods:

```python
comparison["ENDF/B-VIII.0 decay"].at("10 y").top(3)
```

### Plot

`plot()` draws the values of each library, and the ratio to the first library:

```python
axes = comparison.plot()                 # or plot("heat")
axes[0].figure.savefig("compare.png")
```

![The activity of tungsten with JEFF-4.0, and with W-182 (n,2n) 10 % higher](../images/api_compare.png)

## A sensitivity study

Make one copy for each change, and compare each result with the original. This loop finds the reactions that the
activity of tungsten, 1 year after the irradiation, depends on:

```python
lib = nis.Library("jeff4")
tungsten = nis.Material("W", mass="1 kg")
setup = dict(spectrum="14 MeV", flux=1e14, time="1 y", cooling=["1 y"])
base = nis.irradiate(tungsten, library=lib, **setup).activity[-1]

for nuclide, reaction in [("W182", "n,2n"), ("W186", "n,2n"), ("W180", "n,2n")]:
    test = lib.copy()
    test.reaction(nuclide, reaction).scale(1.1)
    activity = nis.irradiate(tungsten, library=test, **setup).activity[-1]
    print(f"{nuclide}({reaction}) +10 %: activity after 1 y {100 * (activity / base - 1):+.2f} %")
```

```text
W182(n,2n) +10 %: activity after 1 y +7.49 %
W186(n,2n) +10 %: activity after 1 y +2.38 %
W180(n,2n) +10 %: activity after 1 y +0.07 %
```

W-182 (n,2n) makes W-181, the main nuclide after 1 year. Thus 10 % more of this cross section gives 7.5 % more
activity.

:::{note}
Each copy with a changed cross section reads the cross sections again, in about 3 seconds. For a large study, use
{py:func}`nis.sensitivity <nispy.sensitivity>` (below), or the core functions: change the `ReactionData` in place, and make only the
reaction matrix again. See [Change the nuclear data](change-data.md).
:::

### All the sensitivities at once

The loop above does one calculation for each change. {py:func}`nis.sensitivity <nispy.sensitivity>` gives the sensitivity to all the
inputs together, from one forward and one backward (adjoint) calculation. The values are in % per %: +0.75 means
that 1 % more of the input gives 0.75 % more of the result.

```python
tungsten = nis.Material("W", mass="1 kg")
s = nis.sensitivity(tungsten, by="activity", spectrum="14 MeV", flux=1e14, time="1 y", cooling="1 y")
print(s.reactions(5))
print(s.half_lives(3))
print(f"flux {s.flux:+.3f}, irradiation time {s.irradiation_time:+.3f}, cooling time {s.cooling_time:+.3f}")
```

```text
W: activity 1 y after the irradiation, 14 MeV, JEFF-4.0: the cross sections
                                  % per %
  W182(n,2n)                      +0.7496
  W186(n,2n)                      +0.2377
  W180(n,2n)                      +0.0070
  Re185(n,2n)                     +0.0019
  W183(n,2n)                      +0.0017
W: activity 1 y after the irradiation, 14 MeV, JEFF-4.0: the half-lives
                                  % per %
  W181                            +1.3536
  W185                            +0.7697
  Ta179                           -0.0026
flux +0.997, irradiation time +0.256, cooling time -2.383
```

The values agree with the loop: 10 % more of W-182 (n,2n) gave 7.49 % more activity, and the sensitivity is 0.75 %
per %. A longer half-life of W-181 gives more activity after 1 year, because less of it has decayed.

The sensitivities are for small changes. For a large change, do the calculation again with a changed copy.

Other results:

- `by="heat"` for the decay heat, and `by="atoms", nuclides="Co60"` for the atoms of some nuclides.
- `s.atoms()` gives the sensitivity to the atoms of each nuclide of the material. Their sum is 1.
- `s.spectrum()` gives the sensitivity to the flux in each group of the spectrum.
- `s.cross_section("W182", "n,2n")` gives the sensitivity to each group of one cross section.

:::{note}
`nis.sensitivity` takes about 4 seconds for natural tungsten with all of JEFF-4.0, after the data is read. It solves
only the nuclides that are needed: those that the material can reach, and their daughters.
:::
