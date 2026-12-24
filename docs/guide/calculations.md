# Calculations in a few lines

`nispy` has a short API for the usual calculations: make a material, irradiate it or let it decay, then look at the
results. It downloads and reads the nuclear data for you.

```python
import nispy as nis

tungsten = nis.Material("W", mass="1 kg")
result = nis.irradiate(tungsten, spectrum="14 MeV", flux=1e14, time="1 y", cooling=["1 h", "1 d", "30 d", "1 y"])
print(result)
```

```text
W (1000 g), 14 MeV at 1e+14 n/cm²/s for 1 y, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  end of irradiation         4.7696e+14   1.0733e+01  W185 (38 %)
  1 h                        3.4596e+14   5.3831e+00  W185 (53 %)
  1 d                        3.4255e+14   5.2605e+00  W185 (53 %)
  30 d                       2.7494e+14   4.1009e+00  W185 (50 %)
  1 y                        2.6416e+13   3.1271e-01  W181 (75 %)
```

The first run downloads the JEFF-4.0 data (see [Nuclear data](nuclear-data.md)). The next runs use the same files.

| Step | Function | Page section |
|---|---|---|
| 1. Make the material | {py:class}`~nispy.Material` | [Materials](#materials) |
| 2. Give the neutrons | {py:func}`~nispy.spectrum`, a flux, a time | [Spectra](#spectra) |
| 3. Calculate | {py:func}`~nispy.irradiate`, {py:func}`~nispy.decay`, {py:class}`~nispy.Schedule` | [Irradiate](#irradiate), [Decay only](#decay-only), [Schedules](#schedules) |
| 4. Read the results | {py:class}`~nispy.Result`, {py:class}`~nispy.Snapshot` | [Results](#results) |

## Times, masses and names

Give a time or a mass as a number or as text with a unit. The units are not case sensitive (`"1 H"` is `"1 h"`). A
number as a text, such as `"3600"`, is in seconds or grams.

| Quantity | Number | Text |
|---|---|---|
| time | seconds | `"30 s"`, `"5 min"`, `"8 h"`, `"2.7 d"`, `"1 w"`, `"10 y"` (also `ns`, `us`, `ms`) |
| mass | grams | `"1 ug"`, `"100 mg"`, `"10 g"`, `"1 kg"`, `"1 t"` |

A year is 365.25 days.

A nuclide name can have a hyphen or a space here: `"Co60"`, `"co60"`, `"Co-60"` and `"Co 60"` are the same. An
isomer has a letter at the end: `"Ag110m"`.

:::{note}
The core functions (`nis.core`) do not accept a hyphen. See [Basic concepts](concepts.md#the-names-of-the-nuclides).
:::

## Materials

```python
nis.Material("W", mass="1 kg")                  # an element: its natural isotopes
nis.Material("W184", mass="1 kg")               # one nuclide
nis.Material({"Fe": 0.70, "Cr": 0.18, "Ni": 0.10, "Mn": 0.02}, mass="1 kg", name="steel")   # mass fractions
nis.Material({"H": 2, "O": 1}, mass="1 kg", fractions="atom", name="water")                # atom fractions
nis.Material(atoms={"Co59": 1e22})              # the atoms, as they are
```

- An element gets the natural abundances of its isotopes: CIAAW 2024, or NIST for the elements where CIAAW gives
  only a range (H, Li, B, C, N, O, Mg, Si, S, Cl, Ar, Br, Tl, Pb). Natural Ta180 is Ta180m. The isotope masses are
  from AME2020.
- `irradiate` and `decay` need a `Material`. A dictionary is not a material: use `nis.Material(atoms={...})`.
- The fractions are normalised to a sum of 1. Thus `{"H": 2, "O": 1}` is correct.
- You can mix elements and nuclides: `{"Li6": 0.9, "Li7": 0.1}`, or `{"Fe": 0.99, "B10": 0.01}`.

The atoms are in `material.atoms`:

```python
water = nis.Material({"H": 2, "O": 1}, mass="1 kg", fractions="atom", name="water")
print(water, {n: f"{a:.3e}" for n, a in water.atoms.items()})
```

```text
Material(water, 1000 g, 5 nuclides) {'H1': '6.685e+25', 'H2': '7.688e+21', 'O16': '3.335e+25', 'O17': '1.270e+22', 'O18': '6.853e+22'}
```

## Spectra

The spectrum gives the shape of the neutron energies. The flux gives the number of neutrons, in **n/cm²/s**.

| Spectrum | Neutrons |
|---|---|
| `"thermal"` (or `"maxwellian"`) | a Maxwellian at room temperature (kT = 0.0253 eV) |
| `"fission"` (or `"watt"`) | a Watt fission spectrum of U-235 |
| `"dt"` (or `"fusion"`) | 14.1 MeV, from D-T fusion |
| `"dd"` | 2.45 MeV, from D-D fusion |
| `"14 MeV"`, `"2.5 MeV"`, `"500 keV"`, `"0.0253 eV"` | one energy: one group, ±0.5 % |
| `(bounds, values)` | your spectrum: group bounds in eV (one more than the values, going up), values 0 or more |
| a `core.Spectrum` | your spectrum |

```python
nis.spectrum("thermal")                                      # 600 groups, from 1e-5 eV to 20 MeV
nis.spectrum([1e-5, 0.625, 1e5, 2e7], [0.3, 0.5, 0.2])       # three groups
```

Only the shape of the values is used: NIS normalises them. The flux of the step gives the size.

:::{warning}
The flux of the short API is in n/cm²/s. The core `TimeStep` uses n/m²/s. A flux of `1e14` here is `1e18` in a
`core.TimeStep`.
:::

## Irradiate

{py:func}`~nispy.irradiate` irradiates the material for one time, then lets it cool. Each cooling time is from the
end of the irradiation.

```python
foil = nis.Material("Au", mass="100 mg")
result = nis.irradiate(foil, spectrum="thermal", flux=1e10, time="2.7 d", cooling=["1 h", "1 d", "1 w"])
print(result)
```

```text
Au (0.1 g), thermal at 1e+10 n/cm²/s for 2.7 d, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  end of irradiation         1.3455e+08   1.5622e-05  Au198 (100 %)
  1 h                        1.3311e+08   1.5455e-05  Au198 (100 %)
  1 d                        1.0403e+08   1.2078e-05  Au198 (100 %)
  1 w                        2.2222e+07   2.5801e-06  Au198 (100 %)
```

Give a different library with `library=`: a name such as `"jeff311"`, or a {py:class}`~nispy.Library`. See
[Nuclear data in Python](library.md).

## Decay only

{py:func}`~nispy.decay` lets a material decay. There is no irradiation. The times are from the start.

```python
source = nis.Material("Co60", mass="1 g")
result = nis.decay(source, ["1 y", "5.27 y", "10 y", "50 y"])
print(result)
```

```text
Co60 (1 g), decay, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  1 y                        3.6671e+13   1.5278e+01  Co60 (100 %)
  5.27 y                     2.0915e+13   8.7136e+00  Co60 (100 %)
  10 y                       1.1229e+13   4.6781e+00  Co60 (100 %)
  50 y                       5.8331e+10   2.4302e-02  Co60 (100 %)
```

A decay calculation needs only the decay data. It does not download the cross sections.

## Schedules

A {py:class}`~nispy.Schedule` is a list of steps: irradiation steps and cooling steps, in order. Each step can have
its flux and its spectrum.

```python
shifts = (nis.Schedule()
          .irradiate("8 h", flux=1e13).cool("16 h")
          .irradiate("8 h", flux=1e13).cool("16 h")
          .irradiate("8 h", flux=1e13).cool("1 w"))
result = nis.irradiate(nis.Material("Co59", mass="1 g"), spectrum="thermal", schedule=shifts)
print(result)
```

```text
Co59 (1 g), Schedule(irradiate 8 h, cool 16 h, irradiate 8 h, cool 16 h, irradiate 8 h, cool 1 w), JEFF-4.0
  time                   from start  activity (Bq)     heat (W)  main nuclide (activity)
  irradiate 8 h                 8 h     4.0531e+08   1.6846e-04  Co60 (100 %)
  cool 16 h                     1 d     4.0398e+08   1.6831e-04  Co60 (100 %)
  irradiate 8 h (2)         1.333 d     8.1091e+08   3.3690e-04  Co60 (100 %)
  cool 16 h (2)                 2 d     8.0782e+08   3.3656e-04  Co60 (100 %)
  irradiate 8 h (3)         2.333 d     1.2164e+09   5.0527e-04  Co60 (100 %)
  cool 1 w                  9.333 d     1.2087e+09   5.0359e-04  Co60 (100 %)
```

- The `spectrum` of `irradiate` is used for the steps with no spectrum.
- Do not give `flux`, `time` or `cooling` with a schedule: the schedule has its own steps. It is an error.
- The time of a step is its length: `.cool("1 d").cool("1 d")` is 2 days of cooling. In `irradiate(cooling=...)`
  and in `decay()`, the times are from a fixed time (the end of the irradiation, or the start).
- Each result has its own label. A label that is there already gets `(2)`, then `(3)`: `"irradiate 8 h (2)"`.
- Give a label to a step to find it in the results: `.cool("1 y", label="storage")`.
- A step can have a different spectrum: `.irradiate("1 h", flux=1e12, spectrum="fission")`.

## Results

A {py:class}`~nispy.Result` has one {py:class}`~nispy.Snapshot` for each time. `print(result)` gives the table.

```python
result = nis.irradiate(nis.Material("W", mass="1 kg"), spectrum="14 MeV", flux=1e14, time="1 y",
                       cooling=["1 d", "1 y"])
print(result.labels)
print(result.times)            # seconds from the start
print(result.activity)         # Bq, one value for each time (also result.heat, in W)
```

```text
['end of irradiation', '1 d', '1 y']
[31557600. 31644000. 63115200.]
[4.76964503e+14 3.42548740e+14 2.64155697e+13]
```

### One time

Get a snapshot by its index with `result[i]`, or by its label or its time with `result.at()`:

```python
result[-1]                    # the last time (an index)
result.at("1 d")              # the label
result.at("24 h")             # the same: a cooling time in other units
result.at(86400)              # the same: a time in seconds
```

`at()` looks for the label, then for the cooling time, then for the time from the start. A number in `at()` is always
seconds, never an index. If two results have the same time, `at()` gives an error: give the label.

| A snapshot has | Gives |
|---|---|
| `activity`, `heat` | the total, in Bq and W |
| `atoms` | a dictionary: the atoms of each nuclide |
| `by_nuclide(by)` | a dictionary, largest first: `by` is `"activity"`, `"heat"` or `"atoms"`. Only the nuclides above 0 |
| `of(nuclide, by)` | the value of one nuclide: 0 if there is none |
| `top(n, by)` | a table of the `n` largest nuclides |
| `label`, `time`, `cooling` | the label, the time from the start (s), and the cooling time (s): from the end of the irradiation, or from the start if there was no irradiation. `None` during an irradiation |
| `sink` | the atoms that went to the sink (see [Basic concepts](concepts.md)) |

```python
end = result[0]
print(f"{end.of('W185', 'atoms'):.4e} atoms of W185")
```

For one nuclide at each time, use `result.of()`. It gives a NumPy array:

```python
print(result.of("W185"))        # Bq at each time
```

### The main nuclides

`top()` gives the nuclides that make the most activity, heat or atoms:

```python
steel = nis.Material({"Fe": 0.70, "Cr": 0.18, "Ni": 0.10, "Mn": 0.02}, mass="1 kg", name="steel")
result = nis.irradiate(steel, spectrum="dt", flux=1e14, time="1 y", cooling=["1 d", "1 y", "10 y", "100 y"])
print(result.top(5, by="heat", at="10 y"))
```

```text
10 y: heat 6.0713e-02 W
  nuclide               W       %  half-life
  Co60         5.4920e-02   90.46  5.271 y
  Fe55         5.0515e-03    8.32  2.747 y
  Mn54         6.7564e-04    1.11  312.2 d
  Co57         5.1442e-05    0.08  271.8 d
  Ni63         1.3456e-05    0.02  98.7 y
```

With no `at`, `top()` uses the last time. Each row of the table has `nuclide`, `value`, `fraction` and `half_life`.

### pandas

`to_pandas()` gives a table with one row for each nuclide and one column for each time. It needs `pandas`.

```python
table = result.to_pandas()              # Bq. Also to_pandas("heat") and to_pandas("atoms").
table.to_csv("activity.csv")
```

```text
       end of irradiation           1 d           1 y
W185         1.822588e+14  1.805853e+14  6.260757e+12
W181         1.612404e+14  1.603193e+14  1.989017e+13
W183m        6.509799e+13  6.905789e+09  1.981249e-12
W185m        6.486377e+13  0.000000e+00  0.000000e+00
```

### Plot

`plot()` draws the activity and the decay heat at each time. It needs `matplotlib`, and returns the two axes.

```python
axes = result.plot()
axes[0].figure.savefig("tungsten.png")
```

![The activity and the decay heat of tungsten after 1 year at 14 MeV](../images/api_result.png)

The script of the plots on this page is
[api_plots.py](https://github.com/nuclidahq/nis/blob/main/examples/python/api_plots.py).

## Fission

When the library has fission yields, the fission products are in the results. JEFF-4.0 has them.

```python
fuel = nis.Material("U235", mass="1 g")
result = nis.irradiate(fuel, spectrum="thermal", flux=1e12, time="1 d", cooling=["1 min", "1 h", "1 d", "1 y"])
print(result.top(5, by="heat", at="1 h"))
```

```text
1 h: heat 3.4193e-01 W
  nuclide               W       %  half-life
  I134         3.7883e-02   11.08  52.5 min
  La142        2.6161e-02    7.65  1.518 h
  Cs138        2.2572e-02    6.60  33.41 min
  I135         2.0448e-02    5.98  6.58 h
  Y92          2.0066e-02    5.87  3.54 h
```

Spontaneous fission uses the spontaneous fission yields (`"sfy"`), if the library has them:

```python
result = nis.decay(nis.Material("Cf252", mass="1 ug"), ["1 d", "1 y"])
print(result.top(4, at="1 y"))
```

```text
1 y: activity 1.8143e+07 Bq
  nuclide              Bq       %  half-life
  Cf252        1.5270e+07   84.16  2.645 y
  Rh107        3.0407e+04    0.17  21.7 min
  Rh108        3.0265e+04    0.17  16.8 s
  Ru107        3.0021e+04    0.17  3.75 min
```

See [Fission](fission.md) for the yields and the energies.

## When you need more

The short API uses the core functions. Use the core functions (see [Irradiation and cooling](irradiation.md)) when
you need:

- many runs with the same matrices, for speed,
- a spectrum for each step that changes with time,
- the results of a step as the core gives them.

`Library.decay_mat()`, `Library.reaction_mat(spectrum)` and `Library.energy_data()` give the core matrices of a
library, so you can use both APIs together.
