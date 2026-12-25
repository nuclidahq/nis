# Examples

Short examples with the simple API. Each one is complete: copy it, and run it. The output is the real output, with
JEFF-4.0.

All the examples start with:

```python
import nispy as nis
```

| Example | Shows |
|---|---|
| [The activity of a Co-60 source](#the-activity-of-a-co-60-source) | `decay` |
| [Activate a gold foil](#activate-a-gold-foil) | `irradiate` with thermal neutrons |
| [Steel in a fusion machine](#steel-in-a-fusion-machine) | a material of elements, `top` by heat |
| [Make tritium from lithium](#make-tritium-from-lithium) | atom fractions, one nuclide in the results |
| [Fission products of U-235](#fission-products-of-u-235) | fission, the decay heat after shutdown |
| [Irradiation in shifts](#irradiation-in-shifts) | a `Schedule` |
| [Spontaneous fission of Cf-252](#spontaneous-fission-of-cf-252) | spontaneous fission products |
| [The main reactions of a nuclide](#the-main-reactions-of-a-nuclide) | `reactions`, `average` |
| [Ground state or isomer](#ground-state-or-isomer) | `branching` |
| [A natural decay chain](#a-natural-decay-chain) | `decay_chain` |
| [Which reaction is important?](#which-reaction-is-important) | `copy`, `remove`, `compare` |
| [Sensitivity to the cross sections](#sensitivity-to-the-cross-sections) | `scale` in a loop, `sensitivity` |
| [Two decay libraries](#two-decay-libraries) | a library from two sources, `compare` |
| [To a spreadsheet](#to-a-spreadsheet) | `to_pandas`, CSV |

## The activity of a Co-60 source

How much activity and heat does 1 g of Co-60 have after 10 years?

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

After one half-life (5.27 y) the activity is half of the activity at the start.

## Activate a gold foil

A gold foil is a usual way to measure a neutron flux. Irradiate 100 mg of gold in a thermal flux:

```python
foil = nis.Material("Au", mass="100 mg")
result = nis.irradiate(foil, spectrum="thermal", flux=1e10, time="2.7 d", cooling=["1 h", "1 d", "1 w"])
print(result)
print(f"Au198 at the end of irradiation: {result[0].of('Au198'):.4e} Bq")
```

```text
Au (0.1 g), thermal at 1e+10 n/cm²/s for 2.7 d, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  end of irradiation         1.3455e+08   1.5622e-05  Au198 (100 %)
  1 h                        1.3311e+08   1.5455e-05  Au198 (100 %)
  1 d                        1.0403e+08   1.2078e-05  Au198 (100 %)
  1 w                        2.2222e+07   2.5801e-06  Au198 (100 %)
Au198 at the end of irradiation: 1.3454e+08 Bq
```

## Steel in a fusion machine

Irradiate stainless steel with D-T neutrons for one year. Which nuclides make the heat 10 years later?

```python
steel = nis.Material({"Fe": 0.70, "Cr": 0.18, "Ni": 0.10, "Mn": 0.02}, mass="1 kg", name="steel")
result = nis.irradiate(steel, spectrum="dt", flux=1e14, time="1 y", cooling=["1 d", "1 y", "10 y", "100 y"])
print(result)
print(result.top(5, by="heat", at="10 y"))
```

```text
steel (1000 g), dt at 1e+14 n/cm²/s for 1 y, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  end of irradiation         3.0749e+14   4.6606e+01  Mn56 (26 %)
  1 d                        1.9503e+14   7.6599e+00  Fe55 (36 %)
  1 y                        7.3025e+13   1.5615e+00  Fe55 (74 %)
  10 y                       5.7108e+12   6.0713e-02  Fe55 (97 %)
  100 y                      2.6859e+09   7.6431e-06  Ni63 (97 %)
10 y: heat 6.0713e-02 W
  nuclide               W       %  half-life
  Co60         5.4920e-02   90.46  5.271 y
  Fe55         5.0515e-03    8.32  2.747 y
  Mn54         6.7564e-04    1.11  312.2 d
  Co57         5.1442e-05    0.08  271.8 d
  Ni63         1.3456e-05    0.02  98.7 y
```

Fe-55 makes most of the activity at 10 years, but Co-60 makes 90 % of the heat: its gamma rays have much more energy.

## Make tritium from lithium

Li-6 (n,t) makes tritium. Irradiate 10 g of enriched lithium (90 % Li-6 atoms):

```python
lithium = nis.Material({"Li6": 0.9, "Li7": 0.1}, mass="10 g", fractions="atom")
result = nis.irradiate(lithium, spectrum="thermal", flux=1e13, time="30 d")
end = result[0]
print(f"{end.of('H3', 'atoms'):.4e} atoms of H3")
print(f"{end.of('H3'):.4e} Bq of H3")
```

```text
1.8853e+22 atoms of H3
3.3584e+13 Bq of H3
```

## Fission products of U-235

Irradiate 1 g of U-235 for one day. What makes the decay heat one hour after shutdown?

```python
fuel = nis.Material("U235", mass="1 g")
result = nis.irradiate(fuel, spectrum="thermal", flux=1e12, time="1 d", cooling=["1 min", "1 h", "1 d", "1 y"])
print(result)
print(result.top(5, by="heat", at="1 h"))
```

```text
U235 (1 g), thermal at 1e+12 n/cm²/s for 1 d, JEFF-4.0
  time                    activity (Bq)     heat (W)  main nuclide (activity)
  end of irradiation         6.1524e+12   2.4771e+00  I134 (2 %)
  1 min                      3.6976e+12   1.1949e+00  I134 (3 %)
  1 h                        1.3908e+12   3.4193e-01  I134 (5 %)
  1 d                        2.4681e+11   3.4916e-02  Xe135 (10 %)
  1 y                        2.6832e+08   2.7724e-05  Pr144 (27 %)
1 h: heat 3.4193e-01 W
  nuclide               W       %  half-life
  I134         3.7883e-02   11.08  52.5 min
  La142        2.6161e-02    7.65  1.518 h
  Cs138        2.2572e-02    6.60  33.41 min
  I135         2.0448e-02    5.98  6.58 h
  Y92          2.0066e-02    5.87  3.54 h
```

There are hundreds of fission products, so the main nuclide has only a small part of the activity.

## Irradiation in shifts

Three shifts of 8 hours, with 16 hours off between them, then one week of cooling:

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

## Spontaneous fission of Cf-252

Cf-252 decays by α (97 %) and by spontaneous fission (3 %). The fission products are in the results:

```python
source = nis.Material("Cf252", mass="1 ug")
result = nis.decay(source, ["1 d", "1 y"])
print(result.top(6, at="1 y"))
```

```text
1 y: activity 1.8143e+07 Bq
  nuclide              Bq       %  half-life
  Cf252        1.5270e+07   84.16  2.645 y
  Rh107        3.0407e+04    0.17  21.7 min
  Rh108        3.0265e+04    0.17  16.8 s
  Ru107        3.0021e+04    0.17  3.75 min
  Ru108        2.9990e+04    0.17  4.55 min
  Pr143        2.9686e+04    0.16  13.56 d
```

## The main reactions of a nuclide

Which reactions of Ni-58 are larger than 10 mb at 14 MeV, and what do they make?

```python
lib = nis.Library("jeff4")
for reaction in lib.reactions("Ni58"):
    sigma = reaction.average("14 MeV")
    if sigma > 0.01:
        print(f"{reaction.name:14s} -> {', '.join(reaction.products):14s} {sigma:.4f} b")
```

```text
Ni58(n,2n)     -> Ni57           0.0214 b
Ni58(n,np)     -> Co57           0.5397 b
Ni58(n,p)      -> Co58, Co58m    0.3624 b
Ni58(n,d)      -> Co57           0.0153 b
Ni58(n,a)      -> Fe55           0.1860 b
Ni58(n,2p)     -> Fe57           0.0349 b
```

## Ground state or isomer

Ag-109 (n,γ) makes Ag-110 (25 s) or Ag-110m (250 d). The fraction of the isomer depends on the spectrum:

```python
lib = nis.Library("jeff4")
capture = lib.reaction("Ag109", "n,g")
print(capture)
for spectrum in ("thermal", "fission"):
    print(spectrum, {product: round(f, 4) for product, f in capture.branching(spectrum).items()})
```

```text
Ag109(n,g) -> Ag110, Ag110m: 0.001543 b at 14.1 MeV, 92.88 b at 0.0253 eV (JEFF-4.0)
thermal {'Ag110': 0.9511, 'Ag110m': 0.0489}
fission {'Ag110': 0.9085, 'Ag110m': 0.0915}
```

## A natural decay chain

The decay chain of Th-232, with only the branches above 5 %:

```python
lib = nis.Library("jeff4")
print(lib.decay_chain("Th232", min_branching=0.05))
```

```text
Th232 (1.405e+10 y)
└── α 100 % -> Ra228 (5.75 y)
    └── β- 100 % -> Ac228 (6.15 h)
        └── β- 100 % -> Th228 (1.913 y)
            └── α 100 % -> Ra224 (3.631 d)
                └── α 100 % -> Rn220 (55.8 s)
                    └── α 100 % -> Po216 (148 ms)
                        └── α 100 % -> Pb212 (10.64 h)
                            └── β- 100 % -> Bi212 (1.009 h)
                                ├── α 35.93 % -> Tl208 (3.058 min)
                                │   └── β- 100 % -> Pb208 (stable)
                                └── β- 64.07 % -> Po212 (3e-07 s)
                                    └── α 100 % -> Pb208 (stable) (see above)
```

## Which reaction is important?

Remove one reaction, and compare. With no Fe-56 (n,p), the activity of iron is 20 times less:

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

## Sensitivity to the cross sections

Make each cross section 10 % higher, one at a time, and see how the activity changes:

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

Or get the sensitivity to all the cross sections at once, in % per % (one forward and one backward calculation):

```python
s = nis.sensitivity(tungsten, by="activity", spectrum="14 MeV", flux=1e14, time="1 y", cooling="1 y")
print(s.reactions(3))
```

```text
W: activity 1 y after the irradiation, 14 MeV, JEFF-4.0: the cross sections
                                  % per %
  W182(n,2n)                      +0.7496
  W186(n,2n)                      +0.2377
  W180(n,2n)                      +0.0070
```

## Two decay libraries

Use the same cross sections with two different decay libraries:

```python
steel = nis.Material({"Fe": 0.70, "Cr": 0.18, "Ni": 0.10, "Mn": 0.02}, mass="1 kg", name="steel")
libraries = {
    "JEFF-4.0": "jeff4",
    "ENDF/B-VIII.0 decay": nis.Library(decay="endfbviii0", reactions="jeff4"),
}
comparison = nis.compare(steel, libraries, spectrum="dt", flux=1e14, time="1 y", cooling=["1 d", "10 y"])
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

The two libraries agree to about 2 %. The largest difference is in Ni-63.

## To a spreadsheet

Write the activity of each nuclide at each time to a CSV file. This needs `pandas`.

```python
result = nis.irradiate(nis.Material("W", mass="1 kg"), spectrum="14 MeV", flux=1e14, time="1 y",
                       cooling=["1 d", "1 y"])
table = result.to_pandas()              # one row for each nuclide, one column for each time (Bq)
print(table.head(4))
table.to_csv("tungsten_activity.csv")
```

```text
       end of irradiation           1 d           1 y
W185         1.822588e+14  1.805853e+14  6.260757e+12
W181         1.612404e+14  1.603193e+14  1.989017e+13
W183m        6.509799e+13  6.905789e+09  1.981249e-12
W185m        6.486377e+13  0.000000e+00  0.000000e+00
```

## More

- [Calculations in a few lines](guide/calculations.md): all the options of the simple API.
- [Nuclear data in Python](guide/library.md): nuclides, decay chains and cross sections.
- [Change the data, and compare](guide/what-if.md): copies, changes and comparisons.
- The [examples folder](https://github.com/nuclidahq/nis/tree/main/examples/python) has longer scripts with plots.
