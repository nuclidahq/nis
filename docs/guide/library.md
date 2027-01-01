# Nuclear data in Python

A {py:class}`~nispy.Library` gives the nuclear data of a library: the half-lives, the decay modes, the decay chains
and the cross sections. The values are the values that NIS uses in a calculation.

```python
import nispy as nis

lib = nis.Library("jeff4")
print(lib.nuclide("Co60"))
print(lib.reaction("Fe56", "n,p"))
```

```text
Co60: half-life 5.271 y, β- 100 % -> Ni60
Fe56(n,p) -> Mn56: 0.1133 b at 14.1 MeV, 0 b at 0.0253 eV (JEFF-4.0)
```

| You want | Use |
|---|---|
| the half-life, the decay modes, the decay energies | [`lib.nuclide("Co60")`](#nuclides) |
| all the daughters of a nuclide | [`lib.decay_chain("U238")`](#decay-chains) |
| the reactions of a nuclide | [`lib.reactions("Ni58")`](#reactions) |
| one cross section | [`lib.reaction("Fe56", "n,p")`](#one-reaction) |
| a cross section in a spectrum | [`reaction.average("fission")`](#values-and-averages) |
| the fractions of the isomers | [`reaction.branching("thermal")`](#isomers-and-final-states) |
| a plot of a cross section | [`reaction.plot()`](#plot) |

To change the data, see [Change the data, and compare](what-if.md).

## Libraries

A library has up to four parts. Each part comes from a library name or a file.

| Part | Argument | Data |
|---|---|---|
| decay | `decay=` | half-lives, decay modes and decay energies |
| reactions | `reactions=` | neutron cross sections |
| neutron fission yields | `yields=` | the fission products of neutron fission |
| spontaneous fission yields | `sf_yields=` | the fission products of spontaneous fission |

```python
# all the parts of JEFF-4.0
print(nis.Library("jeff4"))
# the decay data of ENDF/B-VIII.0, and the cross sections of JEFF-4.0
print(nis.Library(decay="endfbviii0", reactions="jeff4"))
# no fission yields: fission goes to the sink
print(nis.Library("jeff4", yields=False, sf_yields=False))
```

```text
Library('JEFF-4.0': decay='jeff4', reactions='jeff4', yields='jeff4', sf_yields='jeff4')
Library('decay ENDF/B-VIII.0, reactions JEFF-4.0': decay='endfbviii0', reactions='jeff4')
Library('JEFF-4.0': decay='jeff4', reactions='jeff4')
```

A part can also be a file in the NIS format (see [Nuclear data](nuclear-data.md)):

```python
mine = nis.Library(decay="my_data/my.dec", reactions="jeff4", title="my data")
```

To make a library from the ENDF files of any other library, for example JENDL-5, see
[Process your own library](nuclear-data.md#process-your-own-library). Then `nis.Library("jendl5")` gives it.

The names of the libraries to download are in {py:data}`nispy.data.LIBRARIES`. `jeff4` and
`endfbviii1` have cross sections. A library with no cross sections can only do decay calculations. `endfbviii1` has only
cross sections, so use it with the decay data of another library: `nis.Library("jeff4", reactions="endfbviii1")`.

- NIS downloads a part the first time that you use it, and reads the file only one time.
- Two `Library("jeff4")` objects share the same data in memory, until you change one of them.
- Give a library to a calculation with `library=`: `nis.irradiate(..., library=lib)`.

## Nuclides

```python
lib = nis.Library("jeff4")
print(lib.nuclide("Am242m"))
print(lib.nuclide("Fe56"))
```

```text
Am242m: half-life 141 y, IT 99.54 % -> Am242, α 0.463 % -> Np238, SF 1.6e-08 % -> SINK
Fe56: stable
```

| Attribute | Gives |
|---|---|
| `half_life` | seconds (`inf` if stable). You can set it: see [Change a half-life](what-if.md#change-a-half-life) |
| `decay_constant` | 1/s |
| `stable` | `True` or `False` |
| `modes` | a list of `DecayBranch(mode, daughter, branching)` |
| `energies` | the mean decay energies in eV: `{"light": ..., "electromagnetic": ..., "heavy": ...}` |
| `in_data` | `False` if the decay data does not have the nuclide |
| `decay_chain()`, `reactions()` | the same as the methods of the library |

```python
co60 = lib.nuclide("Co60")
print(co60.half_life, co60.decay_constant)
print(co60.modes)
print(co60.energies)
```

```text
166340000.0 4.167050502344267e-09
[DecayBranch(mode='β-', daughter='Ni60', branching=1.0)]
{'light': 96522.0, 'electromagnetic': 2503840.0, 'heavy': 0.0}
```

The decay modes are `β-`, `β+/EC`, `IT`, `α`, `n`, `p`, `SF` and `γ`. A spontaneous fission branch has the daughter
`"SINK"`, because it makes many nuclides. The decay chain does not follow it.

## Decay chains

`decay_chain()` follows all the daughters, to the stable nuclides. Print it for a tree:

```python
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

- `min_branching` leaves out the small branches. Here, `0.05` leaves out the branches below 5 %.
- `max_depth` stops the chain after a number of generations (the default is 50).

You can also use the chain as data:

```python
chain = lib.decay_chain("U238")
len(chain)                    # the number of nuclides
"Ra226" in chain              # True
chain.nuclides                # all the nuclides, parent first
chain.daughters("Bi214")      # the links from Bi214
for link in chain.links:      # DecayLink(parent, daughter, mode, branching)
    print(link.parent, "->", link.daughter, link.mode, link.branching)
```

## Reactions

`reactions()` gives all the neutron reactions of a nuclide. Print it for one line for each reaction:

```python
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

## One reaction

Give the nuclide and the reaction. A reaction is a name or an ENDF MT number:

| Reaction | Names | MT |
|---|---|---|
| radiative capture | `"n,g"`, `"n,gamma"`, `"(n,g)"` | 102 |
| (n,2n), (n,3n) | `"n,2n"`, `"n,3n"` | 16, 17 |
| (n,p), (n,d), (n,t) | `"n,p"`, `"n,d"`, `"n,t"` | 103, 104, 105 |
| (n,α) | `"n,a"`, `"n,alpha"` | 107 |
| inelastic scattering to an isomer | `"n,n'"` | 4 |
| fission | `"n,f"` | 18 |

Spaces and brackets are not important: `"n, 2n"` is the same as `"(n,2n)"`. Use an MT number for the other reactions:
`lib.reaction("Ni58", 28)` is (n,np).

```python
np_ = lib.reaction("Fe56", "n,p")
print(np_)
```

```text
Fe56(n,p) -> Mn56: 0.1133 b at 14.1 MeV, 0 b at 0.0253 eV (JEFF-4.0)
```

If the nuclide does not have the reaction, the error gives the reactions that it has:

```text
ValueError: Fe56 has no (n,f) in JEFF-4.0. It has: Fe56(n,x), Fe56(n,2n), Fe56(n,g), Fe56(n,p), Fe56(n,a), Fe56(n,2p)
```

### Values and averages

| Method or attribute | Gives |
|---|---|
| `at(energy)` | the cross section (b) at one energy: eV, or a text such as `"14 MeV"` |
| `average(spectrum)` | the mean cross section (b) in a spectrum: a name such as `"thermal"`, or a `core.Spectrum` |
| `energies`, `values` | the data: the group bounds (eV), and the value of each group (b): one value fewer than the energies |
| `states`, `products` | the final states (0 is the ground state, 1 the first isomer), and the product of each state: `"SINK"` if NIS does not follow it |
| `name`, `zai`, `mt` | `"Fe56(n,p)"`, the ZAI of the target and the MT number |

```python
print(f"{np_.at(14.1e6):.4f} b at 14.1 MeV")
for spectrum in ("thermal", "fission", "14 MeV"):
    print(f"{spectrum:8s} {np_.average(spectrum):.4g} b")
```

```text
0.1133 b at 14.1 MeV
thermal  0 b
fission  0.001106 b
14 MeV   0.114 b
```

The (n,p) reaction of Fe-56 has a threshold at about 3 MeV. Thus thermal neutrons do not cause it, and the
fission spectrum has only a small part above the threshold.

### Isomers and final states

Some reactions make a product in more than one state: Ag-109 (n,γ) makes Ag-110 and Ag-110m. The data has the total
cross section and the cross section to each state. NIS uses the total, and the states for the fractions.
`branching()` gives the fraction of each product in a spectrum:

```python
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

Give a state to get the part of one state only. State 0 is the ground state, 1 is the first isomer:

```python
to_isomer = lib.reaction("Ag109", "n,g", state=1)
print(f"{to_isomer.average('thermal'):.3f} b")      # the part of the cross section that makes Ag110m
```

```text
4.073 b
```

A product that NIS does not follow, for example an isomer with a very short half-life, goes to the ground state.

### Plot

`plot()` draws the cross section on log axes. It needs `matplotlib`, and returns the axes. A reaction with final
states has a line for the total and a line for each state.

```python
ax = lib.reaction("Au197", "n,g").plot()
ax.figure.savefig("au197.png")
```

![The Au-197 (n,γ) cross section, with its two final states](../images/api_cross_section.png)

Give `ax=` to draw more than one reaction on the same axes:

```python
ax = lib.reaction("Fe56", "n,p").plot()
lib.reaction("Ni58", "n,p").plot(ax=ax)
```

## The core data

A library also gives the core objects, for the core functions:

| Method | Gives |
|---|---|
| `lib.decay_mat()` | the decay matrix (with the spontaneous fission yields, if the library has them) |
| `lib.reaction_mat(spectrum)` | the reaction matrix for a spectrum (with the fission yields, if the library has them) |
| `lib.energy_data()` | the decay energy data, for `compute_activity` and `compute_decay_heat` |
| `lib.path(part)` | the file of a part, downloaded if necessary |

The library keeps the matrices in memory, so a second call is fast.
