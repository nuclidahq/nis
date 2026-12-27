# The nis program

`nis` does a calculation from an input file, with no Python. See [Install](../install.md#the-nis-program) to get it.

## Run it

Decay only:

```bash
nis --decay-data jeff4.dec --input examples/h3_halflife.inp
```

```text

nuclides
    H3 5.00518e+19
    He3 4.99482e+19

activity
    total 8.91617e+10

decay_heat
    total 8.15318e-05
    light_particle 8.15318e-05
    electromagnetic 0
    heavy_particle 0
```

The atoms are first, then the activity (Bq) and the decay heat (W). If the input has more than one step, this is given
for each step, with the time from the start and the flux.

If the input has a spectrum, give the cross sections too. Give the fission yields to make the fission products:

```bash
nis -d jeff4.dec -r jeff4.nisreac -y jeff4.nfy --sf-yields jeff4.sfy -i run.json
```

[Input files](input-files.md) gives the format of the input. The example inputs are in
[examples](https://github.com/nuclidahq/nis/tree/main/examples).

## Get the data files

`nis` does not download the nuclear data. There are two ways to get the files:

- Use `nispy.data.download` one time. See [Nuclear data](nuclear-data.md).
- Download the `.xz` files from the
  [nuclear data release](https://github.com/nuclidahq/nis/releases/tag/data-v1), and unpack them with `xz -d`.

## Make a cache of the cross sections

`nis` reads the nuclear data for each run. A cache of the cross sections makes this faster:

```bash
nis_cache --reaction-data jeff4.reac --output jeff4.nisreac
```

Then give `jeff4.nisreac` to `nis --reaction-data`. `nis` finds the type of the file from its contents.

## Options

| Option | Meaning |
|---|---|
| `-i`, `--input` | the input file, text or JSON. Always necessary |
| `-d`, `--decay-data` | the decay data. Necessary for a run |
| `-r`, `--reaction-data` | the cross sections, an ENDF file or a cache. Necessary if the input has a spectrum |
| `-y`, `--fission-yields` | the yields of neutron induced fission |
| `--sf-yields` | the yields of spontaneous fission |
| `-t`, `--threshold` | do not print nuclides with fewer atoms than this. Default: the `threshold` of a JSON input, or 10¹⁰ |
| `--check` | only check the input. No run, and no data files necessary |
| `--validate` | check the input, then run if it has no error |
| `--strict` | with `--check` or `--validate`: a warning stops the run too |
| `--high-flux` | with `--check` or `--validate`: a flux of more than this (n/m²/s) gives a warning. Default: 10¹⁹ |
| `--on-failure` | what to do if a step fails, see below |
| `--write-input` | write the input to this file, and do not run. JSON if the name ends in `.json`, else text |
| `-h`, `--help` | print the options |

The threshold changes only the list of nuclides. The activity and the decay heat always include all the nuclides.

By default, `nis` stops only for an input that gives an empty or wrong result with no message: no nuclides, an unknown
nuclide, two names of the same nuclide, atoms or a flux that are negative or `nan`, or a `dt` of 0. A negative `dt` is
possible: it goes back in time. `--check` and `--validate` give an error for it, because it is usually a mistake.

Use `--validate` for a new input. The warnings and the errors go to stderr. `--write-input` does not check the values.

The input can come from a pipe: `-i /dev/stdin` (Linux and macOS).

### If a step fails

| `--on-failure` | Effect |
|---|---|
| `keep` (default) | an error of the solver stops the run. A result with `nan` or `inf` is used as it is |
| `error` | stop with an error that gives the step. No output |
| `stop` | print the steps before the failed step, then stop with the error |
| `continue` | set the `nan` and `inf` atoms to 0, print a warning, and go on. If the solver fails, the same as `stop` |

### Exit codes

| Code | Meaning |
|---|---|
| 0 | the run is done |
| 1 | the run failed |
| 2 | the input has an error, or a warning with `--strict` |

An error in the options gives a different code, that is not 0.
