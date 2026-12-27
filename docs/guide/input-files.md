# Input files

An input file has the atoms at the start, the time steps and the spectrum. There are two formats: JSON and text. `nis`
finds the format from the file: JSON starts with `{`.

## JSON

```json
{
  "nuclides": {"Co59": 1e22},
  "steps": [{"dt": 3600, "flux": 1e14}, {"dt": 60, "flux": 0}],
  "spectrum": {"energies": [1e-5, 1, 2e7], "values": [0.5, 2.5]},
  "threshold": 1e10
}
```

| Key | Meaning | Necessary |
|---|---|---|
| `nuclides` | the atoms of each nuclide at the start | yes |
| `steps` | the steps, in order. `dt` is in s, `flux` is in n/m²/s | yes |
| `spectrum` | `energies`: the group bounds in eV, from low to high. `values`: one for each group, in n/cm²/s | only for an irradiation |
| `threshold` | do not print nuclides with fewer atoms than this | no |

A key that is given two times is an error.

A step with a `flux` of 0 is cooling. A step with no `flux` uses the spectrum as it is given.
[Irradiation and cooling](irradiation.md#the-steps) gives more information.

## Text

The same input in the text format:

```text
# Co59, 1 hour of irradiation, then 1 minute of cooling
dt 3600 1e14
dt 60 0

nuclides
    Co59 1e22

spectrum
    1e-5 1 2e7
    0.5 2.5
```

- There is one `dt` line for each step: the length in s, then the flux in n/m²/s. The flux is optional.
- `spectrum` has two lines: the group bounds, then the values. Each must be on one line.
- The text after a `#` is a comment.
- A block ends at an empty line, at a line with only spaces, or at a comment. Do not put them in a block.
- The indent of the lines is optional, and the line ends of Windows are correct too.
- A line that is not one of these, or a number in an incorrect format (for example `1D20`), is an error, and NIS does not
  run. NIS does not ignore a line.
- A nuclide or a spectrum that is given two times is an error.
- The text format has no threshold.

## Check and change a file

```bash
nis -i run.json --check                    # check the input, no run
nis -i run.json --write-input run.inp      # JSON to text
nis -i run.inp --write-input run.json      # text to JSON
```

## Input files in Python

`nispy` reads and writes the same files as `nis`:

```python
import nispy as nis

core = nis.core

model = core.BasicModel()
model.nuclides = {"Co59": 1e22}
model.spectrum = core.Spectrum([1e-5, 1.0, 2e7], [0.5, 2.5])
model.steps = [core.TimeStep(3600.0, 1e14), core.TimeStep(60.0, 0.0)]

core.write_input_file(model, "run.json", threshold=1e10)     # JSON, because the name ends in .json
core.write_input_file(model, "run.inp")                      # text

model, threshold = core.read_input_file("run.json")
```

`threshold` is `None` if the file has none. For text in memory, use `model_from_json`, `model_to_json`,
`model_from_text` and `model_to_text`.
