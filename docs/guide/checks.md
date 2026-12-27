# Checks and failures

## Check a model

`compute_steps` gives a warning for an unknown nuclide and for two names of the same nuclide, but it does not check all
of the model. `check_input` finds the
usual errors before a run:

```python
import nispy as nis

core = nis.core
model = core.BasicModel()
model.nuclides = {"U-235": 1e20}
model.steps = [core.TimeStep(3600.0, 1e20)]

for level, message in core.check_input(model):
    print(f"{level}: {message}")
```

```text
error: Unknown nuclide "U-235" (write it as e.g. Co60 or Ag110m).
warning: Step 1: the flux 1e+20 n/m^2/s (1e+16 n/cm^2/s) is very high, more than 1e+19 n/m^2/s. Check the units: the flux of a step is in n/m^2/s, the spectrum is in n/cm^2/s.
error: A step has a flux, so the input needs a spectrum.
```

- An **error** means that the result cannot be correct. Examples: an unknown nuclide, negative atoms, a step of 0 s, a
  flux with no spectrum, energies that do not go up.
- A **warning** means that the input is possible, but unusual. Example: a flux of more than 10¹⁹ n/m²/s.
  `check_input(model, high_flux=...)` changes this limit.

An empty list means that the check found no problem.

## When a step fails

A step can fail in two ways: the solver gives an error, or it gives atoms that are not a number (`nan` or `inf`).
By default, NIS raises the error of the solver, and uses a `nan` or `inf` result as it is.

To do something different, give a function to `on_failure`. It gets a `StepFailure`, and returns a `FailureAction`:

```python
def on_failure(failure):
    print(failure.message)
    return core.FailureAction.Stop

model = core.BasicModel()
model.nuclides = {"H3": 1e20}
model.steps = [core.TimeStep(3600.0)]
decay_mat = core.decay_mat(core.DecayData())
results = core.compute_steps(model, decay_mat, on_failure=on_failure)
```

| Action | Effect |
|---|---|
| `Throw` | raise a `RuntimeError` that gives the step |
| `Stop` | return the results of the steps before the failed step |
| `Continue` | set the `nan` and `inf` atoms to 0, and go on |
| `Keep` | use the result as it is, and go on |

If the solver gives an error, there is no result to use. Then `Continue` and `Keep` are the same as `Throw`.

With `Stop`, `results` has fewer items than `model.steps`.
