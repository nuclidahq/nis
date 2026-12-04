"""The calculation of a run. It runs in the worker processes, which read the nuclear data one time when they start.

A run in a separate process does not stop the API, and if NIS stops the process (e.g. no memory), the API continues.
"""

import logging
import time
from dataclasses import dataclass
from typing import Optional

import pynis

from .config import Settings
from .schemas import RunInput
from .store import Store

log = logging.getLogger("nisapi.worker")
core = pynis.core


class InputError(ValueError):
    """An input that NIS can not run. The message is for the user."""


# ---- nuclide names (also used by the API process to check an input before it is queued) ----

_ALL_ZAIS = None


def canonical_nuclides(nuclides: dict) -> dict:
    """The nuclides with the names of NIS (e.g. co60 -> Co60). InputError for a name that NIS does not know."""
    global _ALL_ZAIS
    if _ALL_ZAIS is None:
        _ALL_ZAIS = frozenset(pynis.data.ALL_ZAIS())
    out, unknown = {}, []
    for name, atoms in nuclides.items():
        zai = pynis.zai.get_from_name(name) if name.strip() else -1
        canonical = pynis.zai.get_name_from(zai) if zai in _ALL_ZAIS else None
        # get_from_name reads some wrong names as another nuclide (e.g. Co-60), so the name must come back the same
        if canonical is None or canonical.lower() != name.strip().lower():
            unknown.append(name)
            continue
        if canonical in out:
            raise InputError(f"{canonical} is in the nuclides two times")
        out[canonical] = atoms
    if unknown:
        raise InputError(f"unknown nuclides: {', '.join(unknown[:20])}{' ...' if len(unknown) > 20 else ''} "
                         f"(use names like Co60, or Co60m for an isomer)")
    return out


# ---- the nuclear data ----

@dataclass
class NisData:
    decay_mat: object
    energy_data: object
    reaction_data: Optional[object]
    fission_yields: Optional[object]


def load_data(settings: Settings) -> NisData:
    if settings.decay_data is None:
        raise RuntimeError("no decay data: set NIS_DATA_DIR or NIS_DECAY_DATA")
    start = time.perf_counter()
    sf_yields = core.fission_yields_from_file(str(settings.sf_yields)) if settings.sf_yields else None
    decay_data = core.decay_data_from_file(str(settings.decay_data))
    data = NisData(
        decay_mat=core.decay_mat(decay_data, sf_yields),
        energy_data=core.decay_energy_data(decay_data),
        reaction_data=core.reaction_data_from_file(str(settings.reaction_data)) if settings.reaction_data else None,
        fission_yields=core.fission_yields_from_file(str(settings.fission_yields)) if settings.fission_yields else None,
    )
    log.info("nuclear data read in %.1f s", time.perf_counter() - start)
    return data


# ---- the calculation ----

def calculate(data: NisData, run: RunInput) -> dict:
    """The result of a run (a dict of RunResult), the same as the nis program gives."""
    start = time.perf_counter()
    model = core.BasicModel()
    model.nuclides = canonical_nuclides(run.nuclides)
    model.steps = [core.TimeStep(s.dt, s.flux) for s in run.steps]
    model.dt = run.steps[0].dt

    reaction_mat, spectrum_total = None, 0.0
    if run.spectrum is not None:
        if data.reaction_data is None:
            raise InputError("this library has no reaction data: give no spectrum (decay only)")
        spectrum = core.Spectrum(run.spectrum.energies, run.spectrum.values)
        model.spectrum = spectrum
        reaction_mat = core.reaction_mat(data.reaction_data, spectrum, data.fission_yields)
        spectrum_total = sum(run.spectrum.values)

    results = core.compute_steps(model, data.decay_mat, reaction_mat, spectrum_total if reaction_mat is not None else None)

    steps, t = [], 0.0
    for i, (step, result) in enumerate(zip(run.steps, results), start=1):
        t += step.dt
        inventory = core.vector_from_inventory(result.nuclides)
        heat = core.compute_decay_heat(data.energy_data, inventory)
        steps.append({
            "step": i,
            "time": t,
            "dt": step.dt,
            # no flux: the spectrum as it is given (n/cm^2/s to n/m^2/s), as the nis program
            "flux": step.flux if step.flux is not None else spectrum_total * 1e4,
            "nuclides": {k: v for k, v in sorted(result.nuclides.items()) if v >= run.threshold},
            "activity": core.compute_activity(data.energy_data, inventory),
            "decay_heat": {"total": heat.total, "light_particle": heat.light_particle,
                           "electromagnetic": heat.electromagnetic, "heavy_particle": heat.heavy_particle},
        })
    return {"steps": steps, "elapsed": time.perf_counter() - start}


# ---- the worker process ----

_data: Optional[NisData] = None
_store: Optional[Store] = None


def init(settings: Settings):
    """The initializer of a worker process: read the data one time."""
    global _data, _store
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    _store = Store(settings.database_url)
    _data = load_data(settings)


def execute(run_id: str):
    """Do one queued run, and write its result or its error to the database."""
    run = _store.start(run_id)
    if run is None:
        return  # deleted, or done by another worker
    try:
        result = calculate(_data, RunInput.model_validate(run))
    except InputError as e:
        _store.finish(run_id, error=str(e))
    except Exception as e:  # an error of NIS: keep the worker
        log.exception("run %s failed", run_id)
        _store.finish(run_id, error=f"internal error: {type(e).__name__}: {e}")
    else:
        _store.finish(run_id, result=result)
