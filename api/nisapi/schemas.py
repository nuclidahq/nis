"""The data of the API: the input of a run, its result, and the run as the API gives it."""

from datetime import datetime
from typing import Literal, Optional

from pydantic import BaseModel, ConfigDict, Field, FiniteFloat, model_validator

# limits, so that one run can not use all the memory or the time of a worker
MAX_NUCLIDES = 5000
MAX_STEPS = 1000
MAX_GROUPS = 5000
MAX_NAME_LENGTH = 20
# the largest request body in bytes
MAX_BODY = 2_000_000

Status = Literal["queued", "running", "done", "failed"]


class Spectrum(BaseModel):
    """The neutron flux in n/cm^2/s per group. The flux of a step scales it, so it gives only the shape."""
    model_config = ConfigDict(extra="forbid")

    energies: list[FiniteFloat] = Field(min_length=2, max_length=MAX_GROUPS + 1,
                                        description="the group bounds in eV, ascending (one more than values)")
    values: list[FiniteFloat] = Field(min_length=1, max_length=MAX_GROUPS,
                                      description="the flux of each group in n/cm^2/s")

    @model_validator(mode="after")
    def check(self):
        if len(self.energies) != len(self.values) + 1:
            raise ValueError(f"energies must have one more value than values "
                             f"({len(self.energies)} energies, {len(self.values)} values)")
        if any(b <= a for a, b in zip(self.energies, self.energies[1:])):
            raise ValueError("energies must be ascending")
        if any(e < 0 for e in self.energies):
            raise ValueError("energies must not be negative")
        if any(v < 0 for v in self.values):
            raise ValueError("values must not be negative")
        if sum(self.values) <= 0:
            raise ValueError("the total of values must be more than 0")
        return self


class Step(BaseModel):
    """One time step. A flux of 0 is a cooling step. No flux uses the spectrum as it is given."""
    model_config = ConfigDict(extra="forbid")

    dt: FiniteFloat = Field(gt=0, description="the length of the step in s")
    flux: Optional[FiniteFloat] = Field(None, ge=0, description="the total flux in n/m^2/s")


class RunInput(BaseModel):
    """The input of a run: the nuclides at the start, the time steps, and the neutron spectrum."""
    model_config = ConfigDict(extra="forbid")

    nuclides: dict[str, FiniteFloat] = Field(min_length=1, max_length=MAX_NUCLIDES,
                                             description="the number of atoms of each nuclide at the start, e.g. {\"Co59\": 1e24}")
    steps: list[Step] = Field(min_length=1, max_length=MAX_STEPS)
    spectrum: Optional[Spectrum] = Field(None, description="needed for irradiation, not for decay only")
    threshold: FiniteFloat = Field(1e10, ge=0, description="the result gives only the nuclides with at least this number of atoms")

    @model_validator(mode="after")
    def check(self):
        if any(n < 0 for n in self.nuclides.values()):
            raise ValueError("the number of atoms must not be negative")
        if self.spectrum is None and any(s.flux for s in self.steps):
            raise ValueError("a step with a flux needs a spectrum")
        return self


class RunCreate(BaseModel):
    """A new run."""
    model_config = ConfigDict(extra="forbid")

    name: Optional[str] = Field(None, max_length=200)
    input: RunInput


class DecayHeat(BaseModel):
    total: float
    light_particle: float
    electromagnetic: float
    heavy_particle: float


class StepResult(BaseModel):
    step: int = Field(description="the number of the step, from 1")
    time: float = Field(description="the time at the end of the step, from the start, in s")
    dt: float
    flux: float = Field(description="the total flux of the step in n/m^2/s")
    nuclides: dict[str, float] = Field(description="the atoms of each nuclide over the threshold")
    activity: float = Field(description="the total activity in Bq (all the nuclides)")
    decay_heat: DecayHeat = Field(description="the decay heat in W (all the nuclides)")


class RunResult(BaseModel):
    steps: list[StepResult]
    elapsed: float = Field(description="the time of the calculation in s")


class RunSummary(BaseModel):
    id: str
    name: Optional[str]
    library: str
    status: Status
    created_at: datetime
    started_at: Optional[datetime]
    finished_at: Optional[datetime]
    error: Optional[str]


class Run(RunSummary):
    input: RunInput
    result: Optional[RunResult]


class RunList(BaseModel):
    runs: list[RunSummary]
    total: int
    limit: int
    offset: int


class Library(BaseModel):
    label: str
    decay: Optional[str]
    reactions: Optional[str]
    yields: Optional[str]
    has_reaction_data: bool
    has_fission_yields: bool
    has_sf_yields: bool
    nis_version: str
    api_version: str
    workers: int


class User(BaseModel):
    id: int
    login: str = Field(description="the GitHub login")
    name: Optional[str]
    avatar_url: Optional[str]
    created_at: datetime
    max_active_runs: int = Field(description="the most queued and running runs at the same time (0: no limit)")
    max_runs_per_day: int = Field(description="the most new runs in 24 hours, also the deleted ones (0: no limit)")
    max_runs_per_month: int = Field(description="the most new runs in the calendar month (UTC), also the deleted "
                                                "ones (0: no limit)")
    max_stored_runs: int = Field(description="the most runs in the database (0: no limit)")
    active_runs: int
    runs_last_day: int
    runs_this_month: int
    month_ends_at: datetime = Field(description="the time (UTC) when the count of the month starts again")
    stored_runs: int


class KeyCreate(BaseModel):
    model_config = ConfigDict(extra="forbid")

    name: str = Field(min_length=1, max_length=200, description="what the key is for, e.g. my laptop")
    expires_in_days: Optional[int] = Field(None, ge=1, le=3650, description="none: the key does not expire")


class Key(BaseModel):
    id: str
    name: Optional[str]
    created_at: datetime
    expires_at: Optional[datetime]
    last_used_at: Optional[datetime]


class KeyCreated(Key):
    token: str = Field(description="the API key: keep it, the API does not show it again. "
                                   "Give it in the header Authorization: Bearer <token>")
