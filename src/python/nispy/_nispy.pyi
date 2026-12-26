from __future__ import annotations

from collections.abc import Callable, Iterator, Sequence
from enum import Enum
from typing import Any

import numpy as np
import numpy.typing as npt
import scipy.sparse

__version__: str

class zai:
    SINK_NAME: str
    @staticmethod
    def get_z(zai: int) -> int: ...
    @staticmethod
    def get_a(zai: int) -> int: ...
    @staticmethod
    def get_i(zai: int) -> int: ...
    @staticmethod
    def make(z: int, a: int, i: int) -> int: ...
    @staticmethod
    def decompose(zai: int) -> tuple[int, int, int]: ...
    @staticmethod
    def get_from_name(name: str) -> int: ...
    @staticmethod
    def get_name_from(zai: int) -> str: ...

class data:
    LIBRARIES: dict[str, list[str]]
    @staticmethod
    def ALL_ZAIS() -> list[int]: ...
    @staticmethod
    def ZAI_MAP() -> dict[int, int]: ...
    @staticmethod
    def download(library: str, parts: Sequence[str] | None = None, **kwargs: Any) -> dict[str, str]: ...
    @staticmethod
    def data_folder() -> Any: ...

class core:
    ALL_STATES: int
    FISSION_MT: int
    INELASTIC_MT: int
    ANYTHING_MT: int

    class DecayMode:
        rtyp: float
        branching_ratio: float
        final_state: int
        def __init__(self, rtyp: float = ..., branching_ratio: float = ..., final_state: int = ...) -> None: ...

    class DecayNuclide:
        half_life: float
        modes: list[core.DecayMode]
        light_particle: float
        electromagnetic: float
        heavy_particle: float
        decay_constant: float
        @property
        def is_stable(self) -> bool: ...
        @property
        def total_branching_ratio(self) -> float: ...
        def __init__(
            self,
            half_life: float = ...,
            modes: Sequence[core.DecayMode] = ...,
            light_particle: float = ...,
            electromagnetic: float = ...,
            heavy_particle: float = ...,
        ) -> None: ...

    class DecayData:
        def __getitem__(self, zai: int) -> core.DecayNuclide: ...
        def __setitem__(self, zai: int, value: core.DecayNuclide) -> None: ...
        def __contains__(self, zai: int) -> bool: ...
        def __len__(self) -> int: ...
        def __iter__(self) -> Iterator[int]: ...
        def keys(self) -> Any: ...
        def values(self) -> Any: ...
        def items(self) -> Any: ...

    class CrossSection:
        parent_zai: int
        mt_number: int
        energies: npt.NDArray[np.float64]
        values: npt.NDArray[np.float64]
        final_state: int
        product_za: int
        def __init__(
            self,
            parent_zai: int,
            mt_number: int,
            energies: Sequence[float] | npt.NDArray[np.float64],
            values: Sequence[float] | npt.NDArray[np.float64],
            final_state: int = ...,
            product_za: int = ...,
        ) -> None: ...

    class ReactionData:
        def __getitem__(self, index: int) -> core.CrossSection: ...
        def __len__(self) -> int: ...
        def __iter__(self) -> Iterator[core.CrossSection]: ...
        def append(self, item: core.CrossSection) -> None: ...
        def find(self, parent_zai: int, mt_number: int | None = None) -> list[core.CrossSection]: ...
        def remove_reactions(self, parent_zai: int, mt_number: int | None = None) -> None: ...

    class FissionYields:
        parent_zai: int
        energies: list[float]
        yields: list[dict[int, float]]
        def __init__(
            self,
            parent_zai: int = ...,
            energies: Sequence[float] = ...,
            yields: Sequence[dict[int, float]] = ...,
        ) -> None: ...

    class FissionYieldData:
        def __getitem__(self, zai: int) -> core.FissionYields: ...
        def __setitem__(self, zai: int, value: core.FissionYields) -> None: ...
        def __contains__(self, zai: int) -> bool: ...
        def __len__(self) -> int: ...
        def __iter__(self) -> Iterator[int]: ...

    class Spectrum:
        def __init__(self, x: Sequence[float], y: Sequence[float]) -> None: ...
        def x(self) -> list[float]: ...
        def y(self) -> list[float]: ...

    class TimeStep:
        dt: float
        flux: float | None
        def __init__(self, dt: float = ..., flux: float | None = None) -> None: ...

    class BasicModel:
        dt: float
        nuclides: dict[str, float]
        spectrum: core.Spectrum | None
        steps: list[core.TimeStep]
        def __init__(self) -> None: ...

    class ModelResult:
        nuclides: dict[str, float]
        def __init__(self) -> None: ...

    class DecayEnergyData:
        decay_constants: npt.NDArray[np.float64]
        light_particle: npt.NDArray[np.float64]
        electromagnetic: npt.NDArray[np.float64]
        heavy_particle: npt.NDArray[np.float64]
        def __init__(self) -> None: ...

    class DecayHeat:
        light_particle: float
        electromagnetic: float
        heavy_particle: float
        total: float
        def __init__(self) -> None: ...

    class FailureAction(Enum):
        Throw = ...
        Stop = ...
        Continue = ...
        Keep = ...

    class StepFailure:
        kind: Any
        step: int
        steps: int
        time_step: core.TimeStep
        not_finite: int
        message: str

    class Cram48Gradient:
        nt: npt.NDArray[np.float64]
        value: float
        d_n0: npt.NDArray[np.float64]
        d_mat: scipy.sparse.csc_matrix
        d_dt: float

    class StepsGradient:
        results: list[core.ModelResult]
        value: float
        d_n0: npt.NDArray[np.float64]
        d_decay_mat: scipy.sparse.csc_matrix
        d_reaction_mat: scipy.sparse.csc_matrix
        d_dt: npt.NDArray[np.float64]
        d_scale: npt.NDArray[np.float64]
        d_flux: npt.NDArray[np.float64]

    class ReactionGradient:
        d_spectrum: npt.NDArray[np.float64]
        d_xs_values: list[npt.NDArray[np.float64]]
        d_xs_scale: npt.NDArray[np.float64]

    class ModelGradient:
        steps: core.StepsGradient
        d_spectrum: npt.NDArray[np.float64]
        d_xs_values: list[npt.NDArray[np.float64]]
        d_xs_scale: npt.NDArray[np.float64]

    @staticmethod
    def decay_data_from_file(filename: str) -> core.DecayData: ...
    @staticmethod
    def decay_mat(
        decay_data: core.DecayData,
        sf_yields: core.FissionYieldData | None = None,
    ) -> scipy.sparse.csc_matrix: ...
    @staticmethod
    def decay_energy_data(decay_data: core.DecayData) -> core.DecayEnergyData: ...
    @staticmethod
    def decay_mat_from_file(
        filename: str,
        sf_yields: core.FissionYieldData | None = None,
    ) -> scipy.sparse.csc_matrix: ...
    @staticmethod
    def decay_energy_data_from_file(filename: str) -> core.DecayEnergyData: ...
    @staticmethod
    def reaction_data_from_file(filename: str) -> core.ReactionData: ...
    @staticmethod
    def write_reaction_cache(reaction_data: core.ReactionData, filename: str) -> None: ...
    @staticmethod
    def is_reaction_cache(filename: str) -> bool: ...
    @staticmethod
    def reaction_mat(
        reaction_data: core.ReactionData,
        spectrum: core.Spectrum,
        fission_yields: core.FissionYieldData | None = None,
    ) -> scipy.sparse.csc_matrix: ...
    @staticmethod
    def reaction_mat_from_file(
        filename: str,
        spectrum: core.Spectrum,
        fission_yields: core.FissionYieldData | None = None,
    ) -> scipy.sparse.csc_matrix: ...
    @staticmethod
    def reaction_mat_gradient(
        reaction_data: core.ReactionData,
        spectrum: core.Spectrum,
        d_reaction_mat: scipy.sparse.csc_matrix,
        fission_yields: core.FissionYieldData | None = None,
    ) -> core.ReactionGradient: ...
    @staticmethod
    def reaction_mat_pattern(
        reaction_data: core.ReactionData,
        fission_yields: core.FissionYieldData | None = None,
    ) -> scipy.sparse.csc_matrix: ...
    @staticmethod
    def fission_yields_from_file(filename: str) -> core.FissionYieldData: ...
    @staticmethod
    def fission_yield_energy_weights(energies: Sequence[float], energy: float) -> list[float]: ...
    @staticmethod
    def fission_yields_at_energy(yields: core.FissionYields, energy: float) -> dict[int, float]: ...
    @staticmethod
    def weighted_fission_yields(
        yields: core.FissionYields,
        bounds: Sequence[float],
        group_rates: Sequence[float],
    ) -> dict[int, float]: ...
    @staticmethod
    def expand_rtypes(rtyp: float) -> list[int]: ...
    @staticmethod
    def decay_products(parent_zai: int, rtyp: float, final_state: int = 0) -> tuple[int, list[int]]: ...
    @staticmethod
    def is_reaction_mt(mt_number: int) -> bool: ...
    @staticmethod
    def reaction_products(parent_zai: int, mt_number: int, final_state: int = 0) -> tuple[int, list[int]]: ...
    @staticmethod
    def collapse_cross_section(
        spectrum: core.Spectrum,
        xs_energies: Sequence[float],
        xs_values: Sequence[float],
    ) -> float: ...
    @staticmethod
    def convert_by_energy(spectrum: core.Spectrum, bounds: Sequence[float]) -> core.Spectrum: ...
    @staticmethod
    def convert_by_lethargy(spectrum: core.Spectrum, bounds: Sequence[float]) -> core.Spectrum: ...
    @staticmethod
    def filter_nuclides(result: core.ModelResult, threshold: float) -> core.ModelResult: ...
    @staticmethod
    def compute_activities(
        energy_data: core.DecayEnergyData,
        inventory: npt.NDArray[np.float64],
    ) -> npt.NDArray[np.float64]: ...
    @staticmethod
    def compute_activity(energy_data: core.DecayEnergyData, inventory: npt.NDArray[np.float64]) -> float: ...
    @staticmethod
    def compute_decay_heat(energy_data: core.DecayEnergyData, inventory: npt.NDArray[np.float64]) -> core.DecayHeat: ...
    @staticmethod
    def vector_from_inventory(inventory: dict[str, float]) -> npt.NDArray[np.float64]: ...
    @staticmethod
    def solver_cram48(
        mat: scipy.sparse.csc_matrix,
        n0: npt.NDArray[np.float64],
        dt: float,
    ) -> npt.NDArray[np.float64]: ...
    @staticmethod
    def solver_cram48_gradient(
        mat: scipy.sparse.csc_matrix,
        n0: npt.NDArray[np.float64],
        dt: float,
        weights: npt.NDArray[np.float64],
    ) -> core.Cram48Gradient: ...
    @staticmethod
    def reachable_indices(mat: scipy.sparse.csc_matrix, n0: npt.NDArray[np.float64]) -> list[int]: ...
    @staticmethod
    def solve_reachable(
        mat: scipy.sparse.csc_matrix,
        n0: npt.NDArray[np.float64],
        dt: float,
        solver: Callable[..., npt.NDArray[np.float64]],
    ) -> npt.NDArray[np.float64]: ...
    @staticmethod
    def compute_inventory(
        model: core.BasicModel,
        mat: scipy.sparse.csc_matrix,
        solver: Callable[..., npt.NDArray[np.float64]] = ...,
    ) -> core.ModelResult: ...
    @staticmethod
    def compute_steps(
        model: core.BasicModel,
        decay_mat: scipy.sparse.csc_matrix,
        reaction_mat: scipy.sparse.csc_matrix | None = None,
        spectrum_total: float | None = None,
        solver: Callable[..., npt.NDArray[np.float64]] = ...,
        on_failure: Callable[[core.StepFailure], core.FailureAction] | None = None,
    ) -> list[core.ModelResult]: ...
    @staticmethod
    def compute_steps_gradient(
        model: core.BasicModel,
        decay_mat: scipy.sparse.csc_matrix,
        reaction_mat: scipy.sparse.csc_matrix,
        weights: npt.NDArray[np.float64],
        spectrum_total: float | None = None,
        reachable_only: bool = False,
    ) -> core.StepsGradient: ...
    @staticmethod
    def compute_model_gradient(
        model: core.BasicModel,
        decay_mat: scipy.sparse.csc_matrix,
        reaction_data: core.ReactionData,
        weights: npt.NDArray[np.float64],
        fission_yields: core.FissionYieldData | None = None,
        spectrum_total: float | None = None,
        reachable_only: bool = False,
        reaction_pattern: scipy.sparse.csc_matrix | None = None,
    ) -> core.ModelGradient: ...
    @staticmethod
    def time_steps(model: core.BasicModel) -> list[core.TimeStep]: ...
    @staticmethod
    def flux_scale(step: core.TimeStep, spectrum_total: float) -> float: ...
    @staticmethod
    def model_from_json(text: str) -> tuple[core.BasicModel, float | None]: ...
    @staticmethod
    def model_to_json(model: core.BasicModel, threshold: float | None = None) -> str: ...
    @staticmethod
    def model_from_text(text: str) -> core.BasicModel: ...
    @staticmethod
    def model_to_text(model: core.BasicModel) -> str: ...
    @staticmethod
    def read_input_file(filename: str) -> tuple[core.BasicModel, float | None]: ...
    @staticmethod
    def write_input_file(model: core.BasicModel, filename: str, threshold: float | None = None) -> None: ...
    @staticmethod
    def check_input(model: core.BasicModel, high_flux: float = ...) -> list[Any]: ...
