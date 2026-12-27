"""
Run the cases of a benchmark with NIS. Two engines give the same results:

    nispy   the python bindings, in this process. The nuclear data is read one time for all the cases.
    nis     the nis program, one run of the deck (<case>.inp) for each case.

Each run gives, at the end of each step, the decay heat (W, total and by type) and the activity (Bq). For a
case with cross sections, nispy also gives, for each step with a flux, the spectrum-averaged cross section (cm2) of
each (target, product, all_states) of the case: the rate from the target to the product in the reaction matrix of the
spectrum, over the total of the spectrum. This is the sum of all the reactions of the target that make the product
(and with all_states, its isomers too). A product with a half-life below FAST_DECAY_S is followed to its decay
products, as no measurement can see it: B10(n,t) makes Be8, and so 2 He4.

A cross section at an incident energy E (a measurement with energies_ev) is the same, with the spectrum of one narrow
group around E (E * (1 -/+ ENERGY_WIDTH)). The reaction data has group-wise (histogram) cross sections, so this is
the value of the group that has E. These values are in the attribute at_energy of the results of the case.

With uncertainty (an Uncertainty), each step also has the standard deviation of the decay heat and of the activity,
from the uncertainties of the nuclear data (nispy.uncertainty, or the uncertainty section of the deck), as
"<quantity>_std". The cases with a fission source (a fission pulse) and the cross sections have none yet.
"""

import multiprocessing
import os
import re
import struct
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from .format import Case

# NIS result names -> quantities of the format
_HEAT_PARTS = {"total": "decay_heat", "light_particle": "beta_heat",
               "electromagnetic": "gamma_heat", "heavy_particle": "alpha_heat"}


@dataclass
class NuclearData:
    decay: Path
    reaction: Path = None
    fission_yields: Path = None
    sf_yields: Path = None


@dataclass
class Uncertainty:
    """How to propagate the uncertainties of the nuclear data (see nispy.uncertainty)."""
    # "linear" or "monte-carlo"
    method: str = "linear"
    samples: int = 500
    # None: a random seed for each case (bench.py gives one random seed for all the cases)
    seed: int = None
    # relative standard deviation of the flux of all the irradiation steps
    flux: float = 0.0
    # relative standard deviation of each reaction that is not in reaction_file
    default_reaction: float = 0.0
    # CSV: target,mt,relative_uncertainty[,product]
    reaction_file: Path = None
    # 0 is all the cores
    threads: int = 0


def read_reaction_uncertainties(path: Path) -> list:
    """The CSV file of reaction uncertainties (target,mt,relative_uncertainty[,product]) as a list of
    nispy.uncertainty.ReactionCovariance. The nis program does the same checks on the reaction lines of the deck:
    a line that is not correct raises ValueError with the line number."""
    import nispy as nis
    return nis.uncertainty.read_reaction_uncertainties(str(path))


# the header of a reaction cache, as src/nis/endf/reaction_cache.cpp writes it
_CACHE_MAGIC = b"NISREAC\0"
_CACHE_VERSION = 2


def _cache_version(path: Path):
    """The version of the reaction cache, or None if the file is not a cache."""
    try:
        with open(path, "rb") as f:
            header = f.read(len(_CACHE_MAGIC) + 4)
    except OSError:
        return None
    if len(header) < len(_CACHE_MAGIC) + 4 or not header.startswith(_CACHE_MAGIC):
        return None
    return struct.unpack("=I", header[len(_CACHE_MAGIC):])[0]


def reaction_cache(reaction_data: Path, nis_cache: Path = None) -> Path:
    """The reaction cache to use for the reaction data.

    If the reaction data is a cache, it is used as it is. Else the cache is <reaction data>.nisreac,
    and it is made first if it does not exist, is older than the reaction data, or is of another version.
    It is made with the nis_cache program if one is given, else with the python bindings."""
    reaction_data = Path(reaction_data)
    if _cache_version(reaction_data) is not None:
        return reaction_data
    cache = reaction_data.with_suffix(".nisreac")
    if (_cache_version(cache) == _CACHE_VERSION
            and cache.stat().st_mtime >= reaction_data.stat().st_mtime):
        return cache

    print(f"making the reaction cache {cache}", file=sys.stderr)
    start = time.time()
    # write to a temporary file first, so a stopped run does not leave half a cache
    temporary = cache.with_suffix(".nisreac.tmp")
    if nis_cache is not None and Path(nis_cache).exists():
        subprocess.run([str(nis_cache), "-r", str(reaction_data), "-o", str(temporary)], check=True,
                       stdout=subprocess.DEVNULL)
    else:
        import nispy as nis
        nis.core.write_reaction_cache(nis.core.reaction_data_from_file(str(reaction_data)), str(temporary))
    os.replace(temporary, cache)
    print(f"reaction cache made in {time.time() - start:.1f} s", file=sys.stderr)
    return cache


# ---------------------------------------------------------------- nispy

class _NispyData:
    def __init__(self, data: NuclearData, uncertainty: Uncertainty = None, jobs: int = 1):
        import nispy as nis
        self.nis = nis
        self.fission_yields = nis.core.fission_yields_from_file(str(data.fission_yields)) if data.fission_yields else None
        self.sf_yields = nis.core.fission_yields_from_file(str(data.sf_yields)) if data.sf_yields else None
        self.decay_data = nis.core.decay_data_from_file(str(data.decay))
        self.decay_mat = nis.core.decay_mat(self.decay_data, self.sf_yields)
        self.energy_data = nis.core.decay_energy_data(self.decay_data)
        self.reaction_data = nis.core.reaction_data_from_file(str(data.reaction)) if data.reaction else None
        # energy (eV) -> the reaction matrix of a narrow group at that energy (see energy_cross_sections)
        self.energy_mats = {}
        self.uncertainty = uncertainty
        self.uncertainty_options = None
        self.reaction_covariances = None
        if uncertainty is not None:
            options = nis.uncertainty.Options()
            options.samples = uncertainty.samples
            options.seed = uncertainty.seed
            options.flux_uncertainty = uncertainty.flux
            options.default_reaction_uncertainty = uncertainty.default_reaction
            # the cases run in parallel, so one thread each
            options.threads = 1 if jobs > 1 else uncertainty.threads
            # only the activity and the decay heat are needed
            options.threshold = 1e300
            self.uncertainty_options = options
            if uncertainty.reaction_file:
                self.reaction_covariances = read_reaction_uncertainties(uncertainty.reaction_file)


def _with_source(mat, yields: dict, rate: float):
    """The matrix with one more nuclide at the end, the source: it does not decay, and makes rate * yield atoms/s
    of each fission product (yields: index -> yield). With 1 atom of the source, the solve adds the products of a
    constant fission rate to the inventory."""
    import scipy.sparse as sp
    size = mat.shape[0]
    columns = list(yields)
    row = sp.csr_matrix(([rate * yields[c] for c in columns], ([0] * len(columns), columns)), shape=(1, size + 1))
    return sp.vstack([sp.hstack([mat, sp.csr_matrix((size, 1))]), row]).tocsc()


def _index(nis, nuclide: str) -> int:
    """The index of a nuclide in the inventory vector."""
    import numpy as np
    vector = nis.core.vector_from_inventory({nuclide: 1.0})
    if not vector.any():
        raise RuntimeError(f"NIS does not track the nuclide {nuclide}")
    return int(np.argmax(vector))


def _states(nis, product: str, all_states: bool) -> list:
    """The indices of the product: its ground state and the isomers that NIS tracks, or only the one named."""
    if not all_states:
        return [_index(nis, product)]
    names = [product] + [product + s for s in "mn" if nis.core.vector_from_inventory({product + s: 1.0}).any()]
    return [_index(nis, n) for n in names]


# a product with a shorter half-life decays at once (Be8: 7e-17 s), so its decay products are made in its place
FAST_DECAY_S = 1e-9


def production_rates(reaction_mat, target: int, decay_mat=None) -> dict:
    """index -> the rate at which the target makes it: the row of the target in the reaction matrix, without the
    target itself and the sink. With the decay matrix, the rate to a nuclide with a half-life below FAST_DECAY_S
    goes to its decay products (with their branching ratios and multiplicities)."""
    import math
    row = reaction_mat.getrow(target).tocoo()
    size = min(reaction_mat.shape[0] - 1, decay_mat.shape[0] - 1 if decay_mat is not None else reaction_mat.shape[0])
    rates = {int(i): float(v) for i, v in zip(row.col, row.data) if i != target and i < size and v > 0}
    if decay_mat is None:
        return rates
    decay = decay_mat.tocsr()
    fast = math.log(2) / FAST_DECAY_S
    for _ in range(100):
        pending = [i for i in rates if -decay[i, i] > fast]
        if not pending:
            return rates
        for i in pending:
            rate, constant = rates.pop(i), -decay[i, i]
            daughters = decay.getrow(i).tocoo()
            for k, v in zip(daughters.col, daughters.data):
                if k != i and k < size and v > 0:
                    rates[int(k)] = rates.get(int(k), 0.0) + rate * v / constant
    raise RuntimeError("the fast decays do not end")


def cross_sections(nis, reaction_mat, spectrum_total: float, reactions: list, decay_mat=None) -> dict:
    """(target, product, all_states) -> the spectrum-averaged cross section in cm2. The reaction matrix has the
    rate from each parent (row) to each product (column) for the spectrum as it is, so this is the rate over the
    total of the spectrum. With the decay matrix, the fast decays are followed (see production_rates)."""
    results = {}
    for target, product, all_states in reactions:
        rates = production_rates(reaction_mat, _index(nis, target), decay_mat)
        results[(target, product, all_states)] = sum(rates.get(i, 0.0)
                                                     for i in _states(nis, product, all_states)) / spectrum_total
    return results


# the relative half width of the narrow group for a cross section at an energy
ENERGY_WIDTH = 1e-4


class CaseResults(list):
    """The results at the end of each step (a list), and at_energy: (target, product, all_states, energy in eV) ->
    the cross section (cm2) at that incident energy, for the measurements with energies_ev."""

    def __init__(self, steps=(), at_energy: dict = None):
        super().__init__(steps)
        self.at_energy = at_energy or {}

    def __reduce__(self):
        # so it can come back from a worker process
        return CaseResults, (list(self), self.at_energy)


def energy_cross_sections(case: Case, d: "_NispyData") -> dict:
    """(target, product, all_states, energy) -> the cross section (cm2) at each energy of the measurements with
    energies_ev. One reaction matrix for each energy, kept for the next cases (the same energies come again)."""
    nis = d.nis
    out = {}
    for m in case.measurements:
        if m.energies_ev is None:
            continue
        if d.reaction_data is None:
            raise RuntimeError(f"{case.name}: the case has cross sections, so it needs reaction data")
        for energy in m.energies_ev:
            if energy not in d.energy_mats:
                if len(d.energy_mats) >= 256:
                    d.energy_mats.pop(next(iter(d.energy_mats)))
                bounds = [energy * (1 - ENERGY_WIDTH), energy * (1 + ENERGY_WIDTH)]
                d.energy_mats[energy] = nis.core.reaction_mat(d.reaction_data, nis.core.Spectrum(bounds, [1.0]),
                                                              d.fission_yields)
            reaction = (m.target, m.product, m.all_states)
            out[reaction + (energy,)] = cross_sections(nis, d.energy_mats[energy], 1.0, [reaction],
                                                      d.decay_mat)[reaction]
    return out


def _inventory_from_vector(nis, vector) -> dict:
    zais = nis.data.ALL_ZAIS()
    return {nis.zai.get_name_from(zais[i]): float(v) for i, v in enumerate(vector[:len(zais)]) if v > 0}


def _run_nispy(case: Case, d: _NispyData) -> list:
    nis = d.nis
    source_yields = None
    if case.fission_source is not None:
        if d.fission_yields is None:
            raise RuntimeError(f"{case.name}: the case has a fission source, so it needs --fission-yields")
        from .pulse import pulse_inventory
        source_yields = pulse_inventory(d.fission_yields, case.fission_source["nuclide"],
                                        case.fission_source["neutron_energy_ev"])
    reaction_mat, spectrum_total = None, None
    if case.spectrum is not None and any(flux > 0 for _, flux in case.steps):
        if d.reaction_data is None:
            raise RuntimeError(f"{case.name}: the case has a flux, so it needs reaction data")
        bounds, values = case.spectrum
        reaction_mat = nis.core.reaction_mat(d.reaction_data, nis.core.Spectrum(bounds, values), d.fission_yields)
        spectrum_total = sum(values)
    reactions = [(m.target, m.product, m.all_states) for m in case.measurements
                 if m.quantity == "cross_section" and m.energies_ev is None]
    # the same spectrum in all the steps, so the same cross sections
    case_cross_sections = cross_sections(nis, reaction_mat, spectrum_total, reactions, d.decay_mat) if reactions else None

    matrices = {}
    nuclides = dict(case.atoms)
    if source_yields is not None and case.fission_source["fissions_at_start"] > 0:
        for name, y in source_yields.items():
            nuclides[name] = nuclides.get(name, 0.0) + case.fission_source["fissions_at_start"] * y
    # the index of each fission product in the inventory vector
    source_index = None
    if source_yields is not None:
        import numpy as np
        source_index = {n: int(np.argmax(nis.core.vector_from_inventory({n: 1.0}))) for n in source_yields}
        source_index = {n: (i, source_yields[n]) for n, i in source_index.items()}
    results = []
    for (dt, flux), rate in zip(case.steps, case.step_fission_rates()):
        if flux not in matrices:
            # the same as solver::flux_scale: the spectrum is in n/cm2/s and its total is the step flux
            matrices[flux] = d.decay_mat if flux == 0 else d.decay_mat + reaction_mat * (flux * 1e-4 / spectrum_total)
        if rate > 0:
            import numpy as np
            mat = _with_source(matrices[flux], dict(source_index.values()), rate)
            n0 = np.append(nis.core.vector_from_inventory(nuclides), 1.0)
            nuclides = _inventory_from_vector(nis, nis.core.solver_cram48(mat, n0, dt))
        else:
            model = nis.core.BasicModel()
            model.nuclides = nuclides
            model.dt = dt
            nuclides = nis.core.compute_inventory(model, matrices[flux], nis.core.solver_cram48).nuclides
        inventory = nis.core.vector_from_inventory(nuclides)
        heat = nis.core.compute_decay_heat(d.energy_data, inventory)
        result = {quantity: getattr(heat, part) for part, quantity in _HEAT_PARTS.items()}
        result["activity"] = nis.core.compute_activity(d.energy_data, inventory)
        if case_cross_sections is not None and flux > 0:
            result["cross_section"] = case_cross_sections
        results.append(result)
    if d.uncertainty is not None and case.fission_source is None:
        _add_uncertainties(case, d, results)
    return CaseResults(results, energy_cross_sections(case, d))


# the parts of a step of the uncertainty propagation -> the quantities of the format
_UNCERTAINTY_PARTS = {"heat": "decay_heat", "heat_light_particle": "beta_heat",
                      "heat_electromagnetic": "gamma_heat", "heat_heavy_particle": "alpha_heat",
                      "activity": "activity"}


def _add_uncertainties(case: Case, d: _NispyData, results: list) -> None:
    """Adds "<quantity>_std" (the standard deviation from the nuclear data) to the result of each step."""
    nis = d.nis
    model = nis.core.BasicModel()
    model.nuclides = dict(case.atoms)
    if case.spectrum is not None:
        bounds, values = case.spectrum
        model.spectrum = nis.core.Spectrum(bounds, values)
    model.steps = [nis.core.TimeStep(dt, flux) for dt, flux in case.steps]
    reaction_data = d.reaction_data if model.spectrum is not None else None
    propagate = nis.uncertainty.propagate_linear if d.uncertainty.method == "linear" \
        else nis.uncertainty.propagate_monte_carlo
    uncertainty = propagate(model, d.decay_data, reaction_data, d.fission_yields, d.sf_yields,
                            d.reaction_covariances, d.uncertainty_options)
    for result, step in zip(results, uncertainty.steps):
        for part, quantity in _UNCERTAINTY_PARTS.items():
            result[quantity + "_std"] = getattr(step, part).std


# set before the worker processes are forked, so they share the data and do not read it again
_SHARED = {}


def _run_shared(index: int) -> list:
    return _run_nispy(_SHARED["cases"][index], _SHARED["data"])


def run_nispy(cases: list, data: NuclearData, jobs: int = 1, uncertainty: Uncertainty = None):
    """Yields the results of each case, in the same order as the cases."""
    start = time.time()
    _SHARED.update(cases=cases, data=_NispyData(data, uncertainty, jobs))
    print(f"nuclear data read in {time.time() - start:.1f} s", file=sys.stderr)
    if jobs <= 1 or len(cases) <= 1:
        yield from (_run_shared(i) for i in range(len(cases)))
        return
    # fork, so the workers get the data that is already read (Linux and macOS only)
    with multiprocessing.get_context("fork").Pool(jobs) as pool:
        yield from pool.imap(_run_shared, range(len(cases)))


# ---------------------------------------------------------------- the nis program

def parse_nis_output(output: str) -> list:
    """The decay heat and activity at the end of each step of the nis output. With uncertainties, the
    standard deviation after each value is "<quantity>_std"."""
    results = []
    section = None
    for line in output.splitlines():
        words = line.split()
        if line.startswith("step "):
            results.append({})
            section = None
        elif len(words) == 1 and not line.startswith(" "):
            section = words[0]
        elif results and len(words) in (2, 3):
            quantity = None
            if section == "decay_heat" and words[0] in _HEAT_PARTS:
                quantity = _HEAT_PARTS[words[0]]
            elif section == "activity" and words[0] == "total":
                quantity = "activity"
            if quantity is not None:
                results[-1][quantity] = float(words[1])
                if len(words) == 3:
                    results[-1][quantity + "_std"] = float(words[2])
    return results


def _csv_reactions(path: Path) -> list:
    """The fields of each reaction of the CSV file (target,mt,relative_uncertainty[,product]), split as the CSV
    reader of nispy does. The nis program checks the values, but a field that is empty or has a space would be
    read differently on a "reaction" line of the deck, so that is an error here."""
    rows = []
    for number, line in enumerate(Path(path).read_text().splitlines(), start=1):
        line = line.strip()
        if not line or line.startswith("#") or (number == 1 and line.startswith("target")):
            continue
        fields = [field.strip() for field in line.split(",")]
        if line.endswith(","):
            # as std::getline in the CSV reader of nispy: a comma at the end gives no empty field
            fields.pop()
        if any(not field or any(c.isspace() for c in field) for field in fields):
            raise ValueError(f"{path} line {number}: a field is empty or has a space, give "
                             f"target,mt,relative_uncertainty[,product]")
        rows.append(fields)
    return rows


def uncertainty_section(uncertainty: Uncertainty, jobs: int = 1) -> str:
    """The uncertainty section of a NIS input deck. With no uncertainty it is empty: with no section, the nis
    program gives the values only."""
    if uncertainty is None:
        return ""
    lines = ["uncertainty"]
    lines += [f"    method {uncertainty.method}", f"    flux {uncertainty.flux!r}",
              f"    default_reaction {uncertainty.default_reaction!r}",
              f"    threads {1 if jobs > 1 else uncertainty.threads}"]
    if uncertainty.method == "monte-carlo":
        lines += [f"    samples {uncertainty.samples}"]
        if uncertainty.seed is not None:
            lines += [f"    seed {uncertainty.seed}"]
    if uncertainty.reaction_file:
        lines += ["    reaction " + " ".join(fields) for fields in _csv_reactions(uncertainty.reaction_file)]
    return "\n".join(lines) + "\n"


def _run_program(case: Case, nis: Path, data: NuclearData, uncertainty: Uncertainty = None, jobs: int = 1) -> list:
    if not case.has_deck:
        raise RuntimeError(f"{case.name}: a case with a fission source or a cross section has no deck, "
                           f"run it with --engine nispy")
    if not case.deck_path.exists():
        raise RuntimeError(f"{case.name}: no deck {case.deck_path}, make it with scripts/bench.py decks")
    if uncertainty is None:
        # the deck as it is
        text = case.deck_path.read_text()
        result = _run_deck(case.deck_path, nis, data)
    else:
        # the deck of the case, with the uncertainty section of this run
        text = case.deck_path.read_text().rstrip("\n") + "\n\n" + uncertainty_section(uncertainty, jobs)
        with tempfile.TemporaryDirectory() as directory:
            deck = Path(directory) / case.deck_path.name
            deck.write_text(text)
            result = _run_deck(deck, nis, data)
    if result.returncode != 0:
        raise RuntimeError(f"{case.name}: {_deck_error(result.stderr.strip(), text)}")
    results = parse_nis_output(result.stdout)
    if len(results) != len(case.steps):
        raise RuntimeError(f"{case.name}: the nis output has {len(results)} steps, the case has {len(case.steps)}")
    return results


def _deck_error(message: str, text: str) -> str:
    """The deck of the run is temporary, so add the text of each "input line N" of the error message."""
    lines = text.splitlines()

    def add_text(match):
        number = int(match.group(1))
        if 1 <= number <= len(lines):
            return f"{match.group(0)} ({lines[number - 1].strip()})"
        return match.group(0)
    return re.sub(r"input line (\d+)", add_text, message)


def _run_deck(deck: Path, nis: Path, data: NuclearData) -> subprocess.CompletedProcess:
    # a large threshold, so the output has no nuclide list
    command = [str(nis), "-d", str(data.decay), "-i", str(deck), "-t", "1e300"]
    if data.reaction:
        command += ["-r", str(data.reaction)]
    if data.fission_yields:
        command += ["-y", str(data.fission_yields)]
    if data.sf_yields:
        command += ["--sf-yields", str(data.sf_yields)]
    return subprocess.run(command, capture_output=True, text=True)


def run_program(cases: list, nis: Path, data: NuclearData, jobs: int = 1, uncertainty: Uncertainty = None):
    """Yields the results of each case, in the same order as the cases."""
    with ThreadPoolExecutor(max(jobs, 1)) as pool:
        yield from pool.map(lambda c: _run_program(c, nis, data, uncertainty, jobs), cases)


def run(cases: list, data: NuclearData, engine: str = "nispy", nis: Path = None, jobs: int = 1,
        uncertainty: Uncertainty = None):
    """uncertainty: also the standard deviations from the nuclear data (see Uncertainty)"""
    if engine == "nispy":
        return run_nispy(cases, data, jobs, uncertainty)
    if engine == "nis":
        if nis is None or not Path(nis).exists():
            raise SystemExit(f"the nis program {nis} does not exist, build it or give --nis")
        return run_program(cases, nis, data, jobs, uncertainty)
    raise ValueError(f"unknown engine {engine!r}")
