"""
The nuclides that give the decay heat of each FNS case at each measured time.

    uv run python report/tools/contributions.py --decay-data data/jeff4.dec --reaction-data data/jeff4.reac \
        --output report/build/contrib-jeff4.json

For each case and each measured time: the total heat (W) and the fraction of each nuclide that gives more than
1 % of it. The same solve as scripts/nisbench/engines.py (pynis, CRAM48).
"""
import argparse
import json
import multiprocessing
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from nisbench.engines import NuclearData, _PynisData, reaction_cache  # noqa: E402
from nisbench.format import load_benchmarks  # noqa: E402

_D = {}


def contributions(case):
    import numpy as np
    d = _D["data"]
    nis = d.nis
    bounds, values = case.spectrum
    reaction_mat = nis.core.reaction_mat(d.reaction_data, nis.core.Spectrum(bounds, values), None)
    total = sum(values)
    e = d.energy_data
    lam = np.array(e.decay_constants)
    energy = np.array(e.light_particle) + np.array(e.electromagnetic) + np.array(e.heavy_particle)
    names = [nis.zai.get_name_from(z) for z in nis.data.ALL_ZAIS()]
    wanted = sorted({s for m in case.measurements for s in m.steps})
    cooling = dict(zip(wanted, case.cooling_times(wanted)))
    nuclides = dict(case.atoms)
    matrices, out = {}, []
    for i, (dt, flux) in enumerate(case.steps):
        if flux not in matrices:
            matrices[flux] = d.decay_mat if flux == 0 else d.decay_mat + reaction_mat * (flux * 1e-4 / total)
        model = nis.core.BasicModel()
        model.nuclides = nuclides
        model.dt = dt
        nuclides = nis.core.compute_inventory(model, matrices[flux], nis.core.solver_cram48).nuclides
        if i in cooling:
            v = np.asarray(nis.core.vector_from_inventory(nuclides))[:len(lam)]
            heat = v * lam[:len(v)] * energy[:len(v)]
            s = heat.sum()
            top = sorted(((names[k], float(heat[k] / s)) for k in np.nonzero(heat > 0.01 * s)[0]),
                         key=lambda p: -p[1]) if s > 0 else []
            out.append({"step": i, "time_s": cooling[i], "heat_W": float(s * 1.602176634e-19), "top": top})
    # how each nuclide that gives heat is made: the targets of the sample (rate x atoms) to it, or to a parent
    # that decays to it
    import scipy.sparse as sp
    R = reaction_mat.tocsr()
    D = d.decay_mat.tocsc()
    index = {n: k for k, n in enumerate(names)}
    targets = [(index[t], t, a) for t, a in case.atoms.items() if t in index]
    paths = {}
    for nuc in {n for o in out for n, _ in o["top"]}:
        k = index[nuc]
        col = D.getcol(k).tocoo()
        # a parent counts with the fraction of its decays that go to the nuclide
        # and of the parent atoms that decay in one day (a parent with a very long half-life does not count)
        branch = {int(r): v / -D[int(r), int(r)] * (1 - np.exp(D[int(r), int(r)] * 86400.0))
                  for r, v in zip(col.row, col.data)
                  if r != k and v > 0 and r < R.shape[0] and D[int(r), int(r)] < 0}
        branch[k] = 1.0
        found = []
        for via in [k] + [r for r in branch if r != k]:
            if via >= R.shape[1]:
                continue
            for ti, t, a in targets:
                rate = R[ti, via] * a * branch[via]
                if rate > 0 and ti != via:
                    found.append((t, names[via], float(rate)))
        found.sort(key=lambda f: -f[2])
        paths[nuc] = found[:4]
    return case.name, {"times": out, "paths": paths}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--decay-data", required=True)
    p.add_argument("--reaction-data", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--cases", nargs="*")
    a = p.parse_args()
    cases = load_benchmarks(["fns"], cases=a.cases)[0].cases
    cache = reaction_cache(Path(a.reaction_data), ROOT / "build/bin/nis_cache")
    _D["data"] = _PynisData(NuclearData(Path(a.decay_data), cache))
    with multiprocessing.get_context("fork").Pool(a.jobs) as pool:
        result = dict(pool.map(contributions, cases))
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    Path(a.output).write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
