"""C/E by cooling-time window for the fission decay heat benchmark: report/build/fission_windows.json and a table."""
import collections, json, math, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from nisbench.results import read_runs

WINDOWS = [(0, 10, "$<10$ s"), (10, 100, "10--100 s"), (100, 1000, "100 s--17 min"), (1000, 1e4, "17 min--2.8 h"),
           (1e4, 1e5, "2.8--28 h"), (1e5, 1e9, "$>28$ h")]
files = [ROOT / "results/fission_decay_heat-jeff4+jeff4.csv", ROOT / "results/fission_decay_heat-jeff4+jeff311.csv"]
rows, calcs, first = read_runs(files)
other = calcs[0]
out = {}
for q in ("decay_heat", "beta_heat", "gamma_heat"):
    acc = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        if r["quantity"] != q or not r["experiment"] > 0:
            continue
        t = r["time_s"]
        for lo, hi, name in WINDOWS:
            if lo <= t < hi:
                for key, col in (("jeff4", "nis"), ("jeff311", other)):
                    acc[name][key].append(r[col] / r["experiment"])
                acc[name]["u"].append(r["uncertainty"] / r["experiment"])
                acc[name]["case"].append(r["case"])
    out[q] = {}
    for lo, hi, name in WINDOWS:
        a = acc.get(name)
        if not a:
            continue
        gm = lambda v: math.exp(sum(map(math.log, v)) / len(v))
        out[q][name] = {"n": len(a["u"]), "jeff4": gm(a["jeff4"]), "jeff311": gm(a["jeff311"]),
                        "u": sorted(a["u"])[len(a["u"]) // 2], "cases": len(set(a["case"]))}
build = ROOT / "report/build"
(build / "fission_windows.json").write_text(json.dumps(out, indent=1))
lines = [r"\begin{table}[htbp]\centering\small",
         r"\caption{Fission decay heat: geometric mean C/E of all the points in each cooling-time window "
         r"(all nuclides and experiments together), and the median uncertainty of the experiment.}",
         r"\label{tab:fission-windows}", r"\begin{tabular}{l l r r r r}", r"\toprule",
         r"Quantity & Cooling time & Points & $\sigma_E$ & JEFF-4.0 & JEFF-3.1.1 \\", r"\midrule"]
for q, w in out.items():
    for i, (name, v) in enumerate(w.items()):
        lines.append(f"{q.replace('_', ' ') if i == 0 else ''} & {name} & {v['n']} & {100 * v['u']:.0f}\\% & "
                     f"{v['jeff4']:.3f} & {v['jeff311']:.3f} \\\\")
    lines.append(r"\midrule")
lines[-1] = r"\bottomrule"
lines += [r"\end{tabular}", r"\end{table}"]
(build / "tables" / "fission-windows.tex").write_text("\n".join(lines))
print(json.dumps(out, indent=1))
