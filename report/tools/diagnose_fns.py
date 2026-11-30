"""
The causes of the FNS differences: for each case, its points are put in groups by the nuclide that gives most of
the heat at that time. Each group gets the C/E of each run, the reaction that makes the nuclide, and the EXFOR C/E of
that reaction (the weighted mean of the EXFOR data sets, see analysis.py).

    uv run python report/tools/diagnose_fns.py

Reads results/fns-*.csv, results/exfor14-*.csv and report/build/contrib-jeff4.json. Writes
report/build/fns_diagnosis.json and report/build/tables/fns-diagnosis.tex.
"""
import collections
import json
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "report" / "tools"))

from nisbench.results import read_runs  # noqa: E402
from analysis import RUN_NAMES, relabel, weighted_ce, tex  # noqa: E402

BUILD = ROOT / "report" / "build"
DOMINANT = 0.5


def gm(v):
    return math.exp(sum(math.log(x) for x in v) / len(v)) if v else math.nan


def exfor_ce():
    """(target, product) -> {run: (C/E, sigma, n points)} from the EXFOR runs."""
    files = [ROOT / f"results/exfor14-{l}.csv" for l in ("jeff4+jeff4", "tendl2025+jeff4")]
    files = [f for f in files if f.is_file()]
    rows, calcs, first = read_runs(files)
    rows, calcs, first = relabel(rows, calcs, first, RUN_NAMES)
    out = collections.defaultdict(dict)
    by = collections.defaultdict(list)
    for r in rows:
        if r["experiment"] > 0 and r["uncertainty"] > 0:
            by[r["case"]].append(r)
    for case, rr in by.items():
        for col, name in [("nis", first)] + [(c, c) for c in calcs]:
            pts = [(r[col] / r["experiment"], r["uncertainty"] / r["experiment"]) for r in rr
                   if not math.isnan(r.get(col, math.nan)) and r[col] > 0]
            if pts:
                ce, s = weighted_ce([p[0] for p in pts], [p[1] for p in pts])
                out[case][name] = (ce, s, len(pts))
            else:
                out[case][name] = (0.0, math.nan, 0)
    return out


def exfor_case(exfor, target, product):
    """The EXFOR case of the production of product (a state) from target."""
    base = re.sub(r"[mn]$", "", product)
    for name in (f"{target}/{product}", f"{target}/{product}g" if product == base else None, f"{target}/{base}"):
        if name and name in exfor:
            return name
    return None


def main():
    contrib = json.loads((BUILD / "contrib-jeff4.json").read_text())
    labels = ["jeff4+jeff4", "tendl2025+jeff4", "tendl2017fns+jeff4", "jeff4+jeff311", "jeff4+endfbviii0"]
    files = [ROOT / f"results/fns-{l}.csv" for l in labels if (ROOT / f"results/fns-{l}.csv").is_file()]
    rows, calcs, first = read_runs(files)
    rows, calcs, first = relabel(rows, calcs, first, RUN_NAMES)
    runs = [first] + calcs
    cols = {first: "nis", **{c: c for c in calcs}}
    exfor = exfor_ce()
    stats = json.loads((BUILD / "stats.json").read_text())["fns"]["decay_heat"]["cases"]

    by_case = collections.defaultdict(list)
    for r in rows:
        if r["benchmark"] == "fns" and r["experiment"] > 0:
            by_case[r["case"]].append(r)
    result = {}
    for case, rr in sorted(by_case.items()):
        c = contrib.get(case)
        if not c:
            continue
        times = {round(t["time_s"], 3): t for t in c["times"]}
        groups = collections.OrderedDict()
        for r in sorted(rr, key=lambda r: r["time_s"]):
            t = times.get(round(r["time_s"], 3))
            if t is None:
                # the nearest time
                t = min(c["times"], key=lambda x: abs(x["time_s"] - r["time_s"]))
            top = t["top"]
            key = top[0][0] if top and top[0][1] >= DOMINANT else "mixed: " + "+".join(
                sorted(n for n, _ in top[:2]))
            g = groups.setdefault(key, {"points": [], "fractions": []})
            g["points"].append(r)
            g["fractions"].append(top[0][1] if top else 0)
        out_groups = []
        for key, g in groups.items():
            pts = g["points"]
            entry = {"nuclide": key, "n": len(pts), "t0": pts[0]["time_s"], "t1": pts[-1]["time_s"],
                     "fraction": sum(g["fractions"]) / len(g["fractions"]),
                     "u": sorted(p["uncertainty"] / p["experiment"] for p in pts)[len(pts) // 2], "ce": {}}
            for run in runs:
                vals = [p[cols[run]] / p["experiment"] for p in pts if not math.isnan(p[cols[run]]) and p[cols[run]] > 0]
                entry["ce"][run] = gm(vals) if vals else math.nan
            if not key.startswith("mixed"):
                paths = c["paths"].get(key, [])
                entry["paths"] = paths
                total = sum(p[2] for p in paths) or 1
                entry["path_text"] = "; ".join(
                    f"{t}$\\to${v}" + ("" if v == key else f"$\\to${key}") + (f" ({100 * rate / total:.0f}\\%)" if len(paths) > 1 else "")
                    for t, v, rate in paths[:2])
                ex = []
                for t, v, rate in paths[:2]:
                    name = exfor_case(exfor, t, v)
                    if name:
                        ex.append({"case": name, **{run: exfor[name].get(run) for run in exfor[name]}})
                entry["exfor"] = ex
            out_groups.append(entry)
        result[case] = {"groups": out_groups, "case": stats.get(case)}
    (BUILD / "fns_diagnosis.json").write_text(json.dumps(result, indent=1, default=lambda x: None))
    print(f"{len(result)} cases", file=sys.stderr)


if __name__ == "__main__" and "--scatter" not in sys.argv:
    main()


def scatter(run="NIS (JEFF-4.0)", out_name="fns-vs-exfor"):
    """FNS C/E of a group (one nuclide gives >= 80 % of the heat, one reaction makes >= 80 % of it) against the EXFOR
    C/E of that reaction, for the same run."""
    import matplotlib
    matplotlib.use("Agg")
    from nisbench.plot import use_text_fonts
    use_text_fonts(matplotlib)
    import matplotlib.pyplot as plt
    d = json.loads((BUILD / "fns_diagnosis.json").read_text())
    points = []
    for case, v in d.items():
        for g in v["groups"]:
            paths = g.get("paths") or []
            if g["nuclide"].startswith("mixed") or g["fraction"] < 0.8 or not paths or not g.get("exfor"):
                continue
            total = sum(p[2] for p in paths)
            if paths[0][2] / total < 0.8:
                continue
            ex = g["exfor"][0]
            # capture (the product has one more nucleon): FNS makes it with slow neutrons, EXFOR tests 14 MeV
            ta, pa = (int(re.sub(r"\D", "", x)) for x in ex["case"].split("/"))
            if pa == ta + 1:
                continue
            if ex.get(run) is None or ex[run][2] < 2 or ex[run][0] <= 0:
                continue
            y = g["ce"].get(run)
            if y is None or not y > 0:
                continue
            points.append({"case": case, "nuclide": g["nuclide"], "reaction": ex["case"], "fns": y, "exfor": ex[run][0],
                           "exfor_sigma": ex[run][1], "u": g["u"], "n": g["n"]})
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    styles = {"1996exp_5min": ("#2a78d6", "o", "1996, 5 min"), "1996exp_7hour": ("#1f9e74", "s", "1996, 7 h"),
              "2000exp_5min": ("#eb6834", "D", "2000, 5 min")}
    for key, (colour, marker, label) in styles.items():
        p = [q for q in points if q["case"].endswith(key)]
        ax.errorbar([q["exfor"] for q in p], [q["fns"] for q in p], xerr=[q["exfor"] * (q["exfor_sigma"] or 0) for q in p],
                    yerr=[q["fns"] * q["u"] for q in p], fmt=marker, ms=4, color=colour, elinewidth=0.6, label=label,
                    alpha=0.85)
    lim = (0.2, 5)
    ax.plot(lim, lim, color="#8a8984", lw=1)
    ax.fill_between(lim, [lim[0] / 1.2, lim[1] / 1.2], [lim[0] * 1.2, lim[1] * 1.2], color="#efeeea", zorder=0)
    for q in points:
        if abs(math.log(q["fns"] / q["exfor"])) > math.log(1.3) or abs(math.log(q["fns"])) > math.log(1.5):
            ax.annotate(f"{q['nuclide']} ({q['case'].split('/')[0]})", (q["exfor"], q["fns"]), fontsize=6,
                        xytext=(3, 2), textcoords="offset points")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ticks = [0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_xlabel("EXFOR 14 MeV C/E of the reaction that makes the nuclide")
    ax.set_ylabel("FNS C/E of the points where the nuclide gives the heat")
    ax.set_title(f"{run}: FNS against EXFOR (band: ±20 %)", fontsize=10, loc="left")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.grid(color="#e4e3df", lw=0.6)
    fig.tight_layout()
    path = BUILD / "figures" / "fns" / f"{out_name}.pdf"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    (BUILD / f"{out_name}.json").write_text(json.dumps(points, indent=1))
    ratios = [q["fns"] / q["exfor"] for q in points]
    for key in styles:
        r = [q["fns"] / q["exfor"] for q in points if q["case"].endswith(key)]
        if r:
            print(f"{key}: {len(r)} groups, FNS/EXFOR geometric mean {gm(r):.3f}, median {sorted(r)[len(r) // 2]:.3f}",
                  file=sys.stderr)
    print(f"{len(points)} groups, FNS/EXFOR gm {gm(ratios):.3f}", file=sys.stderr)


if __name__ == "__main__" and "--scatter" in sys.argv:
    scatter()
    if (ROOT / "results/exfor14-tendl2025+jeff4.csv").is_file():
        scatter("NIS (TENDL-2025)", "fns-vs-exfor-tendl")
