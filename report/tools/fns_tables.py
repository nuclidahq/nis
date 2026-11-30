"""
More FNS tables for the report:

    fns-years.tex    the C/E of the 1996 and 2000 5 min runs of the same material, and their ratio, for each code
    fns-groups.tex   all the cases: the C/E of the points of each nuclide that gives the heat (appendix)

    uv run python report/tools/fns_tables.py
"""
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "report" / "tools"))
from analysis import tex, u_cell  # noqa: E402

BUILD = ROOT / "report" / "build"


def gm(v):
    return math.exp(sum(math.log(x) for x in v) / len(v))


def fmt_t(t):
    if t < 600:
        return f"{t:.0f}\\,s"
    if t < 2 * 86400:
        return f"{t / 3600:.1f}\\,h" if t >= 3600 else f"{t / 60:.0f}\\,min"
    return f"{t / 86400:.0f}\\,d"


def years(stats):
    cases = stats["fns"]["decay_heat"]["cases"]
    codes = [c for c in stats["fns"]["decay_heat"]["codes"] if "decay" not in c]
    short = {"NIS (JEFF-4.0)": "J4", "NIS (TENDL-2025)": "T25", "NIS (TENDL-2017)": "T17",
             "FISPACT-II (TENDL-2017)": "FIS"}
    mats = sorted({c.split("/")[0] for c in cases})
    head = " & ".join(["Material", "$\\sE$ 1996", "$\\sE$ 2000", "J4 1996", "J4 2000"] +
                      [f"Ratio {short.get(c, c)}" for c in codes]) + r" \\"
    lines = [r"{\footnotesize", r"\begin{longtable}{l r r r r " + "r " * len(codes) + "}",
             r"\caption{FNS: the materials with a 5\,min irradiation in 1996 and in 2000. The ratio is \CE(1996) / "
             r"\CE(2000) of each run. For one material and run, the code and data are the same in both campaigns, so the "
             r"ratio shows the difference between the two experiments. " +
             ", ".join(f"{short.get(c, c)} = {tex(c)}" for c in codes) + r".}\label{tab:fns-years}\\",
             r"\toprule", head, r"\midrule", r"\endfirsthead", r"\toprule", head, r"\midrule", r"\endhead",
             r"\bottomrule", r"\endfoot"]
    ratios = {c: [] for c in codes}
    for m in mats:
        a, b = cases.get(f"{m}/1996exp_5min"), cases.get(f"{m}/2000exp_5min")
        if not (a and b):
            continue
        cells = [m, u_cell(a['u']), u_cell(b['u']), f"{a['runs'][codes[0]]['ce']:.2f}",
                 f"{b['runs'][codes[0]]['ce']:.2f}"]
        for c in codes:
            r = a["runs"][c]["ce"] / b["runs"][c]["ce"]
            ratios[c].append(r)
            cells.append(f"{r:.2f}")
        lines.append(" & ".join(cells) + r" \\")
    lines.append(r"\midrule")
    lines.append(" & ".join(["Median ratio", "", "", "", ""] + [f"{sorted(r)[len(r) // 2]:.3f}" for r in ratios.values()]) + r" \\")
    lines.append(" & ".join(["Geometric mean", "", "", "", ""] + [f"{gm(r):.3f}" for r in ratios.values()]) + r" \\")
    lines += [r"\end{longtable}", "}"]
    (BUILD / "tables" / "fns-years.tex").write_text("\n".join(lines))
    return {c: {"median": sorted(r)[len(r) // 2], "gm": gm(r), "n": len(r)} for c, r in ratios.items()}


def groups(diag):
    runs = None
    lines = []
    for case, v in diag.items():
        for i, g in enumerate(v["groups"]):
            if runs is None:
                runs = [r for r in g["ce"] if "decay" not in r]
            name = g["nuclide"].replace("mixed: ", "").replace("+", " + ")
            if not g["nuclide"].startswith("mixed"):
                name += f" ({100 * g['fraction']:.0f}\\%)"
            ces = " & ".join("--" if g["ce"].get(r) is None or not g["ce"][r] > 0 else f"{g['ce'][r]:.2f}" for r in runs)
            t = fmt_t(g["t0"]) if g["n"] == 1 else f"{fmt_t(g['t0'])}--{fmt_t(g['t1'])}"
            path = g.get("path_text", "").split(";")[0].split(" (")[0]
            lines.append(f"{tex(case) if i == 0 else ''} & {name} & {t} & {g['n']} & {100 * g['u']:.0f}\\% & {ces} & "
                         f"{path} \\\\")
        lines.append(r"\midrule")
    short = {"NIS (JEFF-4.0)": "J4", "NIS (TENDL-2025)": "T25", "NIS (TENDL-2017)": "T17", "NIS (JEFF-3.1.1 decay)": "J311d",
             "FISPACT-II (TENDL-2017)": "FIS"}
    head = " & ".join(["Case", "Nuclide (share of heat)", "Cooling time", "Pts", "$\\sE$"] +
                      [short.get(r, tex(r)) for r in runs] + ["Main reaction"]) + r" \\"
    out = [r"{\scriptsize", r"\setlength{\tabcolsep}{2pt}",
           r"\begin{longtable}{l l l r r " + "r " * len(runs) + "l}",
           r"\caption{FNS: the \CE{} of the points of each case, put in groups by the nuclide that gives most of the "
           r"heat at that time (more than 50\,\%; ``A + B'': no nuclide gives 50\,\%, A and B give the most). The "
           r"main reaction is the one that makes the nuclide (JEFF-4.0). " +
           ", ".join(f"{short.get(r, r)} = {tex(r)}" for r in runs) + r".}\label{tab:fns-groups}\\",
           r"\toprule", head, r"\midrule", r"\endfirsthead", r"\toprule", head, r"\midrule", r"\endhead",
           r"\bottomrule", r"\endfoot"] + lines[:-1] + [r"\end{longtable}", "}"]
    (BUILD / "tables" / "fns-groups.tex").write_text("\n".join(out))


def codes_plot(stats, run="NIS (TENDL-2017)", other="FISPACT-II (TENDL-2017)"):
    """The case C/E of NIS and FISPACT-II with the same (TENDL-2017) cross sections."""
    import matplotlib
    matplotlib.use("Agg")
    from nisbench.plot import use_text_fonts
    use_text_fonts(matplotlib)
    import matplotlib.pyplot as plt
    cases = stats["fns"]["decay_heat"]["cases"]
    pts = [(c, e["runs"][other]["ce"], e["runs"][run]["ce"]) for c, e in cases.items()
           if run in e["runs"] and other in e["runs"]]
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    lim = (0.03, 40)
    ax.fill_between(lim, [lim[0] / 1.05, lim[1] / 1.05], [lim[0] * 1.05, lim[1] * 1.05], color="#efeeea", zorder=0)
    ax.plot(lim, lim, color="#8a8984", lw=1)
    ax.scatter([p[1] for p in pts], [p[2] for p in pts], s=16, color="#2a78d6", zorder=3)
    for c, x, y in pts:
        if abs(math.log(y / x)) > math.log(1.05):
            ax.annotate(c.replace("exp_", " "), (x, y), fontsize=7, xytext=(4, -3), textcoords="offset points")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel(f"Case C/E, {other}")
    ax.set_ylabel(f"Case C/E, {run}")
    ax.grid(color="#e4e3df", lw=0.6)
    within = sum(1 for _, x, y in pts if abs(math.log(y / x)) <= math.log(1.02))
    ax.set_title(f"Same cross sections: {within} of {len(pts)} cases within 2 %", fontsize=10, loc="left")
    fig.tight_layout()
    (BUILD / "figures" / "fns").mkdir(parents=True, exist_ok=True)
    fig.savefig(BUILD / "figures" / "fns" / "codes-tendl2017.pdf")
    plt.close(fig)


def main():
    stats = json.loads((BUILD / "stats.json").read_text())
    codes_plot(stats)
    y = years(stats)
    groups(json.loads((BUILD / "fns_diagnosis.json").read_text()))
    (BUILD / "fns_years.json").write_text(json.dumps(y, indent=1))
    print(json.dumps(y, indent=1))


if __name__ == "__main__":
    main()
