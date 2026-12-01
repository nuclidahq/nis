"""
The statistics, tables and plots of the benchmark report.

    uv run python report/tools/analysis.py --results results --out report/build

Reads the runs of each benchmark (results/<benchmark>-<label>.csv), and writes into --out:

    stats.json                    the numbers of each benchmark, run and case (the text of the report uses them)
    tables/<benchmark>-*.tex      LaTeX tables
    figures/<benchmark>/...       summary plots, distributions and the plot of each case
    gallery/<benchmark>.tex       the figures of all the cases, for \\input in the report
"""

import argparse
import collections
import json
import math
import re
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from nisbench import plot as nplot  # noqa: E402
from nisbench.results import read_runs  # noqa: E402
from nisbench.stats import case_ratios, case_uncertainties, fraction_within, geometric_mean  # noqa: E402

BENCHMARKS = {
    "fns": ("decay_heat",),
    "irdff2": ("cross_section",),
    "exfor14": ("cross_section",),
    "fission_decay_heat": ("decay_heat", "beta_heat", "gamma_heat"),
}
# the order of the runs in the tables and plots; the first is the reference run of the report
RUN_ORDER = {
    "fns": ["jeff4+jeff4", "tendl2025+jeff4", "tendl2017fns+jeff4", "jeff4+jeff311", "jeff4+endfbviii0"],
    "irdff2": ["jeff4+jeff4", "tendl2025+jeff4"],
    "exfor14": ["jeff4+jeff4", "tendl2025+jeff4"],
    "fission_decay_heat": ["jeff4+jeff4", "jeff4+jeff311"],
}
RUN_NAMES = {"jeff4+jeff4": "NIS (JEFF-4.0)", "tendl2025+jeff4": "NIS (TENDL-2025)",
             "tendl2017fns+jeff4": "NIS (TENDL-2017)", "jeff4+endfbviii0": "NIS (ENDF/B-VIII.0 decay)",
             "jeff4+jeff311": "NIS (JEFF-3.1.1 decay)"}
FISSION_RUN_NAMES = {"jeff4+jeff4": "NIS (JEFF-4.0)", "jeff4+jeff311": "NIS (JEFF-3.1.1)"}
# the names of the benchmarks in the captions and the plot titles
TITLES = {"fns": "FNS", "irdff2": "IRDFF-II", "exfor14": "EXFOR 14 MeV", "fission_decay_heat": "Fission decay heat"}

# runs that are in the tables but not in the plots (too close to the reference run to see)
PLOT_EXCLUDE = {"NIS (JEFF-3.1.1 decay)", "NIS (ENDF/B-VIII.0 decay)"}

# coverage factor: a case is "outside the uncertainty" when its C/E is more than K standard uncertainties from 1
K = 2.0


def tex(text: str) -> str:
    return (str(text).replace("\\", r"\textbackslash{}").replace("_", r"\_").replace("%", r"\%")
            .replace("&", r"\&").replace("#", r"\#").replace("±", r"$\pm$"))


def run_files(results: Path, benchmark: str) -> list:
    files = []
    for label in RUN_ORDER[benchmark]:
        f = results / f"{benchmark}-{label}.csv"
        if f.is_file():
            files.append((label, f))
    return files


def relabel(rows, calculations, first, names):
    """The run columns get the names of the report."""
    def name_of(run):
        m = re.match(r"NIS \((.*)\)$", run)
        label = m.group(1) if m else run
        return names.get(label, run)
    new_calcs = [name_of(c) if c.startswith("NIS (") else c for c in calculations]
    mapping = dict(zip(calculations, new_calcs))
    for r in rows:
        for old, new in mapping.items():
            if old != new and old in r:
                r[new] = r.pop(old)
    return rows, new_calcs, name_of(first)


def weighted_ce(ces: list, us: list) -> tuple:
    """The weighted mean of ln(C/E) (weights 1/u^2, u the relative uncertainty of the experiment), and its
    uncertainty, scaled by the Birge ratio when the points do not agree with each other (chi2/ndf > 1)."""
    w = [1 / u ** 2 for u in us]
    lns = [math.log(c) for c in ces]
    mean = sum(wi * x for wi, x in zip(w, lns)) / sum(w)
    sigma = 1 / math.sqrt(sum(w))
    if len(ces) > 1:
        chi2 = sum(wi * (x - mean) ** 2 for wi, x in zip(w, lns)) / (len(ces) - 1)
        sigma *= max(1.0, math.sqrt(chi2))
    return math.exp(mean), sigma


def analyse(rows, calculations, first, benchmark, quantity):
    """Per run and case: the C/E (geometric mean), the median uncertainty, the points within 1 and 2 sigma."""
    ratios = case_ratios(rows, calculations).get((benchmark, quantity), {})
    uncertainties = case_uncertainties(rows)
    codes = ["nis"] + [c for c in calculations if any(c in r for r in ratios.values())]
    names = {c: (first if c == "nis" else c) for c in codes}
    # the relative uncertainty of each point, in the same order as case_ratios
    point_u = collections.defaultdict(list)
    point_x = collections.defaultdict(list)
    by_case = collections.defaultdict(list)
    for r in rows:
        if r["benchmark"] == benchmark and r["quantity"] == quantity:
            by_case[r["case"]].append(r)
    cases = {}
    for case, rr in ratios.items():
        crow = [r for r in by_case[case] if r["experiment"] > 0
                and all(not math.isnan(r[c]) and r[c] > 0 for c in rr)]
        us = [r["uncertainty"] / r["experiment"] if r["uncertainty"] > 0 else math.nan for r in crow]
        point_u[case] = us
        point_x[case] = [r["time_s"] if math.isnan(r["energy_ev"]) else r["energy_ev"] for r in crow]
        u_med = uncertainties.get((benchmark, quantity, case), math.nan)
        entry = {"u": u_med, "n": len(rr["nis"]), "runs": {}}
        for code, ce in rr.items():
            gm = geometric_mean(ce)
            valid = [(c, u) for c, u in zip(ce, us) if u > 0 and not math.isnan(u)]
            within1 = sum(1 for c, u in valid if abs(c - 1) <= u) / len(valid) if valid else math.nan
            within2 = sum(1 for c, u in valid if abs(c - 1) <= 2 * u) / len(valid) if valid else math.nan
            if valid:
                wce, wsig = weighted_ce([c for c, _ in valid], [u for _, u in valid])
            else:
                wce, wsig = gm, math.nan
            # the case agrees when its C/E is within K uncertainties of 1. For EXFOR the C/E is the weighted
            # mean of the data sets, with its (Birge scaled) uncertainty; for the others the geometric mean, with
            # the median uncertainty of the experiment
            if benchmark == "exfor14":
                dev = abs(math.log(wce)) / wsig if wsig > 0 else math.inf
                ce_case = wce
            else:
                dev = abs(gm - 1) / u_med if u_med > 0 else math.inf
                ce_case = gm
            # a check of the case metric: the weighted C/E (weights 1/sigma^2 of each point, so that a point with a
            # large uncertainty moves the case less) against the same median uncertainty
            agrees_w = (abs(wce - 1) <= K * u_med) if benchmark != "exfor14" and u_med > 0 else None
            entry["runs"][names[code]] = {"ce": ce_case, "gm": gm, "wce": wce, "wsig": wsig, "within1": within1,
                                          "within2": within2, "sigmas": dev, "agrees": dev <= K,
                                          "agrees_w": agrees_w,
                                          "min": min(ce), "max": max(ce)}
        cases[case] = entry
    # the numbers of each run
    runs = {}
    for code in codes:
        name = names[code]
        ces = [c["runs"][name]["ce"] for c in cases.values() if name in c["runs"]]
        gms = [c["runs"][name]["gm"] for c in cases.values() if name in c["runs"]]
        pts = [x for case, r in ratios.items() if code in r for x in r[code]]
        pu = [(x, u) for case, r in ratios.items() if code in r for x, u in zip(r[code], point_u[case])
              if u > 0 and not math.isnan(u)]
        agree = [c["runs"][name]["agrees"] for c in cases.values() if name in c["runs"]]
        # a case with a C/E below 0.01: the library does not have the reaction; not in the mean and the spread
        all_gms = gms
        missing = sum(1 for g in gms if g < 0.01)
        gms = [g for g in gms if g >= 0.01]
        runs[name] = {
            "cases": len(ces), "points": len(pts),
            "cases_within": {t: fraction_within(all_gms, t) for t in (0.05, 0.1, 0.2, 0.5)},
            "points_within": {t: fraction_within(pts, t) for t in (0.05, 0.1, 0.2, 0.5)},
            "points_1sigma": sum(1 for x, u in pu if abs(x - 1) <= u) / len(pu) if pu else math.nan,
            "points_2sigma": sum(1 for x, u in pu if abs(x - 1) <= 2 * u) / len(pu) if pu else math.nan,
            "cases_agree": sum(agree) / len(agree) if agree else math.nan,
            "n_agree": sum(agree), "n_missing": missing,
            "n_agree_w": (sum(1 for c in cases.values() if name in c["runs"] and c["runs"][name]["agrees_w"])
                          if benchmark not in ("exfor14", "irdff2") else None),
            "gm_ce": geometric_mean(gms) if gms else math.nan,
            "median_ce": statistics.median(gms) if gms else math.nan,
            "gsd": math.exp(statistics.pstdev([math.log(g) for g in gms])) if len(gms) > 1 else math.nan,
        }
    return {"codes": [names[c] for c in codes], "cases": cases, "runs": runs}


def pct(x):
    return "--" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{100 * x:.0f}\\%"


ABBREV = {"NIS (JEFF-4.0)": "J4", "NIS (TENDL-2025)": "T25", "NIS (TENDL-2017)": "T17",
          "NIS (JEFF-3.1.1 decay)": "J311d", "NIS (ENDF/B-VIII.0 decay)": "E8d", "FISPACT-II (TENDL-2017)": "FIS",
          "NIS (JEFF-3.1.1)": "J311", "IRDFF-II": "IRDFF"}


def short(name):
    return ABBREV.get(name, name)


def legend(codes):
    return " " + ", ".join(f"{short(c)} = {tex(c)}" for c in codes) + "."


def stats_table(result, caption, label):
    codes = result["codes"]
    cols = "l" + "r" * len(codes)
    lines = [r"\begin{table}[htbp]", r"\centering", r"\small" if len(codes) <= 4 else r"\footnotesize",
             r"\setlength{\tabcolsep}{4pt}", rf"\caption{{{caption}{legend(codes)}}}",
             rf"\label{{{label}}}",
             rf"\begin{{tabular}}{{{cols}}}", r"\toprule",
             " & ".join(["Statistic"] + [short(c) for c in codes]) + r" \\", r"\midrule"]
    R = result["runs"]

    def row(title, f):
        lines.append(" & ".join([title] + [f(R[c]) for c in codes]) + r" \\")
    row("Cases / points", lambda r: f"{r['cases']} / {r['points']}")
    if any(R[c].get("n_missing") for c in codes):
        row("Cases with C/E $<0.01$ (reaction missing)", lambda r: str(r.get("n_missing", 0)))
    row("Geometric mean of case C/E" + (" (others)" if any(R[c].get("n_missing") for c in codes) else ""),
        lambda r: f"{r['gm_ce']:.3f}")
    row("Median case C/E", lambda r: f"{r['median_ce']:.3f}")
    row("Geometric std.\\ dev.\\ of case C/E", lambda r: f"{r['gsd']:.3f}")
    lines.append(r"\midrule")
    for t in (0.05, 0.1, 0.2, 0.5):
        row(f"Cases with C/E within {int(t * 100)}\\%", lambda r, t=t: pct(r["cases_within"][t]))
    for t in (0.1, 0.2, 0.5):
        row(f"Points with C/E within {int(t * 100)}\\%", lambda r, t=t: pct(r["points_within"][t]))
    lines.append(r"\midrule")
    row(r"Points within $1\sigma_E$", lambda r: pct(r["points_1sigma"]))
    row(r"Points within $2\sigma_E$", lambda r: pct(r["points_2sigma"]))
    row(r"Cases that agree (within $2\sigma_E$)", lambda r: f"{r['n_agree']} ({pct(r['cases_agree'])})")
    if all(R[c].get("n_agree_w") is not None for c in codes):
        row(r"\quad check: weighted C/E within $2\sigma_E$", lambda r: str(r["n_agree_w"]))
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
    return "\n".join(lines)


def ce_cell(run):
    if run is None:
        return "--"
    ce = run["ce"]
    colour = "ok" if run["agrees"] else ("warn" if abs(math.log(ce)) <= math.log(1.5) else "bad")
    text = f"{ce:.3f}" if 1e-3 <= ce < 100 else ("0" if ce < 1e-5 else f"{ce:.1e}")
    return rf"\textcolor{{{colour}}}{{{text}}}"


def u_cell(u):
    """The uncertainty of the experiment: one decimal below 10 %, so that the 2 sigma test can be read from the table
    (a sigma of 5.4 % is not shown as 5 %)."""
    if math.isnan(u):
        return "--"
    return f"{100 * u:.1f}\\%" if u < 0.1 else f"{100 * u:.0f}\\%"


def case_table(result, caption, label, cases=None, longtable=True, uncertainty="median"):
    codes = result["codes"]
    names = cases if cases is not None else list(result["cases"])
    unc_head = r"$\sigma_E$"
    head = " & ".join(["Case", "Pts", unc_head] + [tex(short(c)) for c in codes]) + r" \\"
    lines = [rf"\begin{{longtable}}{{l r r {'r' * len(codes)}}}", rf"\caption{{{caption}{legend(codes)}}}\label{{{label}}}\\",
             r"\toprule", head, r"\midrule", r"\endfirsthead", r"\toprule", head, r"\midrule", r"\endhead",
             r"\bottomrule", r"\endfoot"]
    for case in names:
        c = result["cases"][case]
        u = c["u"]
        cells = [tex(case), str(c["n"]), u_cell(u)]
        cells += [ce_cell(c["runs"].get(code)) for code in codes]
        lines.append(" & ".join(cells) + r" \\")
    lines.append(r"\end{longtable}")
    return "\n".join(lines)


# ---------------------------------------------------------------- plots

def _plt():
    import matplotlib
    matplotlib.use("Agg")
    nplot.use_text_fonts(matplotlib)
    import matplotlib.pyplot as plt
    return plt


# the style of each run in the distribution plots: each run has its own colour and line style; the other codes
# (FISPACT-II, the IRDFF-II calculation) are black and dashed, so that they are not taken for a NIS run
DIST_STYLE = {
    "NIS (JEFF-4.0)": ("#2a78d6", "-", 2.4),
    "NIS (TENDL-2025)": ("#eb6834", "-", 1.8),
    "NIS (TENDL-2017)": ("#1f9e74", "-", 1.8),
    "NIS (JEFF-3.1.1 decay)": ("#a35fc7", ":", 2.0),
    "NIS (JEFF-3.1.1)": ("#a35fc7", "-", 1.8),
    "NIS (ENDF/B-VIII.0 decay)": ("#c2408a", "-.", 1.8),
    "FISPACT-II (TENDL-2017)": ("#0b0b0b", "--", 1.8),
    "IRDFF-II": ("#0b0b0b", "--", 1.8),
}
DIST_FALLBACK = [("#2a78d6", "-", 1.8), ("#eb6834", "-", 1.8), ("#1f9e74", "-", 1.8), ("#a35fc7", ":", 2.0)]


def distribution_plot(result, path, title):
    """The histogram of the case C/E of each run (log scales: the counts far from 1 are small)."""
    plt = _plt()
    fig, ax = plt.subplots(figsize=(7, 4))
    bins = [10 ** (x / 20) for x in range(-30, 31)]
    top = 1
    for i, code in enumerate(result["codes"]):
        ces = [min(max(c["runs"][code]["ce"], bins[0]), bins[-1]) for c in result["cases"].values()
               if code in c["runs"]]
        colour, ls, lw = DIST_STYLE.get(code, DIST_FALLBACK[i % len(DIST_FALLBACK)])
        counts, _, _ = ax.hist(ces, bins=bins, histtype="step", lw=lw, ls=ls, color=colour, alpha=0.8, label=code)
        top = max(top, max(counts))
    ax.set_yscale("log")
    ax.set_ylim(0.7, top * 1.8)
    ax.axvspan(1 / 1.1, 1.1, color=nplot.BAND, zorder=0)
    ax.axvline(1, color=nplot.MUTED, lw=1)
    ax.set_xscale("log")
    ax.set_xlim(bins[0], bins[-1])
    ax.set_xticks([0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20])
    ax.set_xticklabels(["$\\leq$0.05", "0.1", "0.2", "0.5", "1", "2", "5", "10", "$\\geq$20"])
    ax.minorticks_off()
    ax.set_xlabel("C/E of the case")
    ax.set_ylabel("Number of cases")
    ax.set_title(title, loc="left", fontsize=10)
    # the legend with lines (a step histogram gives boxes), and the counts as plain numbers
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator
    handles = [Line2D([], [], color=DIST_STYLE.get(c, DIST_FALLBACK[i % len(DIST_FALLBACK)])[0],
                      ls=DIST_STYLE.get(c, DIST_FALLBACK[i % len(DIST_FALLBACK)])[1],
                      lw=DIST_STYLE.get(c, DIST_FALLBACK[i % len(DIST_FALLBACK)])[2], alpha=0.8)
               for i, c in enumerate(result["codes"])]
    ax.legend(handles, result["codes"], frameon=False, fontsize=8, handlelength=3)
    ticks = [t for t in (1, 2, 5, 10, 20, 50, 100, 200, 500) if t <= top * 1.8]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_yticklabels([str(t) for t in ticks])
    ax.grid(axis="x", color=nplot.GRID)
    ax.grid(axis="y", which="major", color=nplot.GRID)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def irdff_plot(result, rows, path, spectrum):
    """The C/E of each reaction in one spectrum, with the uncertainty of the experiment as an error bar."""
    plt = _plt()
    cases = [c for c in result["cases"] if c.startswith(spectrum + "/")]
    fig, ax = plt.subplots(figsize=(7, 0.19 * len(cases) + 1.2))
    y = list(range(len(cases)))[::-1]
    codes = result["codes"]
    off = [0.25 - 0.5 * i / max(1, len(codes) - 1) for i in range(len(codes))] if len(codes) > 1 else [0]
    for case, yi in zip(cases, y):
        u = result["cases"][case]["u"]
        ax.fill_betweenx([yi - 0.4, yi + 0.4], 1 - 2 * u, 1 + 2 * u, color=nplot.BAND, lw=0)
        ax.fill_betweenx([yi - 0.4, yi + 0.4], 1 - u, 1 + u, color="#dcdad3", lw=0)
    for i, code in enumerate(codes):
        xs = [result["cases"][c]["runs"].get(code, {}).get("ce", math.nan) for c in cases]
        ax.scatter([min(max(x, 0.3), 3) for x in xs], [yi + off[i] for yi in y], s=18,
                   marker=nplot.CODE_MARKERS[i % 4], color=nplot.CODE_COLOURS[i % 4], label=code, zorder=3)
    ax.axvline(1, color=nplot.MUTED, lw=1)
    ax.set_xscale("log")
    ax.set_xlim(0.3, 3)
    ax.set_xticks([0.3, 0.5, 0.7, 1, 1.5, 2, 3])
    ax.set_xticklabels(["$\\leq$0.3", "0.5", "0.7", "1", "1.5", "2", "$\\geq$3"])
    ax.minorticks_off()
    ax.set_yticks(y)
    ax.set_yticklabels([c.split("/", 1)[1].replace("-", r" $\to$ ") for c in cases], fontsize=7)
    ax.set_ylim(-0.7, len(cases) - 0.3)
    ax.set_xlabel("C/E (dark band: 1$\\sigma_E$, light band: 2$\\sigma_E$)")
    ax.set_title(f"IRDFF-II, {spectrum} spectrum: C/E of each reaction", loc="left", fontsize=10)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.02), ncol=len(codes), frameon=False, fontsize=8)
    ax.grid(axis="x", color=nplot.GRID)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def summary_plot(rows, calculations, benchmark, quantity, output, nis_name, limits):
    """nisbench.plot.summary with other limits of the C/E axis (limits: (low, high, ticks))."""
    low, high, ticks = limits
    import matplotlib.axes
    original = matplotlib.axes.Axes.set_xticks
    old = nplot.X_MIN, nplot.X_MAX

    def set_xticks(ax, values, *args, **kwargs):
        if list(values) == [0.1, 0.2, 0.5, 1, 2, 5, 10]:
            values = ticks
        result = original(ax, values, *args, **kwargs)
        ax.set_xlim(low, high)
        return result

    def set_xticklabels(ax, labels, *args, **kwargs):
        return matplotlib.axes.Axes.__dict__["_orig_labels"](ax, [f"{t:g}" for t in ticks], *args, **kwargs)

    matplotlib.axes.Axes._orig_labels = matplotlib.axes.Axes.set_xticklabels
    nplot.X_MIN, nplot.X_MAX = low, high
    matplotlib.axes.Axes.set_xticks = set_xticks
    matplotlib.axes.Axes.set_xticklabels = set_xticklabels
    try:
        nplot.summary(rows, calculations, benchmark, quantity, output, nis_name=nis_name)
    finally:
        matplotlib.axes.Axes.set_xticks = original
        matplotlib.axes.Axes.set_xticklabels = matplotlib.axes.Axes._orig_labels
        nplot.X_MIN, nplot.X_MAX = old


SUMMARY_LIMITS = {"fission_decay_heat": (0.6, 1.6, [0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.4, 1.6]),
                  "irdff2": (0.3, 3, [0.3, 0.5, 0.7, 1, 1.5, 2, 3])}


def reaction_type(case: str) -> str:
    """The reaction of an EXFOR case from the target and product (the change of Z and A)."""
    from nisbench.convert.irdff2 import ELEMENTS
    m1 = re.match(r"([A-Z][a-z]?)(\d+)/([A-Z][a-z]?)(\d+)([gmn]?)$", case)
    if not m1:
        return "other"
    z = {e: i for i, e in enumerate(ELEMENTS)} if isinstance(ELEMENTS, (list, tuple)) else \
        {v: k for k, v in ELEMENTS.items()}
    zt, at, zp, ap = z[m1.group(1)], int(m1.group(2)), z[m1.group(3)], int(m1.group(4))
    dz, da = zp - zt, ap - at
    table = {(0, 1): "(n,$\\gamma$)", (0, 0): "(n,n')", (0, -1): "(n,2n)", (0, -2): "(n,3n)",
             (-1, 0): "(n,p)", (-1, -1): "(n,d)/(n,np)", (-1, -2): "(n,t)/(n,nd)",
             (-2, -3): "(n,$\\alpha$)", (-2, -4): "(n,n$\\alpha$)", (-2, -2): "(n,$^3$He)/(n,2p)",
             (-2, -5): "(n,2n$\\alpha$)"}
    if zp == 2 and ap == 4:
        return "He production"
    if zp == 1:
        return "H production"
    return table.get((dz, da), "other")


def make_gallery(files: list, gallery: Path, per_row=2, height="7.2cm"):
    """The plots in rows of per_row boxes of the same size, so that the rows stay even."""
    frac = {2: "0.485", 3: "0.32"}[per_row]
    lines = []
    for i, f in enumerate(files):
        if i % per_row == 0:
            lines.append(r"\noindent")
        lines.append(rf"\parbox[t][{height}][t]{{{frac}\textwidth}}{{\centering"
                     rf"\includegraphics[width=\linewidth,height={height},keepaspectratio]{{{f}}}}}%")
        lines.append(r"\hfill%" if (i % per_row) != per_row - 1 and i != len(files) - 1 else r"\par\medskip")
    gallery.write_text("\n".join(lines) + "\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", type=Path, default=ROOT / "results")
    p.add_argument("--out", type=Path, default=ROOT / "report" / "build")
    p.add_argument("--no-case-plots", action="store_true")
    p.add_argument("--benchmarks", nargs="*", default=list(BENCHMARKS))
    a = p.parse_args()
    out = a.out
    (out / "tables").mkdir(parents=True, exist_ok=True)
    (out / "gallery").mkdir(parents=True, exist_ok=True)
    stats_path = out / "stats.json"
    stats = json.loads(stats_path.read_text()) if stats_path.is_file() else {}

    for benchmark in a.benchmarks:
        files = run_files(a.results, benchmark)
        if not files:
            print(f"no runs of {benchmark}", file=sys.stderr)
            continue
        rows, calculations, first = read_runs([f for _, f in files])
        names = FISSION_RUN_NAMES if benchmark == "fission_decay_heat" else RUN_NAMES
        rows, calculations, first = relabel(rows, calculations, first, names)
        plot_rows = [dict(r) for r in rows]
        if benchmark in ("exfor14", "irdff2"):
            # a calculated 0 (the library does not have the reaction) is kept as a C/E of 1e-6, so that the case is
            # counted (as missing) and the other runs keep the point
            for r in rows:
                for c in ["nis"] + calculations:
                    if r["experiment"] > 0 and r.get(c) == 0:
                        r[c] = 1e-6 * r["experiment"]
        fig_dir = out / "figures" / benchmark
        fig_dir.mkdir(parents=True, exist_ok=True)
        stats[benchmark] = {}
        for quantity in BENCHMARKS[benchmark]:
            result = analyse(rows, calculations, first, benchmark, quantity)
            if not result["cases"]:
                continue
            stats[benchmark][quantity] = result
            q = quantity.replace("_", " ")
            title = TITLES[benchmark].replace(" MeV", r"\,MeV")
            (out / "tables" / f"{benchmark}-{quantity}-stats.tex").write_text(stats_table(
                result, f"{title}: statistics of the C/E of the {q} for each run.",
                f"tab:{benchmark}-{quantity}-stats"))
            (out / "tables" / f"{benchmark}-{quantity}-cases.tex").write_text(case_table(
                result, f"{title}: C/E of the {q} of each case. Green: within $2\\sE$ of 1; "
                        f"orange: outside $2\\sE$ but within 50\\%; red: more than 50\\% from 1.",
                f"tab:{benchmark}-{quantity}-cases"))
            distribution_plot(result, fig_dir / f"distribution-{quantity}.pdf",
                              f"{TITLES[benchmark]}: distribution of the case C/E ({q})")
            plot_calcs = [c for c in calculations if c not in PLOT_EXCLUDE]
            if benchmark in SUMMARY_LIMITS:
                summary_plot(rows, plot_calcs, benchmark, quantity, fig_dir / f"summary-{quantity}.pdf", first,
                             SUMMARY_LIMITS[benchmark])
            elif benchmark != "exfor14":
                nplot.summary(rows, plot_calcs, benchmark, quantity, fig_dir / f"summary-{quantity}.pdf",
                              nis_name=first)
            if benchmark == "irdff2":
                for spectrum in ("Cf252", "U235"):
                    irdff_plot(result, rows, fig_dir / f"irdff-{spectrum}.pdf", spectrum)
        if not a.no_case_plots and benchmark != "irdff2":
            case_dir = fig_dir / "cases"
            # the EXFOR cases are many: smaller, wider plots, 8 on a page
            made = nplot.cases(plot_rows, [c for c in calculations if c not in PLOT_EXCLUDE], case_dir,
                               file_format="pdf", nis_name=first,
                               figsize=(6, 3.9) if benchmark == "exfor14" else (7, 6))
            rel = [str(f.relative_to(out)) for f in made]
            if benchmark == "fission_decay_heat":
                for quantity in BENCHMARKS[benchmark]:
                    suffix = "" if quantity == "decay_heat" else f"_{quantity}"
                    sel = [f for f in rel if (f.endswith(suffix + ".pdf") if suffix else
                                              not (f.endswith("_beta_heat.pdf") or f.endswith("_gamma_heat.pdf")))]
                    make_gallery(sel, out / "gallery" / f"{benchmark}-{quantity}.tex")
            else:
                make_gallery(rel, out / "gallery" / f"{benchmark}.tex",
                             height="5.6cm" if benchmark == "exfor14" else "7.2cm")
        print(f"{benchmark}: done", file=sys.stderr)

    stats_path.write_text(json.dumps(stats, indent=1, default=lambda x: None))


if __name__ == "__main__":
    main()
