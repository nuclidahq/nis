"""
The EXFOR 14 MeV results by class of reaction, and the reactions that matter for FNS.

    uv run python report/tools/exfor_summary.py

Reads report/build/stats.json, report/build/exfor-groups-<lib>.json and report/build/contrib-jeff4.json. Writes
report/build/exfor_summary.json and the tables report/build/tables/exfor14-*.tex.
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
from analysis import reaction_type, tex, u_cell  # noqa: E402

BUILD = ROOT / "report" / "build"
RUNS = {"NIS (JEFF-4.0)": "jeff4", "NIS (TENDL-2025)": "tendl2025"}
MISSING = 0.01  # a C/E below this: the library does not have the reaction (or the state)


def gm(v):
    return math.exp(sum(math.log(x) for x in v) / len(v)) if v else math.nan


def state_class(case):
    p = case.split("/")[1]
    if p.endswith(("m", "n")):
        return "isomer"
    if p.endswith("g"):
        return "ground state"
    return "all states"


def main():
    stats = json.loads((BUILD / "stats.json").read_text())["exfor14"]["cross_section"]
    cases = stats["cases"]
    runs = [r for r in stats["codes"]]
    groups = {}
    for lib in RUNS.values():
        f = BUILD / f"exfor-groups-{lib}.json"
        if f.is_file():
            groups[lib] = json.loads(f.read_text())["mb"]

    def classify(case, run):
        c = cases[case]["runs"].get(run)
        if c is None:
            return None
        if c["wce"] < MISSING:
            return "missing"
        return "agrees" if c["agrees"] else "differs"

    out = {"runs": runs, "by_type": {}, "by_state": {}, "by_uncertainty": {}, "by_points": {}}

    def table_of(key_fn, name):
        acc = collections.defaultdict(lambda: collections.defaultdict(list))
        for case in cases:
            k = key_fn(case)
            for run in runs:
                cl = classify(case, run)
                if cl:
                    acc[k][run].append((cl, cases[case]["runs"][run]["wce"]))
        res = {}
        for k, by_run in acc.items():
            res[k] = {}
            for run, items in by_run.items():
                n = len(items)
                res[k][run] = {"n": n, "agree": sum(1 for c, _ in items if c == "agrees") / n,
                               "missing": sum(1 for c, _ in items if c == "missing") / n,
                               "median": sorted(v for _, v in items)[n // 2],
                               "gm": gm([v for c, v in items if c != "missing"])}
        out[name] = res
        return res

    by_type = table_of(reaction_type, "by_type")
    table_of(state_class, "by_state")

    def u_class(case):
        u = cases[case]["u"]
        return "$\\sE \\le 5\\%$" if u <= 0.05 else "5--10\\%" if u <= 0.1 else "10--20\\%" if u <= 0.2 else "$>20\\%$"
    table_of(u_class, "by_uncertainty")

    def n_class(case):
        n = cases[case]["n"]
        return "1 point" if n == 1 else "2--4 points" if n <= 4 else "5--19 points" if n < 20 else "$\\ge 20$ points"
    table_of(n_class, "by_points")

    # the size of the measured cross section (median of the points of the case)
    import csv
    import statistics
    measured = collections.defaultdict(list)
    for r in csv.DictReader(open(ROOT / "results" / "exfor14-jeff4+jeff4.csv")):
        measured[r["case"]].append(float(r["experiment"]))

    def size_class(case):
        v = statistics.median(measured[case])
        return "$>100$\\,mb" if v > 100 else "10--100\\,mb" if v > 10 else "1--10\\,mb" if v > 1 else "$<1$\\,mb"
    table_of(size_class, "by_size")

    # the slope of the group cross sections: max relative change between neighbouring groups near the data
    slopes = {}
    for lib, g in groups.items():
        for case, v in g.items():
            if isinstance(v, list) and max(v) > 0:
                ch = [abs(b - a) / max(a, b) for a, b in zip(v, v[1:]) if max(a, b) > 0]
                slopes.setdefault(case, {})[lib] = max(ch) if ch else 0
    out["slopes"] = slopes

    # LaTeX tables
    def write(name, res, title, order=None):
        keys = order or sorted(res, key=lambda k: -res[k][runs[0]]["n"])
        cols = "l r" + " r r r" * len(runs)
        head1 = " & ".join(["", ""] + [rf"\multicolumn{{3}}{{c}}{{{tex(r)}}}" for r in runs]) + r" \\"
        head2 = " & ".join(["Class", "Cases"] + ["agree", "missing", "median \\CE"] * len(runs)) + r" \\"
        lines = [r"\begin{table}[htbp]\centering\small", rf"\caption{{{title}}}", rf"\label{{tab:exfor-{name}}}",
                 rf"\begin{{tabular}}{{{cols}}}", r"\toprule", head1, head2, r"\midrule"]
        for k in keys:
            if k not in res:
                continue
            row = [k, str(res[k][runs[0]]["n"])]
            for r in runs:
                v = res[k].get(r)
                row += [f"{100 * v['agree']:.0f}\\%", f"{100 * v['missing']:.0f}\\%", f"{v['median']:.2f}"] if v else ["--"] * 3
            lines.append(" & ".join(row) + r" \\")
        lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}"]
        (BUILD / "tables" / f"exfor14-{name}.tex").write_text("\n".join(lines))

    write("by-type", by_type, "EXFOR 14\\,MeV: the cases by type of reaction. Agree: within $2\\sE$; missing: "
          "\\CE{} below 0.01 (the library does not have the reaction or the state); median: the median case \\CE.")
    write("by-state", out["by_state"], "EXFOR 14\\,MeV: the cases by the state of the product.")
    write("by-uncertainty", out["by_uncertainty"], "EXFOR 14\\,MeV: the cases by the median uncertainty of the "
          "experiment.", ["$\\sE \\le 5\\%$", "5--10\\%", "10--20\\%", "$>20\\%$"])
    write("by-size", out["by_size"], "EXFOR 14\\,MeV: the cases by the size of the measured cross section.",
          ["$>100$\\,mb", "10--100\\,mb", "1--10\\,mb", "$<1$\\,mb"])
    write("by-points", out["by_points"], "EXFOR 14\\,MeV: the cases by the number of measured points.",
          ["1 point", "2--4 points", "5--19 points", "$\\ge 20$ points"])

    # the reactions that make the FNS decay heat (a nuclide that gives more than half of the heat at a time)
    contrib = json.loads((BUILD / "contrib-jeff4.json").read_text())
    fns_reactions = collections.Counter()
    for case, c in contrib.items():
        for t in c["times"]:
            if t["top"] and t["top"][0][1] > 0.5:
                nuc = t["top"][0][0]
                for target, via, rate in c["paths"].get(nuc, [])[:1]:
                    fns_reactions[(target, via)] += 1
    rows = []
    for (target, via), npts in fns_reactions.most_common():
        base = re.sub(r"[mn]$", "", via)
        for name in (f"{target}/{via}", f"{target}/{via}g" if via == base else None, f"{target}/{base}"):
            if name and name in cases:
                rows.append((name, npts))
                break
    out["fns_reactions"] = rows
    lines = [r"\begin{longtable}{l r r r " + "r " * len(runs) + "}",
             r"\caption{EXFOR 14\,MeV: the reactions that make most of the FNS decay heat (the nuclide that gives more "
             r"than half of the heat at a measured time, and the reaction that makes it with JEFF-4.0). FNS points: the "
             r"number of FNS points where it is so. The \CE{} is the weighted mean of the EXFOR data sets.}"
             r"\label{tab:exfor-fns}\\", r"\toprule",
             " & ".join(["Reaction", "FNS pts", "EXFOR pts", "$\\sE$"] + [tex(r.removeprefix("NIS (").removesuffix(")")) for r in runs]) + r" \\",
             r"\midrule", r"\endfirsthead", r"\toprule",
             " & ".join(["Reaction", "FNS pts", "EXFOR pts", "$\\sE$"] + [tex(r.removeprefix("NIS (").removesuffix(")")) for r in runs]) + r" \\",
             r"\midrule", r"\endhead", r"\bottomrule", r"\endfoot"]
    for name, npts in rows:
        c = cases[name]
        cells = [tex(name), str(npts), str(c["n"]), u_cell(c['u'])]
        for r in runs:
            v = c["runs"].get(r)
            if v is None:
                cells.append("--")
                continue
            colour = "ok" if v["agrees"] else ("warn" if v["wce"] > 0 and abs(math.log(v["wce"])) <= math.log(1.5) else "bad")
            cells.append(rf"\textcolor{{{colour}}}{{{v['wce']:.2f}}}")
        lines.append(" & ".join(cells) + r" \\")
    lines.append(r"\end{longtable}")
    (BUILD / "tables" / "exfor14-fns-reactions.tex").write_text("\n".join(lines))
    (BUILD / "exfor_summary.json").write_text(json.dumps(out, indent=1))
    for k in ("by_type", "by_state", "by_uncertainty", "by_points", "by_size"):
        print(k)
        for cls, v in out[k].items():
            print("  ", cls, {r: (x["n"], round(x["agree"], 2), round(x["missing"], 2), round(x["median"], 2)) for r, x in v.items()})
    print(len(rows), "FNS reactions")


if __name__ == "__main__":
    main()
