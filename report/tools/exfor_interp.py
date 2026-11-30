"""
How much of the EXFOR 14 MeV differences comes from the group (histogram) values: the C/E with the value of the group
that has E (what NIS gives), and with a linear interpolation between the centres of the 200 keV groups.

    uv run python report/tools/exfor_interp.py jeff4 [tendl2025]

Reads results/exfor14-<lib>+jeff4.csv and report/build/exfor-groups-<lib>.json. Writes report/build/exfor-interp.json.
"""
import bisect
import collections
import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "report" / "tools"))
from analysis import K, weighted_ce  # noqa: E402

BUILD = ROOT / "report" / "build"


def main():
    out = {}
    for lib in sys.argv[1:]:
        groups = json.loads((BUILD / f"exfor-groups-{lib}.json").read_text())
        centres, mb = groups["energies_ev"], groups["mb"]
        rows = list(csv.DictReader(open(ROOT / f"results/exfor14-{lib}+jeff4.csv")))
        col = [c for c in rows[0] if c.startswith("nis")][0]
        by_case = collections.defaultdict(list)
        changes = []
        for r in rows:
            e, x, u, c = float(r["energy_ev"]), float(r["experiment"]), float(r["uncertainty"]), float(r[col])
            v = mb.get(r["case"])
            if not isinstance(v, list) or x <= 0 or u <= 0:
                continue
            i = min(max(bisect.bisect_left(centres, e) - 1, 0), len(centres) - 2)
            f = (e - centres[i]) / (centres[i + 1] - centres[i])
            interp = v[i] + f * (v[i + 1] - v[i])
            if c > 0 and interp > 0:
                changes.append(abs(math.log(interp / c)))
            by_case[r["case"]].append((c / x, interp / x, u / x))
        res = {"group": 0, "interp": 0, "cases": 0, "changed": []}
        for case, pts in by_case.items():
            pts = [p for p in pts if p[0] > 0 and p[1] > 0]
            if not pts:
                continue
            res["cases"] += 1
            a = []
            for k in (0, 1):
                ce, s = weighted_ce([p[k] for p in pts], [p[2] for p in pts])
                a.append(abs(math.log(ce)) / s <= K)
            res["group"] += a[0]
            res["interp"] += a[1]
            if a[0] != a[1]:
                res["changed"].append((case, a[0], a[1]))
        changes.sort()
        res["point_change_median"] = changes[len(changes) // 2]
        res["point_change_p90"] = changes[int(0.9 * len(changes))]
        res["points_over_5pct"] = sum(1 for c in changes if c > math.log(1.05)) / len(changes)
        res["points_over_10pct"] = sum(1 for c in changes if c > math.log(1.10)) / len(changes)
        out[lib] = res
        print(lib, {k: v for k, v in res.items() if k != "changed"}, len(res["changed"]), file=sys.stderr)
    (BUILD / "exfor-interp.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
