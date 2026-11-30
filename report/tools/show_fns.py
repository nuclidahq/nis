"""Print the FNS diagnosis of the cases that do not agree (for the author of the report)."""
import json, sys, math
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
d = json.loads((ROOT / "report/build/fns_diagnosis.json").read_text())
ref = "NIS (JEFF-4.0)"
only_bad = "--all" not in sys.argv
def f(x): return "  -  " if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.3f}"
for case, v in d.items():
    st = v["case"]; run = st["runs"][ref]
    if only_bad and run["agrees"]:
        continue
    o = {k: r["ce"] for k, r in st["runs"].items()}
    print(f"### {case} u={st['u']*100:.0f}% " + " ".join(f"{k.replace('NIS ','')}={f(x)}" for k, x in o.items()) + f" ({run['sigmas']:.1f}s)")
    for g in v["groups"]:
        ce = g["ce"]
        ex = "; ".join(f"{e['case']}: " + ",".join(f"{k.replace('NIS ','')[:6]}={e[k][0]:.2f}±{100*(e[k][1] or 0):.0f}%/{e[k][2]}" for k in e if k != 'case' and e[k]) for e in g.get("exfor", []))
        print(f"   {g['nuclide'][:34]:34s} n={g['n']:2d} t={g['t0']:.3g}-{g['t1']:.3g}s f={g['fraction']:.2f} u={g['u']*100:.0f}% | " +
              " ".join(f(x) for x in ce.values()) + f" | {g.get('path_text','').replace('$\\to$','>').replace('\\%','%')} | {ex}")
