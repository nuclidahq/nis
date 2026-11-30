"""Cross sections (mb) at 14.1 MeV of given target>product pairs, for one library: xs_at.py <lib> T>P ..."""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from nisbench.engines import NuclearData, _PynisData, cross_sections, reaction_cache
lib = sys.argv[1]
d = _PynisData(NuclearData(Path("data/jeff4.dec"), reaction_cache(Path(f"data/{lib}.reac"), ROOT / "build/bin/nis_cache")))
E = 14.1e6
mat = d.nis.core.reaction_mat(d.reaction_data, d.nis.core.Spectrum([E * 0.9999, E * 1.0001], [1.0]), None)
for pair in sys.argv[2:]:
    t, p = pair.split(">")
    allst = not p.endswith(("g", "m", "n")) or p in ("Sn",)
    pp = p[:-1] if p.endswith("g") else p
    try:
        v = cross_sections(d.nis, mat, 1.0, [(t, pp, allst)], d.decay_mat)[(t, pp, allst)] * 1e27
        print(f"{lib} {pair}: {v:.4g} mb")
    except Exception as e:
        print(pair, e)
