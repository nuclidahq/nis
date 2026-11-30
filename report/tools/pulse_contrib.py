"""The nuclides that give the gamma (and beta) heat after a fission pulse, at given times (JEFF-4.0 and JEFF-3.1.1)."""
import sys, numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import pynis as nis
from nisbench.pulse import pulse_inventory
for lib in sys.argv[2:]:
    y = nis.core.fission_yields_from_file(f"data/{lib}.nfy")
    D = nis.core.decay_mat_from_file(f"data/{lib}.dec", None)
    e = nis.core.decay_energy_data_from_file(f"data/{lib}.dec")
    lam, eg, eb = map(np.array, (e.decay_constants, e.electromagnetic, e.light_particle))
    names = [nis.zai.get_name_from(z) for z in nis.data.ALL_ZAIS()]
    inv = pulse_inventory(y, sys.argv[1], 0.0253 if sys.argv[1] in ("U235", "Pu239", "U233", "Pu241") else 4e5)
    for t in (1000, 3000, 2e4, 3e4):
        m = nis.core.BasicModel(); m.nuclides = inv; m.dt = t
        n = np.asarray(nis.core.vector_from_inventory(nis.core.compute_inventory(m, D, nis.core.solver_cram48).nuclides))[:len(lam)]
        g = n * lam * eg; b = n * lam * eb
        top = np.argsort(-g)[:6]
        print(lib, sys.argv[1], f"t={t:g}s gamma MeV/s/fis={g.sum()/1e6:.4g} beta={b.sum()/1e6:.4g}:",
              ", ".join(f"{names[k]} {100*g[k]/g.sum():.0f}%" for k in top))
