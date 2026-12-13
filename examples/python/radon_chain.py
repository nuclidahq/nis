"""
Radon-222 and its daughters: the activity of each nuclide for 4 hours.

Rn222 -> Po218 -> Pb214 -> Bi214 -> Po214 -> Pb210 (22 years, so the chain stops here for this time).
Needs data/jeff311.dec (python3 processing/process.py decay jeff311).

Run it with:
    uv run python examples/python/radon_chain.py
"""

import matplotlib.pyplot as plt
import numpy as np

import pynis as nis

core = nis.core

decay_data = core.decay_data_from_file("data/jeff311.dec")
decay_mat = core.decay_mat(decay_data)
energy_data = core.decay_energy_data(decay_data)

# 1000 Bq of Rn222 (atoms = activity / decay constant), then 120 steps of 2 minutes
rn222 = decay_data[nis.zai.get_from_name("Rn222")]
model = core.BasicModel()
model.nuclides = {"Rn222": 1000.0/rn222.decay_constant}
model.steps = [core.TimeStep(120.0) for _ in range(120)]
results = core.compute_steps(model, decay_mat)

chain = ["Rn222", "Po218", "Pb214", "Bi214", "Po214"]
times = np.arange(len(results) + 1)*120.0/3600.0      # hours
inventories = [model.nuclides] + [r.nuclides for r in results]

fig, ax = plt.subplots(figsize=(7, 4))
for name in chain:
    lam = decay_data[nis.zai.get_from_name(name)].decay_constant
    style = "--" if name == "Po214" else "-"     # Po214 (164 us) is on top of Bi214
    ax.plot(times, [lam*inv.get(name, 0.0) for inv in inventories], style, label=name)
ax.set_xlabel("time (h)")
ax.set_ylabel("activity (Bq)")
ax.set_title("Rn-222 and its daughters")
ax.legend()
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig("radon_chain.png", dpi=150)
print("radon_chain.png")
