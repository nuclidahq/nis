"""
Radon-222 and its daughters: the activity of each nuclide for 4 hours.

Rn222 -> Po218 -> Pb214 -> Bi214 -> Po214 -> Pb210 (22 years, so the chain stops here for this time).
The first run downloads the JEFF-4.0 decay data (nis.data.download).

Run it with:
    uv run python examples/python/radon_chain.py
"""

import matplotlib.pyplot as plt
import numpy as np

import plot_style
import nispy as nis

core = nis.core

files = nis.data.download("jeff4", parts=["decay"])
decay_data = core.decay_data_from_file(files["decay"])
decay_mat = core.decay_mat(decay_data)

# 1000 Bq of Rn222 (atoms = activity / decay constant), then 120 steps of 2 minutes
rn222 = decay_data[nis.zai.get_from_name("Rn222")]
model = core.BasicModel()
model.nuclides = {"Rn222": 1000.0/rn222.decay_constant}
model.steps = [core.TimeStep(120.0) for _ in range(120)]
results = core.compute_steps(model, decay_mat)

times = np.arange(len(results) + 1)*120.0/3600.0      # hours
inventories = [model.nuclides] + [r.nuclides for r in results]


def activity(name):
    lam = decay_data[nis.zai.get_from_name(name)].decay_constant
    return np.array([lam*inv.get(name, 0.0) for inv in inventories])


# the plot. Po214 (164 microseconds) has the same activity as Bi214, so it is not drawn.
# Each line has its name on it: (nuclide, time of the label in h, offset of the label in points)
plot_style.use()
fig, ax = plt.subplots(figsize=(8, 4.6))
fig.subplots_adjust(left=0.09, right=0.97, top=0.8, bottom=0.12)
labels = [("Rn222", 0.75, (0, 8)), ("Po218", 0.12, (8, 0)), ("Pb214", 0.55, (-8, 4)), ("Bi214", 1.0, (8, -6))]
for i, ((name, t, offset), color) in enumerate(zip(labels, plot_style.COLORS)):
    a = activity(name)
    ax.plot(times, a, color=color, zorder=10 - i)     # Rn222 on top
    ax.annotate(name, (t, np.interp(t, times, a)), xytext=offset, textcoords="offset points",
                ha="right" if offset[0] < 0 else "left", va="bottom" if offset[1] > 0 else "top" if offset[1] < 0 else "center",
                color=plot_style.INK, fontsize=10)

ax.set_xlim(0, 4)
ax.set_ylim(0, 1100)
ax.set_xlabel("Time (hours)")
ax.set_ylabel("Activity (Bq)")
ax.grid(axis="x", visible=False)
plot_style.titles(fig, "Rn-222 and its daughters",
                  "1000 Bq of Rn-222 at the start. The daughters reach equilibrium in about 3 hours. Data: JEFF-4.0.")
fig.savefig("radon_chain.png", dpi=150)
print("radon_chain.png")
