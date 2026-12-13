"""
The fission products of a burst of U-235 fissions (thermal neutrons), from 1 second to 1000 years.

It makes 2 things:
- fission_burst_heat.png: the decay heat of the fission products, with the Way-Wigner approximation.
- fission_burst_chart.gif: the chart of the nuclides, with the activity of each fission product.
  The short-lived nuclides far from stability decay first, and the decay chains move to the stable nuclides.
  The colour is relative to the most active nuclide at that time, because the total activity falls by 10 orders.

Needs data/jeff311.dec and data/jeff311.nfy:
    python3 processing/process.py decay jeff311
    python3 processing/process.py yields jeff311

Run it with:
    uv run python examples/python/fission_burst.py
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import LogNorm

import pynis as nis

core = nis.core
zai = nis.zai

FISSIONS = 1e20
YEAR = 365.25*24*3600
MEV = 1.602176634e-13   # J

# the data
decay_data = core.decay_data_from_file("data/jeff311.dec")
decay_mat = core.decay_mat(decay_data)
energy_data = core.decay_energy_data(decay_data)
yields = core.fission_yields_from_file("data/jeff311.nfy")

# the start: the independent yields of U235 at thermal energy (the first energy)
u235 = yields[zai.get_from_name("U235")]
tracked = set(nis.data.ALL_ZAIS())
start = {zai.get_name_from(z): FISSIONS*y for z, y in u235.yields[0].items() if z in tracked}

# the time steps: 1 s to 1000 years, 25 points in each decade
times = np.logspace(0, np.log10(1000*YEAR), 25*10 + 1)
model = core.BasicModel()
model.nuclides = start
model.steps = [core.TimeStep(times[0])] + [core.TimeStep(b - a) for a, b in zip(times[:-1], times[1:])]
inventories = [r.nuclides for r in core.compute_steps(model, decay_mat)]
print(f"{len(start)} fission products, {len(times)} time steps")

# 1. the decay heat
heat = [core.compute_decay_heat(energy_data, core.vector_from_inventory(inv)) for inv in inventories]
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.loglog(times, [h.total/FISSIONS/MEV for h in heat], lw=2, label="NIS, total")
ax.loglog(times, [h.light_particle/FISSIONS/MEV for h in heat], lw=1, label="NIS, beta")
ax.loglog(times, [h.electromagnetic/FISSIONS/MEV for h in heat], lw=1, label="NIS, gamma")
ww = (times > 10) & (times < 1e7)
ax.loglog(times[ww], 2.66*times[ww]**-1.2, "k--", lw=1, label=r"Way-Wigner, $2.66\,t^{-1.2}$")
for label, t in [("1 min", 60), ("1 day", 86400), ("1 year", YEAR), ("100 years", 100*YEAR)]:
    ax.axvline(t, color="0.85", lw=0.8, zorder=0)
    ax.text(t, 3e-11, label, rotation=90, va="bottom", ha="right", fontsize=8, color="0.5")
ax.set_xlabel("time after the fissions (s)")
ax.set_ylabel("decay heat (MeV/s per fission)")
ax.set_title("Decay heat of the U-235 fission products")
ax.set_ylim(1e-11, 10)
ax.legend()
ax.grid(alpha=0.3, which="major")
fig.tight_layout()
fig.savefig("fission_burst_heat.png", dpi=150)
print("fission_burst_heat.png")


# 2. the chart of the nuclides
def chart_point(z):
    """(N, Z) of a ZAI, ground states only."""
    return zai.get_a(z) - zai.get_z(z), zai.get_z(z)


def activities(inventory):
    """{(N, Z): activity in Bq}, the isomers are added to their ground state."""
    out = {}
    for name, atoms in inventory.items():
        z = zai.get_from_name(name)
        if z in decay_data and not decay_data[z].is_stable:
            point = chart_point(z)
            out[point] = out.get(point, 0.0) + decay_data[z].decay_constant*atoms
    return out


def time_label(t):
    for unit, s in [("years", YEAR), ("days", 86400), ("hours", 3600), ("minutes", 60)]:
        if t >= s:
            return f"{t/s:.0f} {unit}" if t/s >= 100 else f"{t/s:.3g} {unit}"
    return f"{t:.2g} second" + ("s" if t >= 1.5 else "")


frames = range(0, len(times), 2)
all_points = [chart_point(z) for z in tracked if zai.get_i(z) == 0 and 25 <= zai.get_z(z) <= 68]
stable = [chart_point(z) for z in tracked if zai.get_i(z) == 0 and z in decay_data and decay_data[z].is_stable
          and 25 <= zai.get_z(z) <= 68]
acts = [activities(inv) for inv in inventories]

fig, ax = plt.subplots(figsize=(8, 5.2))
ax.scatter(*zip(*all_points), marker="s", s=14, color="0.93", linewidths=0)
ax.scatter(*zip(*stable), marker="s", s=14, facecolor="none", edgecolor="0.2", linewidths=0.6)
norm = LogNorm(1e-6, 1)
dots = ax.scatter([], [], marker="s", s=14, c=[], cmap="inferno", norm=norm, linewidths=0)
fig.colorbar(dots, ax=ax, label="activity / highest activity", pad=0.02)
title = ax.set_title("")
ax.set_xlabel("neutrons N")
ax.set_ylabel("protons Z")
ax.set_xlim(32, 108)
ax.set_ylim(24, 69)
ax.set_aspect("equal")
ax.text(0.01, 0.98, "outlined squares: stable nuclides", transform=ax.transAxes, va="top", fontsize=8)
total = ax.text(0.99, 0.02, "", transform=ax.transAxes, ha="right", fontsize=9)
fig.tight_layout()


def draw(i):
    highest = max(acts[i].values())
    points = sorted(((p, a/highest) for p, a in acts[i].items()), key=lambda item: item[1])
    points = [(p, a) for p, a in points if a > norm.vmin]
    dots.set_offsets([p for p, _ in points] or np.empty((0, 2)))
    dots.set_array(np.array([a for _, a in points]))
    title.set_text(f"Fission products of U-235, {time_label(times[i])} after the fissions")
    total.set_text(f"total activity of {FISSIONS:.0e} fissions: {sum(acts[i].values()):.1e} Bq")
    return dots, title, total


animation = FuncAnimation(fig, draw, frames=list(frames) + [len(times) - 1]*10, blit=False)
animation.save("fission_burst_chart.gif", writer=PillowWriter(fps=10), dpi=80)
print("fission_burst_chart.gif")
