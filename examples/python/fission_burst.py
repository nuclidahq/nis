"""
The fission products of a burst of U-235 fissions (thermal neutrons), from 1 second to 1000 years.

It makes 2 things:
- fission_burst_heat.png: the decay heat of the fission products, with the Way-Wigner approximation.
- fission_burst_chart.gif: the chart of the nuclides, with the activity of each fission product.
  The short-lived nuclides far from stability decay first, and the decay chains move to the stable nuclides.
  The colour is relative to the most active nuclide at that time, because the total activity falls by 10 orders.

The first run downloads the JEFF-4.0 decay data and fission yields (nis.data.download).

Run it with:
    uv run python examples/python/fission_burst.py
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import LogNorm

import plot_style
import nispy as nis

core = nis.core
zai = nis.zai

FISSIONS = 1e20
YEAR = 365.25*24*3600
MEV = 1.602176634e-13   # J

# the data
files = nis.data.download("jeff4", parts=["decay", "nfy"])
decay_data = core.decay_data_from_file(files["decay"])
decay_mat = core.decay_mat(decay_data)
energy_data = core.decay_energy_data(decay_data)
yields = core.fission_yields_from_file(files["nfy"])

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
plot_style.use()
fig, ax = plt.subplots(figsize=(8, 5))
fig.subplots_adjust(left=0.1, right=0.97, top=0.76, bottom=0.11)
ax.loglog(times, [h.total/FISSIONS/MEV for h in heat], color=plot_style.COLORS[0], label="Total", zorder=4)
ax.loglog(times, [h.light_particle/FISSIONS/MEV for h in heat], color=plot_style.COLORS[1], lw=1.5,
          label="Beta (light particles)", zorder=3)
ax.loglog(times, [h.electromagnetic/FISSIONS/MEV for h in heat], color=plot_style.COLORS[2], lw=1.5,
          label="Gamma (electromagnetic)", zorder=3)
ww = (times > 10) & (times < 1e7)
ax.loglog(times[ww], 2.66*times[ww]**-1.2, color=plot_style.INK_2, lw=1.5, dashes=(6, 4), zorder=5,
          label="Way-Wigner, 2.66 t$^{-1.2}$")
ax.set_xlim(1, times[-1])
ax.set_ylim(1e-11, 10)
ax.set_xlabel("Time after the fissions (s)")
ax.set_ylabel("Decay heat (MeV/s per fission)")
ax.grid(which="minor", visible=False)
ax.legend(loc="upper right", handlelength=2.2)
# the same times in words, on the top axis
top = ax.secondary_xaxis("top")
top.set_xticks([60, 3600, 86400, YEAR, 100*YEAR], ["1 min", "1 h", "1 day", "1 year", "100 years"])
top.minorticks_off()
top.tick_params(length=0, colors=plot_style.INK_2)
top.spines["top"].set_visible(False)
plot_style.titles(fig, "Decay heat of the U-235 fission products",
                  "The heat of each fission, after a short burst of fissions with thermal neutrons. Data: JEFF-4.0.")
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
in_view = [z for z in tracked if zai.get_i(z) == 0 and 25 <= zai.get_z(z) <= 68]
all_points = [chart_point(z) for z in in_view]
stable = [chart_point(z) for z in in_view if z in decay_data and decay_data[z].is_stable]
acts = [activities(inv) for inv in inventories]

fig, ax = plt.subplots(figsize=(8, 5.6))
fig.subplots_adjust(left=0.08, right=0.98, top=0.82, bottom=0.09)
square = dict(marker="s", s=16, linewidths=0)
ax.scatter(*zip(*all_points), color=plot_style.EMPTY, **square)
norm = LogNorm(1e-6, 1)
dots = ax.scatter([], [], c=[], cmap=plot_style.BLUES, norm=norm, zorder=2, **square)
ax.scatter(*zip(*stable), marker="s", s=16, facecolor="none", edgecolor=plot_style.INK, linewidths=0.7, zorder=3)
ax.set_xlim(32, 108)
ax.set_ylim(24, 69)
ax.set_aspect("equal")
ax.grid(False)
for side in ["left", "bottom"]:
    ax.spines[side].set_visible(False)
ax.set_xlabel("Neutrons (N)")
ax.set_ylabel("Protons (Z)")

# the time, large, in the empty corner. The colour scale in the other corner.
clock = ax.text(0.02, 0.97, "", transform=ax.transAxes, va="top", fontsize=22, fontweight="semibold")
ax.text(0.02, 0.85, "after the fissions", transform=ax.transAxes, va="top", color=plot_style.INK_2)
total = ax.text(0.02, 0.79, "", transform=ax.transAxes, va="top", color=plot_style.INK_2)
scale = ax.inset_axes([0.66, 0.1, 0.3, 0.035])
fig.colorbar(dots, cax=scale, orientation="horizontal")
scale.set_title("Activity, relative to the most active", fontsize=9, color=plot_style.INK_2, loc="left")
scale.set_xticks([1e-6, 1e-3, 1], ["10$^{-6}$", "10$^{-3}$", "1"])
scale.minorticks_off()
scale.tick_params(length=0, colors=plot_style.INK_2, labelsize=9)
scale.grid(False)
for spine in scale.spines.values():
    spine.set_visible(False)
ax.scatter([0.665], [0.25], marker="s", s=16, facecolor="none", edgecolor=plot_style.INK, linewidths=0.7,
           transform=ax.transAxes, clip_on=False)
ax.text(0.68, 0.25, "Stable nuclide", transform=ax.transAxes, va="center", fontsize=9, color=plot_style.INK_2)
plot_style.titles(fig, "U-235 fission products on the chart of the nuclides",
                  "10$^{20}$ fissions. The short-lived nuclides decay first, and the chains move to stability. Data: JEFF-4.0.")


def draw(i):
    highest = max(acts[i].values())
    points = sorted(((p, a/highest) for p, a in acts[i].items()), key=lambda item: item[1])
    points = [(p, a) for p, a in points if a > norm.vmin]
    dots.set_offsets([p for p, _ in points] or np.empty((0, 2)))
    dots.set_array(np.array([a for _, a in points]))
    clock.set_text(time_label(times[i]))
    total.set_text(f"Total activity {sum(acts[i].values()):.1e} Bq")
    return dots, clock, total


animation = FuncAnimation(fig, draw, frames=list(frames) + [len(times) - 1]*10, blit=False)
animation.save("fission_burst_chart.gif", writer=PillowWriter(fps=10), dpi=90)
print("fission_burst_chart.gif")
