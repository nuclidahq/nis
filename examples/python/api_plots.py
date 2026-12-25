"""
The plots of the simple API, for the documentation: the results of an irradiation, a comparison of two libraries,
and a cross section with its final states.

    python examples/python/api_plots.py

It writes api_result.png, api_compare.png and api_cross_section.png in the current folder.
"""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from cycler import cycler

import nispy as nis
import plot_style

plot_style.use()
plt.rcParams["axes.prop_cycle"] = cycler(color=plot_style.COLORS)     # the plots of nispy use C0, C1, ...

tungsten = nis.Material("W", mass="1 kg")
setup = dict(spectrum="14 MeV", flux=1e14, time="1 y")

# 1. the activity and the decay heat after the irradiation
result = nis.irradiate(tungsten, cooling=["1 h", "1 d", "30 d", "1 y", "10 y"], **setup)
axes = result.plot()
axes[0].figure.savefig("api_result.png", dpi=150)

# 2. the same with W182(n,2n) 10 % higher
lib = nis.Library("jeff4")
higher = lib.copy("W182(n,2n) +10 %")
higher.reaction("W182", "n,2n").scale(1.1)
comparison = nis.compare(tungsten, {"JEFF-4.0": lib, "W182(n,2n) +10 %": higher},
                         cooling=["1 d", "30 d", "1 y", "10 y"], **setup)
axes = comparison.plot()
axes[0].figure.savefig("api_compare.png", dpi=150)

# 3. Au197(n,g): the total, and the cross section to each final state
ax = lib.reaction("Au197", "n,g").plot()
ax.figure.savefig("api_cross_section.png", dpi=150)
