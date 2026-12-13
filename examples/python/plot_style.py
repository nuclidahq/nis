"""The plot style of the examples: a clean matplotlib style, and the colours."""

import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap

# colours of the lines, in this order (colour-blind safe as a set)
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
INK = "#191919"          # titles and labels
INK_2 = "#666666"        # axes, ticks, notes
GRID = "#e7e7e7"
EMPTY = "#f1f1f1"        # nuclides that are not there
# one hue, light to dark, for a magnitude
BLUES = LinearSegmentedColormap.from_list(
    "nis_blues", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"])


def font():
    """The first font that is installed: Inter if you have it, else a common sans-serif font."""
    installed = {f.name for f in font_manager.fontManager.ttflist}
    return next((f for f in ["Inter", "Helvetica Neue", "Arial", "Liberation Sans"] if f in installed), "DejaVu Sans")


def use():
    plt.rcParams.update({
        "font.family": font(),
        "font.size": 10,
        "mathtext.default": "regular",      # 10^-3 on the axes in the same font
        "text.color": INK,
        "axes.edgecolor": GRID,
        "axes.labelcolor": INK_2,
        "axes.linewidth": 1,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "xtick.color": INK_2,
        "ytick.color": INK_2,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "xtick.minor.size": 0,
        "ytick.minor.size": 0,
        "xtick.major.pad": 6,
        "ytick.major.pad": 6,
        "lines.linewidth": 2,
        "lines.solid_capstyle": "round",
        "legend.frameon": False,
        "legend.labelcolor": INK_2,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })


def titles(fig, title, subtitle):
    """A title and a subtitle, left-aligned at the top of the figure."""
    fig.text(0.02, 0.97, title, fontsize=14, fontweight="semibold", color=INK, va="top")
    fig.text(0.02, 0.905, subtitle, fontsize=10, color=INK_2, va="top")
