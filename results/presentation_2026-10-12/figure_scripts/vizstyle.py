"""Shared plotting style and output paths for the cellfidelity figure set."""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Paths are anchored to THIS FILE, never to the working directory, so the
# figure scripts run the same from the repository root, from this folder, or
# from anywhere else.
HERE = Path(__file__).resolve().parent
PRESENTATION = HERE.parent                      # results/presentation_2026-10-12/
REPO = HERE.parents[2]                          # the repository root
REPO_ROOT = str(REPO) + os.sep                  # for scripts that read committed data


def figure_dir(name, env_var):
    """The directory a figure script writes to, created if it is missing.

    Defaults to <presentation>/<name>; set `env_var` to write somewhere else.
    Returns a string with a trailing separator, because the figure scripts
    build their filenames by concatenation.
    """
    d = Path(os.environ.get(env_var) or PRESENTATION / name)
    d.mkdir(parents=True, exist_ok=True)
    return str(d) + os.sep

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

# categorical slots (light)
C1 = "#2a78d6"   # blue
C2 = "#eb6834"   # orange
C3 = "#1baf7a"   # aqua
C4 = "#eda100"   # yellow
C5 = "#e87ba4"   # magenta
C6 = "#008300"   # green
C7 = "#6250d6"   # violet
C8 = "#e34948"   # red
CAT = [C1, C2, C3, C4, C5, C6, C7, C8]

GOOD = "#0ca30c"
WARNING = "#fab219"
SERIOUS = "#ec835a"
CRITICAL = "#d03b3b"

# sequential blue ramp
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#2a78d6", "#1c5cab", "#104281"]

plt.rcParams.update({
    "figure.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "font.family": "DejaVu Sans",
    "font.size": 10.5,
    "axes.titlesize": 12.5,
    "axes.titleweight": "bold",
    "axes.titlecolor": INK,
    "axes.labelsize": 10.5,
    "axes.labelcolor": INK2,
    "axes.edgecolor": AXIS,
    "axes.linewidth": 1.0,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "xtick.labelcolor": INK2,
    "ytick.labelcolor": INK2,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "legend.frameon": False,
    "legend.fontsize": 9.5,
    "legend.labelcolor": INK2,
    "grid.color": GRID,
    "grid.linewidth": 0.9,
    "lines.linewidth": 2.0,
    "lines.markersize": 8,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.25,
})


def clean(ax, grid="y", bottom=True, left=True):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(bottom)
    ax.spines["left"].set_visible(left)
    if grid in ("y", "both"):
        ax.yaxis.grid(True, zorder=0)
    if grid in ("x", "both"):
        ax.xaxis.grid(True, zorder=0)
    ax.set_axisbelow(True)
    return ax


def caption(fig, text, y=-0.02):
    fig.text(0.5, y, text, ha="center", va="top", color=MUTED,
             fontsize=8.8, wrap=True)


def bar_ends(ax, bars, radius=0.0):
    """Placeholder: matplotlib bars kept square; spacing handled by width."""
    return bars
