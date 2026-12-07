"""Figures 1-9: calibration, power, and the SFTPC results."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from vizstyle import *

OUT = figure_dir("figures", "CELLFIDELITY_FIG_OUT")
UP = REPO_ROOT          # the study-count CSVs below are committed to this repo

at2 = pd.read_csv(UP + "results/study_count_AT2/study_count_AT2.csv")
at1 = pd.read_csv(UP + "results/study_count_AT1/study_count_AT1.csv")

# ciliated: only rep 0 is available locally (published md table)
cil = pd.DataFrame({
    "n_studies": [3, 5, 7, 9, 10],
    "cell_pc_median": [0.525, 0.550, 0.483, 0.509, 0.512],
    "study_null_mean": [0.504, 0.485, 0.492, 0.438, 0.545],
    "study_null_sd": [0.285, 0.273, 0.261, 0.239, 0.295],
    "study_null_bimodality": [0.333, 0.450, 0.350, 0.250, 0.450],
    "shift_n3": [np.nan, 0.500, 0.475, 0.475, 0.575],
    "shift_n5": [np.nan, 0.400, 0.375, 0.350, 0.425],
    "shift_n10": [np.nan, 0.300, 0.275, 0.250, 0.275],
    "shift_n20": [np.nan, 0.225, 0.200, 0.200, 0.225],
})

ON = C1          # on-target
OFF = C2         # off-target, a different real cell type
OOD = C7         # matches nothing in the reference


# ---------------------------------------------------------------- fig 01
def fig01():
    fig, ax = plt.subplots(figsize=(8.2, 3.4))
    labels = ["Cell as the unit\n(the literature default)", "Line as the unit\n(correct)"]
    p = [3.7e-263, 0.60]
    v = [-np.log10(x) for x in p]
    cols = [CRITICAL, GOOD]
    b = ax.barh(labels, v, color=cols, height=0.5, zorder=3)
    ax.axvline(-np.log10(0.05), color=INK2, ls="--", lw=1.4, zorder=4)
    ax.text(-np.log10(0.05) + 6, 0.5, "α = 0.05", color=INK2, fontsize=9.5, va="center")
    ax.text(v[0] - 6, 0, "p = 3.7 × 10⁻²⁶³", color="white", fontsize=11,
            fontweight="bold", ha="right", va="center", zorder=5)
    ax.text(v[1] + 5, 1, "p = 0.60", color=INK, fontsize=11,
            fontweight="bold", va="center", zorder=5)
    ax.set_xlabel("evidence against the null,  −log₁₀(p)")
    ax.set_xlim(0, 290)
    ax.set_title("Simulated data with no true fidelity gap")
    clean(ax, grid="x")
    ax.invert_yaxis()
    caption(fig, "Both tests see the same simulated cells, in which the engineered and primary\n"
                 "populations were drawn from one distribution. Treating each cell as independent\n"
                 "manufactures 263 orders of magnitude of evidence for a difference that is not there.",
            y=-0.08)
    fig.savefig(OUT + "fig01_pseudoreplication.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 02
def fig02():
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8), sharey=True)
    for ax, df, name in zip(axes, [at2, at1], ["AT2", "AT1"]):
        g = df.groupby("n_studies")
        for col, c, lab in [("cell_pc_median", C1, "positive control (cell percentile)"),
                            ("study_null_mean", C2, "study-level null mean")]:
            m = g[col].mean()
            lo = g[col].min()
            hi = g[col].max()
            ax.plot(m.index, m.values, "-o", color=c, label=lab, zorder=4)
            ax.fill_between(m.index, lo.values, hi.values, color=c, alpha=0.15, lw=0, zorder=2)
        ax.axhline(0.5, color=INK2, ls="--", lw=1.4, zorder=3)
        ax.set_title(name)
        ax.set_xlabel("reference studies")
        ax.set_xticks(sorted(df["n_studies"].unique()))
        clean(ax)
    axes[0].set_ylabel("fidelity score")
    axes[0].set_ylim(0.30, 0.70)
    axes[0].text(3.05, 0.335, "correct value = 0.50", color=INK2, fontsize=9)
    axes[1].legend(loc="upper center", bbox_to_anchor=(-0.1, -0.22), ncol=2)
    fig.suptitle("The null stays calibrated however few studies it is built from",
                 fontsize=13, fontweight="bold", color=INK, y=1.02)
    caption(fig, "Shaded band spans 5 independent repetitions. A correctly calibrated population scores 0.50.\n"
                 "Calibration is not what study count costs you — power is.", y=-0.16)
    fig.savefig(OUT + "fig02_calibration_holds.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 03
def fig03():
    lineages = ["AT1\n(5 studies)", "AT2\n(7 studies)", "ciliated\n(10 studies)"]
    five = [0.260, 0.315, 0.315]
    ten = [0.200, 0.230, 0.220]
    x = np.arange(3)
    w = 0.34
    fig, ax = plt.subplots(figsize=(7.6, 4.0))
    ax.bar(x - w/2 - 0.012, five, w, color=C1, label="5 independent lines",
           edgecolor=SURFACE, lw=2, zorder=3)
    ax.bar(x + w/2 + 0.012, ten, w, color=C2, label="10 independent lines",
           edgecolor=SURFACE, lw=2, zorder=3)
    for xi, a, b in zip(x, five, ten):
        ax.text(xi - w/2 - 0.012, a + 0.008, f"{a:.3f}", ha="center", fontsize=9.5, color=INK2)
        ax.text(xi + w/2 + 0.012, b + 0.008, f"{b:.3f}", ha="center", fontsize=9.5, color=INK2)
    ax.set_xticks(x); ax.set_xticklabels(lineages)
    ax.set_ylabel("smallest detectable gap (score units)")
    ax.set_ylim(0, 0.40)
    ax.set_title("What a study can actually detect")
    ax.legend(loc="upper left", ncol=1)
    clean(ax)
    caption(fig, "A faithful population scores 0.50, so a required gap of 0.315 means only a gap of more than\n"
                 "two-thirds of the way to a perfect score is visible. Doubling the lines buys more than\n"
                 "doubling the reference studies: lines bind, studies do not.  α = 0.05, 80% power.", y=-0.06)
    fig.savefig(OUT + "fig03_power_headline.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 04
def fig04():
    fig, ax = plt.subplots(figsize=(7.6, 4.0))
    nl = [3, 5, 10, 20]
    cols = ["shift_n3", "shift_n5", "shift_n10", "shift_n20"]
    for df, n_s, c, lab in [(at2, 7, C1, "AT2, 7 studies"),
                            (at1, 5, C2, "AT1, 5 studies")]:
        sub = df[df["n_studies"] == n_s]
        y = [sub[c2].mean() for c2 in cols]
        ax.plot(nl, y, "-o", color=c, label=lab, zorder=4)
    ax.set_xscale("log")
    ax.xaxis.set_minor_locator(plt.NullLocator())
    ax.set_xticks(nl); ax.set_xticklabels([str(n) for n in nl])
    ax.set_xlabel("independent cell lines")
    ax.set_ylabel("smallest detectable gap (score units)")
    ax.set_ylim(0, 0.50)
    ax.set_title("Returns on adding lines, at each lineage's real study count")
    ax.legend(loc="upper right")
    clean(ax)
    caption(fig, "Each curve is bootstrapped from that lineage's own empirical study-level null, at the study count that\n"
                 "lineage actually has, and is the mean of five independent repetitions. Ten lines is where the curve\n"
                 "stops paying: the step from 5 to 10 is worth roughly three times the step from 10 to 20.", y=-0.06)
    fig.savefig(OUT + "fig04_power_curve.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 05
def fig05():
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8))
    for ax, col, ylab, ttl in zip(
            axes,
            ["study_null_sd", "study_null_bimodality"],
            ["SD of the study-level null", "fraction of null scores outside [0.2, 0.8]"],
            ["The null is wide", "…and a lot of it is in the tails"]):
        for df, c, lab in [(at2, C1, "AT2"), (at1, C2, "AT1"), (cil, C3, "ciliated")]:
            g = df.groupby("n_studies")[col].mean()
            ax.plot(g.index, g.values, "-o", color=c, label=lab, zorder=4)
        ax.set_xlabel("reference studies")
        ax.set_ylabel(ylab)
        ax.set_title(ttl)
        clean(ax)
    axes[0].legend(loc="lower right")
    fig.suptitle("The null is wide, and that is what costs power",
                 fontsize=13, fontweight="bold", color=INK, y=1.03)
    caption(fig, "Across every study count tested the study-level null has an SD of 0.18–0.30 on a 0–1 score, and 10–45% of its\n"
                 "draws land outside [0.2, 0.8] — each draw is close to asking which of two single batches fell further out.\n"
                 "That width, not any bias, is what sets the detectable gap: the mean sits at 0.5 throughout. Ciliated is a single\n"
                 "repetition, AT2 and AT1 are means of five, so read the levels rather than the wiggle.", y=-0.14)
    fig.savefig(OUT + "fig05_null_degrades.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 06
POPS = ["primary AT2\n(held-out study)", "mutant d30", "corrected d30",
        "corrected d113", "mutant d113"]
ONT = [0.982, 0.445, 0.464, 0.478, 0.672]
OODF = [0.011, 0.265, 0.337, 0.325, 0.253]


def fig06():
    off = [1 - a - b for a, b in zip(ONT, OODF)]
    y = np.arange(len(POPS))[::-1]
    fig, ax = plt.subplots(figsize=(9.0, 4.2))
    ax.barh(y, ONT, color=ON, height=0.58, label="on-target (intended cell type)",
            edgecolor=SURFACE, lw=2, zorder=3)
    ax.barh(y, off, left=ONT, color=OFF, height=0.58,
            label="off-target (a different real cell type)", edgecolor=SURFACE, lw=2, zorder=3)
    ax.barh(y, OODF, left=[a + b for a, b in zip(ONT, off)], color=OOD, height=0.58,
            label="matches nothing in the reference", edgecolor=SURFACE, lw=2, zorder=3)
    for yi, a, b, c in zip(y, ONT, off, OODF):
        if a > 0.08:
            ax.text(a / 2, yi, f"{a:.0%}", ha="center", va="center", color="white",
                    fontsize=10, fontweight="bold", zorder=5)
        if c > 0.08:
            ax.text(a + b + c / 2, yi, f"{c:.0%}", ha="center", va="center", color="white",
                    fontsize=10, fontweight="bold", zorder=5)
    ax.set_yticks(y); ax.set_yticklabels(POPS)
    ax.set_xlim(0, 1.0)
    ax.set_xticks(np.arange(0, 1.01, 0.2))
    ax.xaxis.set_major_formatter(lambda v, p: f"{v:.0%}")
    ax.set_xlabel("fraction of cells")
    ax.set_title("Three readouts, not one fidelity score")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=3)
    clean(ax, grid="x")
    caption(fig, "The held-out primary study is the control: run through the identical pipeline as if it were an unknown\n"
                 "sample, 98% of its cells are correctly identified. A quarter to a third of engineered cells match nothing —\n"
                 "not the wrong cell type, nothing. Off-target cells go overwhelmingly to basal.", y=-0.20)
    fig.savefig(OUT + "fig06_composition.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 07
def fig07():
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 3.9))
    fig.subplots_adjust(wspace=0.75)
    specs = [
        ("on-target fraction", {"anchor": (0.982, 0.987), "eng": ((0.445, 0.672), (0.058, 0.230))}),
        ("matches nothing (OOD)", {"anchor": (0.011, 0.003), "eng": ((0.253, 0.337), (0.547, 0.890))}),
    ]
    for ax, (ttl, d) in zip(axes, specs):
        rows = ["anchor\nHVG+PCA", "anchor\nUCE", "engineered\nHVG+PCA", "engineered\nUCE"]
        y = np.arange(4)[::-1]
        cols = [C1, C2, C1, C2]
        for i, yi in enumerate(y):
            if i < 2:
                v = d["anchor"][i]
                ax.plot([v], [yi], "o", color=cols[i], ms=11, zorder=4)
                ax.text(v + 0.06, yi, f"{v:.3f}", va="center", fontsize=9.5, color=INK2)
            else:
                lo, hi = d["eng"][i - 2]
                ax.plot([lo, hi], [yi, yi], color=cols[i], lw=9, solid_capstyle="round", zorder=4)
                ax.text(hi + 0.07, yi, f"{lo:.0%}–{hi:.0%}", va="center", fontsize=9.5, color=INK2)
        ax.set_yticks(y); ax.set_yticklabels(rows)
        ax.set_xlim(-0.03, 1.30)
        ax.set_xticks(np.arange(0, 1.01, 0.25))
        ax.xaxis.set_major_formatter(lambda v, p: f"{v:.0%}")
        ax.set_title(ttl)
        clean(ax, grid="x")
    h = [plt.Line2D([], [], color=C1, lw=5, label="HVG+PCA (fit per fold)"),
         plt.Line2D([], [], color=C2, lw=5, label="UCE (fit on nothing)")]
    axes[1].legend(handles=h, loc="upper center", bbox_to_anchor=(-0.1, -0.16), ncol=2)
    fig.suptitle("The finding survives a complete change of representation",
                 fontsize=13, fontweight="bold", color=INK, y=1.04)
    caption(fig, "Identical cells, 29,738 of them, none dropped. UCE is a foundation model trained on millions of cells and\n"
                 "fit on no part of this reference. The anchor behaves identically in both spaces, which is what licenses the\n"
                 "comparison; the engineered populations come out worse under UCE. HVG+PCA was the generous choice.", y=-0.17)
    fig.savefig(OUT + "fig07_pca_vs_uce.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 08
def fig08():
    rows = [("d113, on-target cells only", 0.111, 0.019, "0 of 8", C2),
            ("d113, all cells", 0.141, 0.040, "0 of 8", C2),
            ("d30, on-target cells only", 0.042, 0.066, "3 of 8", C1),
            ("d30, all cells", 0.038, 0.044, "1 of 8", C1)]
    y = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(8.6, 3.8))
    for yi, (lab, m, sd, neg, c) in zip(y, rows):
        ax.errorbar(m, yi, xerr=sd, fmt="o", color=c, ms=10, lw=2.4,
                    capsize=5, capthick=2.0, zorder=4)
        ax.text(0.235, yi, f"{m:+.3f} ± {sd:.3f}   ({neg} folds negative)",
                va="center", fontsize=9.5, color=INK2)
    ax.axvline(0, color=INK2, ls="--", lw=1.4, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(-0.05, 0.46)
    ax.set_xticks(np.arange(-0.05, 0.221, 0.05))
    ax.set_xlabel("B2 − C11 distance from the primary reference (null spreads), paired within fold")
    ax.set_title("The two clones differ at day 113, and not at day 30")
    clean(ax, grid="x")
    caption(fig, "Each fold contributes one paired difference, so the fold's own scale cancels. Restricting to on-target cells\n"
                 "removes only a fifth of the day-113 gap and measures the remainder more precisely — the difference is in what\n"
                 "the cells are, not in how many of them are the right type. Day 30 is noise in both readouts.", y=-0.08)
    fig.savefig(OUT + "fig08_paired_folds.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 09
def fig09():
    rows = [("UCE\n1280 dims, cosine", 0.167, 0.069, "0 of 5", C2),
            ("HVG+PCA\nrefit per fold", 0.111, 0.019, "0 of 8", C1)]
    y = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(9.0, 2.5))
    for yi, (lab, m, sd, neg, c) in zip(y, rows):
        ax.errorbar(m, yi, xerr=sd, fmt="o", color=c, ms=11, lw=2.6,
                    capsize=6, capthick=2.2, zorder=4)
        ax.text(0.27, yi, f"{m:+.3f} ± {sd:.3f}   ({neg} folds negative)",
                va="center", fontsize=9.5, color=INK2)
    ax.axvline(0, color=INK2, ls="--", lw=1.4, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(-0.04, 0.52)
    ax.set_xticks(np.arange(0, 0.251, 0.05))
    ax.set_ylim(-0.62, 1.62)
    ax.set_xlabel("day-113 clone difference, on-target cells, paired within fold")
    ax.set_title("Same sign, same ordering, two unrelated representations")
    clean(ax, grid="x")
    caption(fig, "Replicating across representations rules out the representation. It does not manufacture a second\n"
                 "differentiation — see the limits slide.", y=-0.10)
    fig.savefig(OUT + "fig09_replication.png")
    plt.close(fig)


ALL = [fig01, fig02, fig03, fig04, fig05, fig06, fig07, fig08, fig09]
SINGLE_PANEL = {"fig01", "fig03", "fig04", "fig06", "fig08", "fig09"}

if __name__ == "__main__":
    for f in ALL:
        f()
        print("ok", f.__name__)
