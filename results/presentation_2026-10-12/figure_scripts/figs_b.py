"""Figures 10-17: the traps that would have fooled us, and design schematics."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch
from vizstyle import *

OUT = figure_dir("figures", "CELLFIDELITY_FIG_OUT")
SLIDE_MODE = False


# ---------------------------------------------------------------- fig 10
def fig10():
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.9))
    fig.subplots_adjust(wspace=0.45)

    ax = axes[0]
    ax.bar([0], [0.15], 0.5, color=C1, zorder=3, edgecolor=SURFACE, lw=2)
    ax.bar([1], [1.36], 0.5, color=C2, zorder=3, edgecolor=SURFACE, lw=2)
    ax.bar([1], [1.10], 0.5, color=SURFACE, zorder=4, edgecolor=SURFACE, lw=0)
    ax.bar([1], [1.36 - 1.10], 0.5, bottom=1.10, color=C2, zorder=5,
           edgecolor=SURFACE, lw=2)
    ax.text(0, 0.21, "0.15", ha="center", fontsize=10, color=INK2)
    ax.text(1, 1.42, "1.10 – 1.36", ha="center", fontsize=10, color=INK2)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["held-out\nprimary study", "engineered\npopulations"])
    ax.set_ylabel("distance past the null median (null spreads)")
    ax.set_ylim(0, 1.75)
    ax.set_title("What was actually measured")
    clean(ax)

    ax = axes[1]
    ax.bar([0], [0.374], 0.5, color=C1, zorder=3, edgecolor=SURFACE, lw=2)
    ax.bar([1], [0.023], 0.5, color=C2, zorder=3, edgecolor=SURFACE, lw=2)
    ax.axhline(0.5, color=INK2, ls="--", lw=1.4, zorder=4)
    ax.text(1.45, 0.545, "a faithful population scores 0.50", color=INK2,
            fontsize=9, ha="right")
    ax.text(0, 0.39, "0.374", ha="center", fontsize=10, color=INK2)
    ax.text(1, 0.045, "0.013 – 0.023", ha="center", fontsize=10, color=INK2)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["held-out\nprimary study", "engineered\npopulations"])
    ax.set_ylabel("fidelity score (percentile against the null)")
    ax.set_ylim(0, 0.66)
    ax.set_title("What the score reported")
    clean(ax)

    fig.suptitle("Trap: the percentile is a calibrated yes/no, not a magnitude",
                 fontsize=13, fontweight="bold", color=INK, y=1.04)
    caption(fig, "Eightfold in displacement becomes twenty-fivefold in score. A score of 0.015 looks catastrophic and the\n"
                 "underlying displacement is moderate — percentiles compress once a population leaves the body of the null.\n"
                 "Report the displacement alongside the score, or the magnitude is lost.", y=-0.12)
    fig.savefig(OUT + "fig10_percentile_compression.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 11
def fig11():
    fig, ax = plt.subplots(figsize=(8.4, 4.0))
    items = [("HVG+PCA\nmarginal", 0.28, 0.33, C8),
             ("HVG+PCA\npaired within fold", 0.04, 0.08, C3),
             ("UCE\nmarginal", 3.3, 7.2, C8),
             ("UCE\npaired within fold", 0.058, 0.069, C3)]
    x = np.arange(4)
    for xi, (lab, lo, hi, c) in zip(x, items):
        ax.plot([xi, xi], [lo, hi], color=c, lw=16, solid_capstyle="round", zorder=4)
        ax.text(xi, hi * 1.45, f"{lo:g} – {hi:g}", ha="center", fontsize=9.5, color=INK2,
                bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1.5))
    ax.axhline(0.141, color=INK2, ls="--", lw=1.4, zorder=3)
    ax.text(3.45, 0.165, "the effect being\nmeasured (0.141)", color=INK2, fontsize=9,
            ha="right", va="bottom", bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1.5))
    ax.set_yscale("log")
    ax.set_xticks(x); ax.set_xticklabels([i[0] for i in items])
    ax.set_ylabel("SD of the estimate across folds  (log scale)")
    ax.set_ylim(0.02, 30)
    ax.set_title("Trap: fold scatter swamps the comparison — pairing removes it")
    h = [plt.Line2D([], [], color=C8, lw=8, label="marginal (each population scored on its own)"),
         plt.Line2D([], [], color=C3, lw=8, label="paired (both populations share the fold)")]
    ax.legend(handles=h, loc="upper left")
    clean(ax)
    caption(fig, "Each analysis fold builds its own reference and its own null, so the fold's scale enters every marginal estimate.\n"
                 "Subtracting the two populations within a fold cancels that scale. Under UCE the marginal noise is fifty times\n"
                 "the effect; paired, it is half of it. This is not a refinement — without pairing there is no measurement.", y=-0.08)
    fig.savefig(OUT + "fig11_marginal_vs_paired.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 12
def fig12():
    fig, ax = plt.subplots(figsize=(8.6, 3.3))
    rows = [("paired within fold\n(d113 clone difference)", 0.167, 0.069, C3),
            ("marginal\n(anchor, scored on its own)", 1.68, 7.19, C8)]
    y = np.arange(2)
    for yi, (lab, m, sd, c) in zip(y, rows):
        ax.errorbar(m, yi, xerr=sd, fmt="o", color=c, ms=11, lw=2.6,
                    capsize=6, capthick=2.2, zorder=4)
        ax.text(m + sd + 0.6, yi, f"{m:.3f} ± {sd:.3f}", ha="left", va="center", fontsize=9.5, color=INK2)
    ax.axvline(0, color=INK2, ls="--", lw=1.4, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlabel("estimate in null spreads, UCE representation")
    ax.set_xlim(-9.5, 13.5)
    ax.set_ylim(-0.6, 1.7)
    ax.set_title("Trap: the normalisation assumes the null has spread")
    clean(ax, grid="x")
    caption(fig, "In UCE's space the study-level null collapses — its 10–90% width is 6% of its median, against a 0.10 warning\n"
                 "threshold — so dividing by it inflates everything. The anchor, a population known to be correct, came back at\n"
                 "1.68 with an SD four times the estimate. Paired differences are exempt: both populations share the fold's\n"
                 "denominator, so it cancels. A second, unplanned argument for pairing.", y=-0.14)
    fig.savefig(OUT + "fig12_null_scale.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 13
def fig13():
    fig, ax = plt.subplots(figsize=(8.4, 2.9))
    items = [("majority vote\n(> 50% of neighbours)", 0.046, 0.224, C8),
             ("plurality vote\n(most common label)", 0.445, 0.672, C3)]
    y = np.arange(2)[::-1]
    for yi, (lab, lo, hi, c) in zip(y, items):
        ax.plot([lo, hi], [yi, yi], color=c, lw=18, solid_capstyle="round", zorder=4)
        ax.text(hi + 0.045, yi, f"{lo:.1%} – {hi:.1%}", va="center", fontsize=10, color=INK2)
    ax.set_yticks(y); ax.set_yticklabels([i[0] for i in items])
    ax.set_xlim(0, 0.98)
    ax.set_ylim(-0.62, 1.62)
    ax.set_xticks(np.arange(0, 0.81, 0.2))
    ax.xaxis.set_major_formatter(lambda v, p: f"{v:.0%}")
    ax.set_xlabel("on-target fraction, same cells, same reference")
    ax.set_title("Trap: the vote rule, not the cells")
    clean(ax, grid="x")
    caption(fig, "With 23 reference cell types in play, requiring an outright majority is a statement about how many classes\n"
                 "exist, not about how good the cells are. Equal cell caps across types fix the vote — and break the reference\n"
                 "density, which has its own sign-flipping trap. The two cannot be optimised independently.", y=-0.10)
    fig.savefig(OUT + "fig13_vote_rule.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 14
def fig14():
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8))
    fig.subplots_adjust(wspace=0.38)

    ax = axes[0]
    ax.bar([0], [0.74], 0.46, color=C8, zorder=3, edgecolor=SURFACE, lw=2)
    ax.bar([1], [0.494], 0.46, color=C3, zorder=3, edgecolor=SURFACE, lw=2)
    ax.axhline(0.5, color=INK2, ls="--", lw=1.4, zorder=4)
    ax.text(1.45, 0.845, "true value = 0.50", color=INK2, fontsize=9, ha="right")
    ax.text(0, 0.765, "0.74", ha="center", fontsize=10.5, color=INK2, fontweight="bold")
    ax.text(1, 0.52, "0.494", ha="center", fontsize=10.5, color=INK2, fontweight="bold")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["embedding fit once\non the full reference", "embedding refit\nper fold"])
    ax.set_ylabel("fidelity score of a population known to be 0.50")
    ax.set_ylim(0, 0.96)
    ax.set_title("Fitting leaks the query in")
    clean(ax)

    ax = axes[1]
    d = [30, 200]
    v = [0.51, -0.17]
    ax.plot(d, v, "-o", color=C2, zorder=4)
    ax.axhline(0, color=INK2, ls="--", lw=1.4, zorder=3)
    ax.text(30, 0.56, "+0.51", ha="center", fontsize=10.5, color=INK2, fontweight="bold")
    ax.text(200, -0.25, "−0.17", ha="center", fontsize=10.5, color=INK2, fontweight="bold")
    ax.set_xlabel("reference cells per study per cell type")
    ax.set_ylabel("measured displacement (null spreads)")
    ax.set_xlim(0, 230)
    ax.set_ylim(-0.4, 0.75)
    ax.set_title("Reference density flips the sign")
    clean(ax)

    fig.suptitle("Two traps in how the reference is built",
                 fontsize=13, fontweight="bold", color=INK, y=1.04)
    caption(fig, "Left: a learned embedding fit once on the whole reference carries query information into the coordinates and\n"
                 "reports a faithful population as better than faithful. Right: the same query moves from clearly outside the\n"
                 "reference to slightly inside it when the reference is made denser. Both are properties of the pipeline, not\n"
                 "of the cells — which is why every number in this deck is reported with the construction that produced it.", y=-0.13)
    fig.savefig(OUT + "fig14_reference_traps.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 15
def fig15():
    fig, ax = plt.subplots(figsize=(8.6, 4.2))
    lines = ["line A", "line B", "line C", "line D"]
    types = ["AT2", "AT1", "basal"]
    shade = [0.10, 0.45, 0.25, 0.70]      # each line's shared batch draw
    extra = [0.0, 0.0, 0.0, 0.35]          # line D has a lineage-specific gap in AT1
    for i, ln in enumerate(lines):
        for j, ty in enumerate(types):
            v = shade[i] + (extra[i] if (i == 3 and j == 1) else 0)
            col = SEQ[min(int(v * 6), 6)]
            ax.add_patch(Rectangle((j, -i), 0.9, 0.9, facecolor=col,
                                   edgecolor=SURFACE, lw=3, zorder=3))
    ax.set_xlim(-0.15, 3.9)
    ax.set_ylim(-3.25, 1.35)
    for j, ty in enumerate(types):
        ax.text(j + 0.45, 1.05, ty, ha="center", fontsize=11, color=INK, fontweight="bold")
    for i, ln in enumerate(lines):
        ax.text(-0.12, -i + 0.45, ln, ha="right", va="center", fontsize=11, color=INK)
    ax.annotate("", xy=(3.35, 0.45), xytext=(3.35, -2.55),
                arrowprops=dict(arrowstyle="<->", color=INK2, lw=1.6))
    ax.text(3.45, -1.05, "a whole row shifting\n= that line's batch draw\n(shared across lineages)",
            fontsize=9.5, color=INK2, va="center")
    ax.annotate("", xy=(1.45, -2.75), xytext=(1.45, -3.1),
                arrowprops=dict(arrowstyle="-", color=CRITICAL, lw=2))
    ax.text(1.45, -3.2, "one cell shifting = a lineage-specific fidelity gap",
            ha="center", fontsize=9.5, color=CRITICAL)
    ax.axis("off")
    ax.set_title("A crossed line × cell-type design separates the two", pad=18)
    sm = plt.cm.ScalarMappable(cmap=plt.matplotlib.colors.ListedColormap(SEQ))
    cb = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.22)
    cb.set_ticks([0, 1]); cb.set_ticklabels(["faithful", "far from primary"])
    cb.ax.tick_params(labelsize=9, colors=INK2, length=0)
    cb.outline.set_visible(False)
    caption(fig, "Differentiate every line into every lineage and a line's shared technical draw shows up as a whole row moving\n"
                 "together, while a real fidelity gap shows up in one cell of the grid. With a single lineage the two are the same\n"
                 "number and cannot be told apart — which is the situation most published comparisons are in.", y=0.02)
    fig.savefig(OUT + "fig15_crossed_design.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 16
def fig16():
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.6),
                             gridspec_kw={"width_ratios": [1.45, 1]})
    fig.subplots_adjust(wspace=0.32)

    ax = axes[0]
    n = 7
    for k in range(n):
        held = (k == 2)
        ax.add_patch(Rectangle((k * 1.0, 0), 0.82, 0.8,
                               facecolor=C2 if held else SEQ[2],
                               edgecolor=SURFACE, lw=2.5, zorder=3))
        ax.text(k * 1.0 + 0.41, 0.4, f"S{k+1}", ha="center", va="center",
                fontsize=10, color="white" if held else INK, fontweight="bold", zorder=4)
    ax.text(2.41, 1.05, "held out,\nscored as if unknown", ha="center", fontsize=9.5, color=C2)
    ax.text(3.6, -0.42, "the other six build the reference and the null", ha="center",
            fontsize=9.5, color=INK2)
    ax.text(-0.1, -0.95, "repeat, holding out each study in turn → one null score per pair",
            fontsize=9.5, color=INK2)
    ax.set_xlim(-0.2, 7.1); ax.set_ylim(-1.25, 1.55)
    ax.axis("off")
    ax.set_title("Leave one study out", pad=10)

    ax = axes[1]
    rng = np.random.default_rng(7)
    vals = np.clip(rng.normal(0.5, 0.22, 4000), 0, 1)
    ax.hist(vals, bins=24, color=SEQ[2], edgecolor=SURFACE, lw=1.4, zorder=3)
    ax.set_ylim(0, 680)
    ax.annotate("an engineered\npopulation lands here",
                xy=(0.025, 120), xytext=(0.145, 430),
                arrowprops=dict(arrowstyle="->", color=CRITICAL, lw=1.6),
                fontsize=9.5, color=CRITICAL)
    ax.set_xlabel("fidelity score")
    ax.set_yticks([])
    ax.set_title("What honest between-lab variation looks like", pad=10)
    clean(ax, grid="x", left=False)

    fig.suptitle("The yardstick: how far apart genuine primary studies already sit",
                 fontsize=13, fontweight="bold", color=INK, y=1.05)
    caption(fig, "The null is built from real primary data only, so it measures the distance between honest laboratories.\n"
                 "A query is then asked a calibrated question: is it further from the reference than primary studies are from\n"
                 "each other? (Right panel is a schematic of the null's shape, not a measured histogram.)", y=-0.16)
    fig.savefig(OUT + "fig16_loso_null.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 17
def fig17():
    fig, ax = plt.subplots(figsize=(8.8, 4.0))
    cells = [("B2  (corrected)", "C11  (mutant)")]
    cols = {"d30": C1, "d113": C2}
    for j, (tp, date) in enumerate([("day 30", "collected 2018-09-25"),
                                    ("day 113", "collected 2019-10-29")]):
        for i, gt in enumerate(["B2  (corrected)", "C11  (mutant)"]):
            c = C1 if j == 0 else C2
            ax.add_patch(FancyBboxPatch((j * 1.25, -i * 0.9), 1.0, 0.72,
                                        boxstyle="round,pad=0.015,rounding_size=0.04",
                                        facecolor=c, edgecolor=SURFACE, lw=3, zorder=3))
            ax.text(j * 1.25 + 0.5, -i * 0.9 + 0.36, gt.split("  ")[0],
                    ha="center", va="center", color="white", fontsize=12,
                    fontweight="bold", zorder=4)
        ax.text(j * 1.25 + 0.5, 0.95, tp, ha="center", fontsize=11.5,
                color=INK, fontweight="bold")
        ax.text(j * 1.25 + 0.5, 0.80, date, ha="center", fontsize=9, color=MUTED)
    ax.text(-0.08, 0.36, "corrected", ha="right", va="center", fontsize=10.5, color=INK2)
    ax.text(-0.08, -0.54, "mutant", ha="right", va="center", fontsize=10.5, color=INK2)

    ax.annotate("", xy=(1.18, -1.05), xytext=(1.07, -1.05),
                arrowprops=dict(arrowstyle="-", color=SURFACE, lw=0))
    ax.annotate("", xy=(2.25, -1.12), xytext=(0.0, -1.12),
                arrowprops=dict(arrowstyle="<->", color=CRITICAL, lw=1.8))
    ax.text(1.12, -1.26, "13 months and a separate\ndifferentiation apart",
            ha="center", va="top", fontsize=10.5, color=CRITICAL, fontweight="bold")

    if not SLIDE_MODE:
        ax.text(2.60, 0.30,
            "Crossed, which is what makes\nthe isogenic pair worth anything:\n"
            "both genotypes appear in both\nbatches.\n\n"
            "But timepoint is perfectly\nconfounded with differentiation,\n"
            "so a change between day 30 and\nday 113 cannot be read as\nmaturation.\n\n"
            "7,337 cells · 2 clones ·\none differentiation each",
            fontsize=9.5, color=INK2, va="top")
    ax.set_xlim(-0.75, 4.65 if not SLIDE_MODE else 2.55)
    ax.set_ylim(-1.75, 1.25)
    ax.axis("off")
    ax.set_title("GSE160801 — SFTPC I73T, what the design can and cannot support", pad=16)
    fig.savefig(OUT + "fig17_dataset_layout.png")
    plt.close(fig)


ALL = [fig10, fig11, fig12, fig13, fig14, fig15, fig16, fig17]
SINGLE_PANEL = {"fig11", "fig12", "fig13", "fig15", "fig17"}

if __name__ == "__main__":
    for f in ALL:
        f()
        print("ok", f.__name__)
