"""Figures 18-20: how each cell is called, where the no-match line comes from,
and a layout preview of the identity map from analysis/09."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from scipy.stats import gaussian_kde
from vizstyle import *

OUT = figure_dir("figures", "CELLFIDELITY_FIG_OUT")
SLIDE_MODE = False

# analysis/09 colour assignments
ON, OFF, OODC = "#2a78d6", "#eda100", "#e34948"
ANCHOR_IN, ANCHOR_LINE = "#d8d7cf", "#6f6e68"
EPS = 2e-3


def _logit(p):
    p = np.clip(np.asarray(p, dtype=np.float64), EPS, 1 - EPS)
    return np.log(p / (1 - p))


def _expit(z):
    return 1.0 / (1.0 + np.exp(-np.asarray(z, dtype=np.float64)))


# ---------------------------------------------------------------- fig 18
def fig18():
    fig, ax = plt.subplots(figsize=(9.6, 5.0))
    ax.set_xlim(0, 10); ax.set_ylim(-0.1, 6.3); ax.axis("off")

    def box(x, y, w, h, text, fc, ec, tc=INK, fs=10, bold=False):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
            boxstyle="round,pad=0.04,rounding_size=0.12",
            facecolor=fc, edgecolor=ec, linewidth=1.6, zorder=3))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, color=tc, zorder=4,
                fontweight="bold" if bold else "normal")

    def arrow(x1, y1, x2, y2, label=None, lx=0, ly=0):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
            arrowstyle="-|>", mutation_scale=13, color=INK2, lw=1.5, zorder=2))
        if label:
            ax.text((x1 + x2) / 2 + lx, (y1 + y2) / 2 + ly, label,
                    fontsize=9.5, color=INK2, ha="center", va="center",
                    bbox=dict(facecolor=SURFACE, edgecolor="none", pad=1.5), zorder=5)

    ax.text(0.15, 6.25, "Two questions, asked in order. Only the second is about identity.",
            fontsize=10.5, color=INK2, va="top", style="italic")

    box(0.15, 4.95, 3.5, 0.9,
        "a cell's 15 nearest neighbours\nin the multi-type primary reference",
        "#eef3f8", "#c7d6e5")
    arrow(1.90, 4.92, 1.90, 4.40)

    box(0.15, 3.45, 3.5, 0.9,
        "is the mean distance past the\n99th percentile of the null?", SURFACE, AXIS)
    box(5.40, 3.50, 4.45, 0.72, "no match  (out of distribution)",
        "#fdecec", OODC, tc="#8d2423", fs=11.5, bold=True)
    arrow(3.68, 3.86, 5.36, 3.86, "yes", ly=0.22)
    ax.text(5.52, 3.30, "\u201cnothing in the reference looks like this.\u201d\n"
                        "A claim of absence \u2014 no label is asserted at all.",
            fontsize=9.5, color=INK2, va="top")

    arrow(1.90, 3.42, 1.90, 2.50, "no", lx=0.34)
    box(0.15, 1.55, 3.5, 0.9,
        "is the target label the strict\nplurality of the 15?", SURFACE, AXIS)

    box(5.40, 1.75, 4.45, 0.62, "on-target", "#e9f1fc", ON, tc="#1b4d8a",
        fs=11.5, bold=True)
    arrow(3.68, 2.12, 5.36, 2.06, "yes", ly=0.22)

    box(5.40, 0.72, 4.45, 0.62, "off-target", "#fdf3dd", OFF, tc="#7a5500",
        fs=11.5, bold=True)
    arrow(3.68, 1.78, 5.36, 1.08, "no", lx=-0.18, ly=-0.20)
    ax.text(5.52, 0.52, "\u201ca real primary lung cell type, just not the one you wanted.\u201d\n"
                        "A positive claim \u2014 the match is good, it is simply labelled Basal.",
            fontsize=9.5, color=INK2, va="top")

    caption(fig, "Out-of-distribution takes precedence: a cell with nothing credible nearby is not counted as a confident\n"
                 "match to whatever happens to be least far away. The vote is a strict plurality \u2014 the target label must beat\n"
                 "every other label outright \u2014 because a majority among 23 reference types is a statement about class count.", y=-0.03)
    fig.savefig(OUT + "fig18_call_rule.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 19
def fig19():
    rng = np.random.default_rng(11)
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.8))
    fig.subplots_adjust(wspace=0.42)

    ax = axes[0]
    d = rng.lognormal(mean=0.0, sigma=0.30, size=40000)
    thr = np.quantile(d, 0.99)
    bins = np.linspace(0, d.max() * 0.72, 70)
    ax.hist(d, bins=bins, color=SEQ[2], edgecolor=SURFACE, lw=0.6, zorder=3)
    ax.hist(d[d > thr], bins=bins, color=OODC, edgecolor=SURFACE, lw=0.6, zorder=4)
    ax.axvline(thr, color=INK2, ls="--", lw=1.5, zorder=5)
    ax.annotate("99th percentile of the null\nstudy's own primary cells",
                xy=(thr, 260), xytext=(1.22, 1300),
                arrowprops=dict(arrowstyle="->", color=INK2, lw=1.4),
                fontsize=9.5, color=INK2, ha="left")
    ax.set_xlabel("distance from the primary reference, this fold")
    ax.set_yticks([])
    ax.set_title("The line is not a chosen distance")
    clean(ax, grid="x", left=False)

    ax = axes[1]
    labels = ["HVG+PCA", "UCE"]
    vals = [1.1, 0.3]
    ax.bar(labels, vals, 0.42, color=[C1, C2], zorder=3, edgecolor=SURFACE, lw=2)
    ax.axhline(1.0, color=INK2, ls="--", lw=1.5, zorder=4)
    ax.text(1.46, 1.06, "construction targets ~1%", color=INK2, fontsize=9,
            ha="right")
    for x, v in zip([0, 1], vals):
        ax.text(x, v + 0.06, f"{v}%", ha="center", fontsize=11, color=INK2,
                fontweight="bold")
    ax.set_ylabel("held-out primary cells called no-match")
    ax.set_ylim(0, 1.9)
    ax.set_yticks([0, 0.5, 1.0, 1.5])
    ax.yaxis.set_major_formatter(lambda v, p: f"{v:g}%")
    ax.set_title("…and the anchor says it is behaving")
    clean(ax)

    fig.suptitle("Where the no-match threshold comes from",
                 fontsize=13, fontweight="bold", color=INK, y=1.04)
    caption(fig, "Per fold, the held-out study's genuine primary AT2 cells are measured against the reference and the line is set\n"
                 "at their 99th percentile: further from the human lung atlas than 99 of 100 real primary AT2 cells from a lab the\n"
                 "reference has never seen. It is re-derived in every fold, so it moves with the embedding instead of being a number\n"
                 "carried across spaces. Left panel is a schematic of the construction; the right panel is measured.", y=-0.13)
    fig.savefig(OUT + "fig19_ood_threshold.png")
    plt.close(fig)


# ---------------------------------------------------------------- fig 20
POPS = [
    ("primary (held out)", 0.982, 0.007, 0.011),
    ("mutant d30",        0.445, 0.290, 0.265),
    ("corrected d30",     0.464, 0.199, 0.337),
    ("corrected d113",    0.478, 0.197, 0.325),
    ("mutant d113",       0.672, 0.075, 0.253),
]


def _draw_pop(rng, n, f_on, f_off, f_ood, anchor):
    """Simulate (identity_vote, null_percentile) to the measured marginals.

    OOD is defined as a null percentile below 0.01, so the simulated cells
    honour that by construction rather than by assertion.
    """
    n_on, n_off = int(round(n * f_on)), int(round(n * f_off))
    n_ood = n - n_on - n_off
    parts = []
    if anchor:
        v_on = rng.beta(26, 2.2, n_on)
        p_on = np.clip(rng.beta(2.4, 2.4, n_on) * 0.97 + 0.02, 0.012, 0.99)
        v_off = rng.beta(2.4, 4.0, n_off)
        p_off = np.clip(rng.beta(1.6, 3.0, n_off) * 0.5 + 0.012, 0.011, 0.6)
    else:
        v_on = rng.beta(5.2, 2.6, n_on)
        p_on = np.clip(rng.beta(1.5, 7.0, n_on) * 0.75 + 0.011, 0.011, 0.95)
        v_off = rng.beta(1.5, 7.5, n_off)
        p_off = np.clip(rng.beta(1.3, 9.0, n_off) * 0.55 + 0.011, 0.011, 0.8)
    v_ood = rng.beta(1.6, 4.5, n_ood)
    p_ood = np.clip(0.01 * rng.beta(1.5, 1.9, n_ood), EPS * 1.05, 0.0099)
    parts.append((v_on, p_on, "on"))
    parts.append((v_off, p_off, "off"))
    parts.append((v_ood, p_ood, "ood"))
    return parts


def fig20():
    rng = np.random.default_rng(5)
    N = 2600
    sim = {name: _draw_pop(rng, N, a, b, c, name.startswith("primary"))
           for name, a, b, c in POPS}

    av, ap = [], []
    for v, p, _ in sim["primary (held out)"]:
        av.append(v); ap.append(p)
    av, ap = np.concatenate(av), np.concatenate(ap)
    kde = gaussian_kde(np.vstack([_logit(av), _logit(ap)]))
    level = float(np.quantile(kde(np.vstack([_logit(av), _logit(ap)])), 0.05))

    gx = np.linspace(_logit(EPS * 0.4), _logit(1 - EPS * 0.02), 160)
    GX, GY = np.meshgrid(gx, gx)
    Z = kde(np.vstack([GX.ravel(), GY.ravel()])).reshape(GX.shape)
    PX, PY = _expit(GX), _expit(GY)

    names = [p[0] for p in POPS]
    frac_in = {}
    fig = plt.figure(figsize=(14.6, 5.1))
    fig.patch.set_facecolor(SURFACE)
    gs = fig.add_gridspec(2, 5, height_ratios=[1.0, 0.42], hspace=0.52, wspace=0.14)

    for col, name in enumerate(names):
        ax = fig.add_subplot(gs[0, col])
        ax.set_facecolor(SURFACE)
        ax.contourf(PX, PY, Z, levels=[level, Z.max() * 1.01],
                    colors=[ANCHOR_IN], zorder=1)
        ax.contour(PX, PY, Z, levels=[level], colors=[ANCHOR_LINE],
                   linewidths=1.3, zorder=2)
        allv, allp = [], []
        for v, p, call in sim[name]:
            c = {"on": ON, "off": OFF, "ood": OODC}[call]
            ax.scatter(v, p, s=2.6, c=c, alpha=0.40, linewidths=0,
                       rasterized=True, zorder=3)
            allv.append(v); allp.append(p)
        allv, allp = np.concatenate(allv), np.concatenate(allp)
        inside = kde(np.vstack([_logit(allv), _logit(allp)])) >= level
        frac_in[name] = 100.0 * inside.mean()

        ax.axhline(0.01, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=4)
        if col == 0:
            ax.annotate("no-match threshold", xy=(0.03, 0.0105),
                        fontsize=7.5, color=MUTED, ha="left", va="bottom", zorder=5)
            ax.set_ylabel("match to primary\n(percentile of the cross-study null)",
                          fontsize=9, color=INK2)
        ax.set_yscale("log")
        ax.set_xlim(-0.03, 1.03); ax.set_ylim(EPS * 0.85, 1.25)
        ax.set_xticks([0, 0.5, 1.0])
        ax.set_yticks([0.01, 0.1, 1.0])
        ax.set_yticklabels(["1%", "10%", "100%"] if col == 0 else [])
        ax.set_title(name, fontsize=10, color=INK, loc="left", pad=23)
        ax.annotate(f"{frac_in[name]:.0f}% in gate", xy=(0.0, 1.015),
                    xycoords="axes fraction", fontsize=12.5, color=INK,
                    fontweight="bold", ha="left", va="bottom")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(AXIS)
        ax.tick_params(colors=MUTED, length=3, labelsize=8.5)
        if col == 2:
            ax.set_xlabel("identity vote  ·  fraction of the 15 nearest primary "
                          "cells carrying the target label",
                          fontsize=9, color=INK2, labelpad=7)

    axb = fig.add_subplot(gs[1, :])
    axb.set_facecolor(SURFACE)
    order = names[::-1]
    for i, nm in enumerate(order):
        col = ANCHOR_LINE if nm.startswith("primary") else C1
        axb.barh(i, frac_in[nm], height=0.52, color=col, edgecolor=SURFACE,
                 linewidth=1.2, zorder=2)
        axb.text(frac_in[nm] + 1.4, i, f"{frac_in[nm]:.0f}%", fontsize=9.5,
                 color=INK2, va="center")
    axb.set_yticks(range(len(order)))
    axb.set_yticklabels(order, fontsize=9, color=INK2)
    axb.set_xlim(0, 105); axb.set_xticks([0, 25, 50, 75, 100])
    axb.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
    axb.set_ylim(-0.7, len(order) - 0.3)
    axb.set_xlabel("cells inside the gate drawn on 95% of real held-out primary cells",
                   fontsize=9, color=INK2, labelpad=6)
    for side in ("top", "right", "left"):
        axb.spines[side].set_visible(False)
    axb.spines["bottom"].set_color(AXIS)
    axb.tick_params(colors=MUTED, length=3, labelsize=8.5)
    axb.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    axb.set_axisbelow(True)

    handles = [plt.Line2D([0], [0], marker="o", ls="", ms=7, color=ON, label="on-target"),
               plt.Line2D([0], [0], marker="o", ls="", ms=7, color=OFF, label="off-target"),
               plt.Line2D([0], [0], marker="o", ls="", ms=7, color=OODC, label="no match (OOD)"),
               plt.Line2D([0], [0], marker="s", ls="", ms=8, markerfacecolor=ANCHOR_IN,
                          markeredgecolor=ANCHOR_LINE, color=ANCHOR_IN,
                          label="primary gate (95% of control)")]
    fig.legend(handles=handles, frameon=False, fontsize=9.5, ncol=4,
               loc="lower center", bbox_to_anchor=(0.5, -0.045), labelcolor=INK2)

    fig.text(0.012, 1.015, "LAYOUT PREVIEW — simulated cells drawn to the measured marginals",
             fontsize=9.5, color=C2, fontweight="bold", ha="left", va="bottom")
    caption(fig, "Gate on the control, report what fraction of the sample falls inside it — the grammar of a flow panel. The control is\n"
                 "the held-out primary study: real primary AT2 from labs that contributed nothing to the reference. Cells are coloured by\n"
                 "the call rule, and every no-match cell sits below the dashed line by construction. Real maps, in both representations,\n"
                 "come from analysis/09 once the SCC run lands.", y=-0.12)
    fig.savefig(OUT + "fig20_identity_map.png", facecolor=SURFACE)
    plt.close(fig)
    return frac_in


ALL = [fig18, fig19, fig20]
SINGLE_PANEL = {"fig18"}

if __name__ == "__main__":
    for f in ALL:
        r = f()
        print("ok", f.__name__, r if r else "")
