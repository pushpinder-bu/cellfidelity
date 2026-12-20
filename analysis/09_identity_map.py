"""FACS-style identity maps: one dot per cell, one gate drawn on the control.

Why this exists
---------------
Every readout in this repo so far is a table. A table of null-spreads and
on-target fractions is the right object to argue from, and it is the wrong
object to show a bench scientist who spends their week reading flow plots. The
numbers and the plot say the same thing; the plot says it in a grammar that is
already familiar.

The grammar
-----------
A flow plot gates on a control and reports what fraction of the sample falls
inside that gate. The control here is a **held-out primary study** -- real
primary AT2 cells from a lab that contributed nothing to the reference -- put
through the identical pipeline. The gate is the contour containing 95% of those
control cells. The headline number is then exactly the one a flow panel reports:

    % of this population inside the gate drawn on real primary cells

That is not a new statistic. It is the composition/identity decomposition
already in `06_composition.py`, drawn.

The axes
--------
x -- **identity vote**: the fraction of a cell's 15 nearest primary neighbours
     that carry the target label, averaged over folds. The analogue of a lineage
     marker: 1.0 means every neighbour is the intended type.

y -- **null percentile**: where the cell's distance to the primary reference
     falls in the distribution of distances achieved by *genuine primary cells
     from an unseen study*. 0.5 is an unremarkable primary cell; 0.01 is further
     from the reference than 99% of them. Plotted on a log axis, as a flow plot
     would.

The percentile, not the raw distance, is what makes this plottable at all. Each
fold builds its own embedding, so raw distances from different folds live on
different scales and averaging them mixes units. The percentile is calibrated
within its fold before averaging, so the y axis means one thing everywhere.

What the picture cannot show
----------------------------
The gate is 2-D. Two cells at the same (vote, percentile) can differ in every
other respect, and a cell inside the gate is "indistinguishable from primary on
these two axes", not "a primary cell". Nothing here replaces the paired
within-fold comparison, which is where the error bars live.

Usage
-----
    python analysis/09_identity_map.py \\
        --cells results/v3_sftpc_i73t/composition_sftpc_cells.csv \\
        --tag sftpc --outdir results/v3_sftpc_i73t
"""

from __future__ import annotations

import argparse
import datetime as _dt
from pathlib import Path

import numpy as np
import pandas as pd

def as_table(df, **kw) -> str:
    """Local copy of cellfidelity.io.as_table -- this script depends only on
    pandas, and a missing `tabulate` must never discard a finished run."""
    try:
        return df.to_markdown(**kw)
    except ImportError:
        return df.to_string(index=bool(kw.get("index", True)))
ANCHOR = "primary (held out)"

INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
ON, OFF, OOD = "#2a78d6", "#eda100", "#e34948"      # categorical slots 1, 4, 8
ANCHOR_IN, ANCHOR_LINE = "#d8d7cf", "#6f6e68"

CALLS = ("on_target", "off_target", "ood")
CALL_COLOUR = {"on_target": ON, "off_target": OFF, "ood": OOD}
CALL_LABEL = {"on_target": "on-target", "off_target": "off-target",
              "ood": "no match (OOD)"}

EPS = 2e-3



#: Conditions under which ``pct_in_gate`` must not be quoted as a headline.
#: Fixed here, in code, rather than judged per run.
#:
#: The gate level is the 5th percentile of the control's own density evaluated
#: at the control cells (``build_gate``). A tight control gives a small level
#: set; a dispersed control gives one that swallows the plane, and then every
#: population reads 97-98% "in gate" regardless of biology. Measured controls,
#: by ``pct_on_target``: iCD4 blood 81.0 (degenerate -- 97.6% in gate and
#: 99.6% OOD on the same cells), iLM/IPF Tsukui 82.7-93.5 (the calibrated
#: readout moved 80 points across reference compositions), iAT1 HLCA
#: 89.7-94.6 (behaved), iAT2 HLCA 96.8-97.6 (behaved), iLM fetal 98.2-98.8
#: (behaved). The band between the worst behaving control and the best
#: degenerate one is 82.7-89.7, so the thresholds sit inside it. They are a
#: heuristic calibrated on five observations and are exposed as arguments.
#:
#: ``incoherent_*`` is the principled half and needs no calibration: the gate
#: asserts "indistinguishable from held-out primary", and OOD asserts
#: "further from the reference than almost every real primary cell". A
#: population that is majority both is a contradiction, whatever the control
#: did.
GATE_THRESHOLDS = {
    "control_on_target_refuse": 85.0,
    "control_on_target_caveat": 90.0,
    "incoherent_in_gate": 50.0,
    "incoherent_ood": 50.0,
}


class GateVerdict:
    """Whether ``pct_in_gate`` may be quoted for this run."""

    def __init__(self, status, control_on_target, reasons, incoherent):
        self.status = status                      # "ok" | "caveat" | "refuse"
        self.control_on_target = control_on_target
        self.reasons = reasons
        self.incoherent = incoherent

    def __bool__(self):
        return self.status != "refuse"

    def __repr__(self):
        return (f"GateVerdict(status={self.status!r}, "
                f"control_on_target={self.control_on_target!r}, "
                f"reasons={self.reasons!r})")


def gate_verdict(summary, anchor=ANCHOR, thresholds=None):
    """Refuse, caveat or allow the gate headline, from the summary table alone.

    Pure: takes the per-population summary and returns a verdict. No I/O, so
    it is testable without running a job.
    """
    t = dict(GATE_THRESHOLDS)
    if thresholds:
        t.update(thresholds)
    reasons, incoherent = [], []

    rows = summary[summary["population"] == anchor]
    if not len(rows):
        return GateVerdict("refuse", float("nan"),
                           [f"no {anchor!r} row: there is no control, so the "
                            "gate is not defined"], [])

    con = rows["pct_on_target"].iloc[0] if "pct_on_target" in summary.columns         else float("nan")

    if "pct_in_gate" in summary.columns and "pct_ood" in summary.columns:
        for _, r in summary.iterrows():
            if (r["pct_in_gate"] > t["incoherent_in_gate"]
                    and r["pct_ood"] > t["incoherent_ood"]):
                incoherent.append(str(r["population"]))
        if incoherent:
            reasons.append(
                f"{len(incoherent)} population(s) are majority inside the gate "
                f"AND majority out-of-distribution at once "
                f"({', '.join(incoherent)}), which the gate cannot mean")
    else:
        reasons.append("summary lacks pct_ood, so the coherence check did not run")

    if np.isfinite(con) and con < t["control_on_target_refuse"]:
        reasons.append(
            f"the control recovers only {con:.1f}% of its own label, below the "
            f"{t['control_on_target_refuse']:.0f}% floor: its cloud is broad, "
            "so the gate drawn from it is wide and admits everything")
        return GateVerdict("refuse", con, reasons, incoherent)
    if incoherent:
        return GateVerdict("refuse", con, reasons, incoherent)
    if np.isfinite(con) and con < t["control_on_target_caveat"]:
        reasons.append(
            f"the control recovers {con:.1f}% of its own label, under the "
            f"{t['control_on_target_caveat']:.0f}% mark: the gate is usable "
            "but wider than in runs where the control resolves cleanly")
        return GateVerdict("caveat", con, reasons, incoherent)
    return GateVerdict("ok", con, reasons, incoherent)


def _logit(p: np.ndarray) -> np.ndarray:
    p = np.clip(np.asarray(p, dtype=np.float64), EPS, 1.0 - EPS)
    return np.log(p / (1.0 - p))


def _expit(z: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.asarray(z, dtype=np.float64)))


def build_gate(anchor: pd.DataFrame, containment: float = 0.95, seed: int = 0,
               quiet: bool = False):
    """Density gate containing ``containment`` of the control cells.

    Both axes are bounded fractions and both pile up against a bound -- the
    control's identity vote sits at 1.0, the engineered cells' percentile sits
    at the floor. A Gaussian kernel on bounded piled-up data leaks across the
    boundary and the contour comes out wrong, so the kernel is fitted in logit
    space and the contour mapped back. The gate level is the ``1 - containment``
    quantile of the kernel evaluated at the control cells themselves, which is
    the standard way to read a containment contour off a density and needs no
    grid search.
    """
    from scipy.stats import gaussian_kde

    xy = np.vstack([_logit(anchor["identity_vote"].to_numpy()),
                    _logit(anchor["null_percentile"].to_numpy())])
    # A kernel fitted on 40,000 points is slow and no better than one fitted on
    # a few thousand; the contour is a smooth 2-D object, not a tail estimate.
    if xy.shape[1] > 4000:
        rng = np.random.default_rng(seed)
        xy = xy[:, rng.choice(xy.shape[1], size=4000, replace=False)]
    # A control whose identity vote is pinned at 1.0 gives a gate with no width
    # on x, and every engineered cell is then judged on the percentile alone.
    # That is not wrong, but it is a different claim from the one the figure
    # appears to make, so say so rather than let the reader infer a 2-D gate
    # from a 1-D one.
    at_ceiling = float((anchor["identity_vote"] >= 0.999).mean())
    if at_ceiling > 0.80 and not quiet:
        print(f"  WARNING: {at_ceiling:.0%} of control cells sit at an identity "
              "vote of 1.0, so the gate has essentially no width on x and the "
              "figure is reading the percentile axis alone. Expected with a "
              "reference of few, well-separated types; with the full HLCA it "
              "means the target type is not competing with anything.")

    kde = gaussian_kde(xy)
    level = float(np.quantile(kde(xy), 1.0 - containment))
    return kde, level


def gate_spread(anchor, df, order, containment=0.95, n_boot=20, seed=1):
    """Bootstrap the control to put an error bar on every gate percentage.

    The gate is a density estimate fitted to one particular sample of control
    cells, and the percentage read off it is a single number with nothing
    attached. This repository has already been bitten once by a tail statistic
    reported without its spread, so the control is resampled with replacement,
    the gate refitted, and the percentages recomputed.

    This measures ONE source of variation -- which control cells happened to be
    drawn. It does not capture the fold-to-fold variation in the embedding, and
    it is not a confidence interval for anything biological.
    """
    rng = np.random.default_rng(seed)
    cols = ["identity_vote", "null_percentile"]
    out = {p: [] for p in order}
    for _ in range(max(0, n_boot)):
        boot = anchor.iloc[rng.integers(0, len(anchor), len(anchor))]
        try:
            g = build_gate(boot[cols], containment=containment, quiet=True)
        except Exception:
            continue
        inside = inside_gate(*g, df)
        for p in order:
            m = (df["population"] == p).to_numpy()
            if m.any():
                out[p].append(float(inside[m].mean()))
    return {p: (float(np.std(v, ddof=1)) if len(v) > 1 else float("nan"))
            for p, v in out.items()}


def floor_spread(anchor, df, order, q=0.05, n_boot=20, seed=2):
    """Bootstrap the control to put a spread on the floor statistic.

    The floor is the control's q-th percentile, estimated from one sample of
    control cells. Resampling them says how much every population's percentage
    moves when a different sample defines the floor. One source of variation,
    and not a confidence interval for anything biological.
    """
    rng = np.random.default_rng(seed)
    pc = anchor["null_percentile"].to_numpy()
    out = {p: [] for p in order}
    for _ in range(max(0, n_boot)):
        thr = float(np.quantile(pc[rng.integers(0, len(pc), len(pc))], q))
        for p in order:
            g = df.loc[df["population"] == p, "null_percentile"]
            if len(g):
                out[p].append(float((g.to_numpy() > thr).mean()))
    return {p: (float(np.std(v, ddof=1)) if len(v) > 1 else float("nan"))
            for p, v in out.items()}


def band_statistic(anchor, df, order, q=0.05):
    """The one-dimensional readout, for when the gate's x axis is degenerate.

    When nearly every control cell sits at an identity vote of 1.0 the gate has
    no width on x and the figure, which looks two-dimensional, is reading the
    percentile axis alone. This states that axis on its own: the fraction of a
    population at least as close to the primary reference as the control's
    ``q``-th percentile cell.

    It also isolates the population this project had no name for -- cells whose
    neighbours vote them on-target and which are still further from the
    reference than almost every real primary cell. Not unmatched, not
    acceptable: in between.
    """
    thr = float(anchor["null_percentile"].quantile(q))
    rows = []
    for p in order:
        g = df[df["population"] == p]
        if not len(g):
            continue
        on = (g["consensus"] == "on_target").to_numpy()
        below = (g["null_percentile"].to_numpy() <= thr)
        rows.append({
            "population": p,
            "n_cells": len(g),
            "pct_above_control_floor": 100.0 * float((~below).mean()),
            "pct_on_target": 100.0 * float(on.mean()),
            "pct_on_target_but_below_floor": 100.0 * float((on & below).mean()),
            "share_of_on_target_below_floor":
                100.0 * float((on & below).sum() / max(on.sum(), 1)),
        })
    return pd.DataFrame(rows), thr


def inside_gate(kde, level: float, df: pd.DataFrame) -> np.ndarray:
    xy = np.vstack([_logit(df["identity_vote"].to_numpy()),
                    _logit(df["null_percentile"].to_numpy())])
    return kde(xy) >= level


def make_figure(cells, order, gate, outdir, tag, containment, ood_percentile,
                spread=None, floor=None, use_gate=True, floor_sd=None,
                floor_q=0.05):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    kde, level = gate
    n = len(order)
    fig = plt.figure(figsize=(2.55 * n + 1.3, 6.6))
    fig.patch.set_facecolor(SURFACE)
    gs = GridSpec(2, n, figure=fig, height_ratios=[1.0, 0.40],
                  hspace=0.46, wspace=0.14)

    # Contour grid, evaluated once in logit space and drawn in probability
    # space. It runs past the plotted range on purpose: a grid that stops at the
    # axis limit makes the contour close against the frame and the gate acquires
    # a straight edge that is an artefact of the grid, not of the control cells.
    gx = np.linspace(_logit(EPS * 0.4), _logit(1 - EPS * 0.02), 180)
    gy = np.linspace(_logit(EPS * 0.4), _logit(1 - EPS * 0.02), 180)
    GX, GY = np.meshgrid(gx, gy)
    Z = kde(np.vstack([GX.ravel(), GY.ravel()])).reshape(GX.shape)
    # The kernel is fitted on logit-clipped coordinates, so the gate can never
    # reach x = 1 -- logit(1) is infinite and the data was clipped to 1 - EPS.
    # Drawn raw, the contour stops a hair short of 1.0 while the points are
    # plotted at exactly 1.0, and the figure then shows the control's dominant
    # column of cells sitting OUTSIDE the control's own gate. That is a
    # drawing artefact, not a result, and it is the most misleading thing a
    # reader can take from this panel: 94% of control cells are in that column.
    # Undo the clip for display only, on x, where the pile-up is.
    PX = np.clip((_expit(GX) - EPS) / (1.0 - 2.0 * EPS), 0.0, 1.0)
    PY = _expit(GY)

    rows = []
    axes = []
    for col, pop in enumerate(order):
        ax = fig.add_subplot(gs[0, col])
        axes.append(ax)
        ax.set_facecolor(SURFACE)
        d = cells[cells["population"] == pop]
        frac_in = float(d["in_gate"].mean())
        rows.append({"population": pop, "n_cells": len(d),
                     "pct_in_gate": 100.0 * frac_in,
                     "pct_above_floor": 100.0 * float(
                         (d["null_percentile"] > floor).mean())
                     if floor is not None and np.isfinite(floor) else float("nan"),
                     **{f"pct_{c}": 100.0 * float((d["consensus"] == c).mean())
                        for c in CALLS}})

        # The control's gate, drawn behind every panel -- but only when the
        # control actually occupies a two-dimensional region. When its identity
        # vote is pinned at 1.0 the contour is a boundary drawn around a cluster
        # that does not exist on that axis: it adds a shape the data has not
        # got, and at worst (UCE, Oct 2026) it breaks into disconnected blobs
        # floating above the points. The flat control floor says the same thing
        # without inventing structure.
        if use_gate:
            ax.contourf(PX, PY, Z, levels=[level, Z.max() * 1.01],
                        colors=[ANCHOR_IN], zorder=1)
            ax.contour(PX, PY, Z, levels=[level], colors=[ANCHOR_LINE],
                       linewidths=1.3, zorder=2)

        for call in CALLS:
            m = (d["consensus"] == call).to_numpy()
            if not m.any():
                continue
            ax.scatter(d["identity_vote"].to_numpy()[m],
                       d["null_percentile"].to_numpy()[m],
                       s=3.2, c=CALL_COLOUR[call], alpha=0.42, linewidths=0,
                       rasterized=True, zorder=3)

        ax.axhline(ood_percentile, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=2)
        if col == 0:
            ax.annotate("no-match threshold", xy=(0.015, ood_percentile),
                        xytext=(0, 4), textcoords="offset points", fontsize=7.5,
                        color=MUTED, ha="left", va="bottom", zorder=5)
        # The control floor, drawn flat. When the control's identity vote is
        # pinned at 1.0 the gate contour is a tall thin sliver visible only at
        # its waist, and a reader cannot see from it where the control sits.
        # This line is the one-dimensional statement of the same thing, and it
        # is legible: everything below it is further from the primary reference
        # than 95% of real primary cells.
        if floor is not None and np.isfinite(floor):
            ax.axhline(floor, color=ANCHOR_LINE, lw=1.3, zorder=2)
            if col == 0:
                ax.annotate(f"95% of control cells above here  ({floor:.0%})",
                            xy=(0.015, floor), xytext=(0, 4),
                            textcoords="offset points", fontsize=7.5,
                            color=ANCHOR_LINE, ha="left", va="bottom", zorder=5)

        ax.set_xscale("linear")
        ax.set_yscale("log")
        ax.set_xlim(-0.03, 1.03)
        ax.set_ylim(EPS * 0.85, 1.25)
        ax.set_xticks([0, 0.5, 1.0])
        ax.set_yticks([0.01, 0.1, 1.0])
        ax.set_yticklabels(["1%", "10%", "100%"])
        ax.set_title(pop, fontsize=10, color=INK, loc="left", pad=16)
        # The headline, in ink -- never in the series colour.
        if use_gate:
            val, sd = frac_in, (spread or {}).get(pop, float("nan"))
            word = "in gate"
        else:
            val = float((d["null_percentile"] > floor).mean())
            sd = (floor_sd or {}).get(pop, float("nan"))
            word = "above floor"
        head = (f"{100 * val:.0f}% {word}" if not np.isfinite(sd)
                else f"{100 * val:.0f} \u00b1 {100 * sd:.0f}% {word}")
        ax.annotate(head, xy=(0.0, 1.015), xycoords="axes fraction",
                    fontsize=12.5, color=INK, fontweight="bold",
                    ha="left", va="bottom")
        if col == 0:
            ax.set_ylabel("match to primary\n(percentile of the cross-study null)",
                          fontsize=9, color=INK_2, labelpad=6)
        else:
            ax.set_yticklabels([])
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(BASELINE)
        ax.tick_params(colors=MUTED, length=3, labelsize=8.5)
        ax.set_axisbelow(False)

    mid = axes[len(axes) // 2]
    mid.set_xlabel("identity vote  ·  fraction of the 15 nearest primary cells "
                   "carrying the target label",
                   fontsize=9, color=INK_2, labelpad=7)

    summary = pd.DataFrame(rows)

    # -- lower panel: the headline number, as a bar ------------------------
    axb = fig.add_subplot(gs[1, :])
    axb.set_facecolor(SURFACE)
    bar_col = "pct_in_gate" if use_gate else "pct_above_floor"
    s = summary.iloc[::-1].reset_index(drop=True)
    for i, r in s.iterrows():
        colour = ANCHOR_LINE if r["population"] == ANCHOR else ON
        axb.barh(i, r[bar_col], height=0.5, color=colour,
                 edgecolor=SURFACE, linewidth=1.2, zorder=2)
        axb.annotate(f"{r[bar_col]:.0f}%", xy=(r[bar_col] + 1.4, i),
                     fontsize=9.5, color=INK_2, va="center", ha="left", zorder=3)
    axb.set_yticks(range(len(s)))
    axb.set_yticklabels(s["population"], fontsize=9, color=INK_2)
    axb.set_xlim(0, 105)
    axb.set_xticks([0, 25, 50, 75, 100])
    axb.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
    axb.set_ylim(-0.7, len(s) - 0.3)
    axb.set_xlabel(
        (f"cells inside the gate drawn on {containment:.0%} of real held-out "
         "primary cells") if use_gate else
        (f"cells as close to the primary reference as the {1 - floor_q:.0%} of "
         "real held-out primary cells above the floor"),
        fontsize=9, color=INK_2, labelpad=7)
    for side in ("top", "right", "left"):
        axb.spines[side].set_visible(False)
    axb.spines["bottom"].set_color(BASELINE)
    axb.tick_params(colors=MUTED, length=3, labelsize=8.5)
    axb.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    axb.set_axisbelow(True)

    handles = [plt.Line2D([0], [0], marker="o", linestyle="", markersize=7,
                          color=CALL_COLOUR[c], label=CALL_LABEL[c])
               for c in CALLS]
    if use_gate:
        handles.append(plt.Line2D([0], [0], marker="s", linestyle="",
                                  markersize=8, markerfacecolor=ANCHOR_IN,
                                  markeredgecolor=ANCHOR_LINE, color=ANCHOR_IN,
                                  label=f"primary gate ({containment:.0%} of control)"))
    else:
        handles.append(plt.Line2D([0], [0], color=ANCHOR_LINE, lw=1.6,
                                  label=f"control floor ({1 - floor_q:.0%} of "
                                        "control cells above)"))
    fig.legend(handles=handles, frameon=False, fontsize=9, ncol=4,
               loc="lower center", bbox_to_anchor=(0.5, -0.012),
               labelcolor=INK_2)

    fig.suptitle(f"Identity map — {tag}", fontsize=13, color=INK,
                 x=0.012, ha="left", y=0.995)
    fig.subplots_adjust(left=0.115, right=0.985, top=0.86, bottom=0.14)
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_identity_map_{tag}.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)
    return summary


def write_report(outdir, tag, summary, containment, n_anchor, meta):  # noqa: C901
    anchor = summary[summary["population"] == ANCHOR]
    eng = summary[summary["population"] != ANCHOR]
    a_in = float(anchor["pct_in_gate"].iloc[0]) if len(anchor) else float("nan")

    L = [f"# Identity map — {tag}\n",
         f"_Generated {_dt.date.today().isoformat()}_\n",
         f"![identity map](fig_identity_map_{tag}.png)\n",
         "## What is drawn\n",
         "One dot per cell. The grey region is the gate containing "
         f"{containment:.0%} of **held-out primary cells** -- {n_anchor:,} real "
         "primary cells from studies that contributed nothing to the reference "
         "they are scored against, put through the identical pipeline. The "
         "headline on each panel is the fraction of that population falling "
         "inside the gate: the same question a flow panel asks of a control.\n",
         "Axes. *x*: the fraction of a cell's 15 nearest primary neighbours "
         "carrying the target label, averaged over folds -- a lineage marker in "
         "spirit. *y*: where the cell's distance to the primary reference sits "
         "in the distribution of distances achieved by genuine primary cells "
         "from an unseen study. 50% is an unremarkable primary cell; 1% is "
         "further away than 99 out of 100 of them. Log axis, as a flow plot "
         "would have it.\n",
         "## Numbers\n",
         as_table(summary, index=False, floatfmt=".1f"), "\n",
         "## Reading\n",
         f"The control recovers {a_in:.0f}% of itself, which is what "
         f"{containment:.0%} containment plus the smoothing of the density "
         "estimate gives. Every other row is read against that, not against "
         "100%.\n"]
    gv = gate_verdict(summary)
    if gv.status != "ok":
        head = ("## This run may not quote a gate percentage\n"
                if gv.status == "refuse" else
                "## Read the gate percentages with this caveat\n")
        L += [head]
        L += ["A gate drawn on a control that does not resolve is not a "
              "measurement: the level is the 5th percentile of the control's "
              "own density, so a broad control gives a contour that contains "
              "almost everything.\n"]
        L += ["".join(f"- {r}\n" for r in gv.reasons) + "\n"]
        if gv.status == "refuse":
            L += ["Report the **ordering** of these populations and their "
                  "separation from the control instead, and fix the reference "
                  "or the label match before quoting any percentage.\n"]
    if len(eng) and gv.status != "refuse":
        best = eng.loc[eng["pct_in_gate"].idxmax()]
        worst = eng.loc[eng["pct_in_gate"].idxmin()]
        L += [f"Best engineered population: **{best['population']}** at "
              f"{best['pct_in_gate']:.0f}% inside the gate. Worst: "
              f"**{worst['population']}** at {worst['pct_in_gate']:.0f}%.\n"]
    if meta.get("at_ceiling", 0) > 0.80:
        L += ["## No gate is drawn in this run, and why\n",
              "A two-dimensional gate is only honest when the control occupies "
              "a two-dimensional region. It does not here, so the figure shows "
              "the flat control floor instead. Drawing a contour anyway would "
              "put a boundary around a cluster that does not exist on the x "
              "axis \u2014 and on a frozen representation it broke into "
              "disconnected blobs floating above the points, which is worse "
              "than adding nothing.\n",
              f"**{meta['at_ceiling']:.0%} of control cells sit at an identity "
              "vote of 1.0.** The gate therefore has almost no width on the x "
              "axis, and the figure \u2014 which looks two-dimensional \u2014 is "
              "reading the percentile axis alone. That is not wrong, but it is "
              "a different claim from the one the picture appears to make, and "
              "the one-dimensional readout below is the honest version of it.\n"]

    if meta.get("band") is not None and len(meta["band"]):
        b = meta["band"]
        L += ["## The one-dimensional readout, and the band nobody had named\n",
              f"The control's {meta['floor_q']:.0%}-th percentile cell sits at "
              f"**{meta['floor_thr']:.1%}** of the cross-study null. Read that "
              "as the floor: 95% of real held-out primary cells are at least "
              "that close to the reference.\n",
              as_table(b, index=False, floatfmt=".1f"), "\n",
              "The last two columns are the point. A cell can be called "
              "**on-target** \u2014 its nearest primary neighbours vote for the "
              "target type \u2014 and still sit further from the reference than "
              "almost every real primary cell of that type. Not unmatched, and "
              "not acceptable either: in between. The on-target fraction cannot "
              "see this population, and the OOD fraction cannot either, because "
              "it sits above the no-match threshold.\n"]

    L += ["## What this cannot show\n",
          "The gate is two-dimensional. Two cells at the same identity vote and "
          "the same percentile can differ in everything else, so a cell inside "
          "the gate is indistinguishable from primary *on these two axes*, not "
          "a primary cell.\n",
          "The gate is a density estimate, not a test. It carries no error bar "
          "and nothing here is a p-value. The error bars for this comparison "
          "are in the paired within-fold table in the composition report, and "
          "that table remains the thing to argue from -- this figure is how to "
          "show it. The spread on each gate percentage, where shown, is "
          + f"{meta.get('n_boot', 0)} bootstrap resamples **of the control "
          "cells only** -- it says how much the gate moves when a different "
          "sample of primary cells defines it, and nothing about fold-to-fold "
          "variation or about biology.\n",
          "Control cells are scored in the folds where their study is held out, "
          "engineered cells in every fold. The control's coordinates are "
          "therefore averaged over fewer folds and its cloud is, if anything, "
          "slightly wider than it would be under matched averaging -- which "
          "makes the gate generous and the engineered percentages "
          "conservative.\n"]
    if meta.get("source"):
        L += [f"\n_Source: `{meta['source']}`_\n"]
    (outdir / f"identity_map_{tag}.md").write_text("\n".join(L))


def main() -> int:
    ap = argparse.ArgumentParser(
        description="FACS-style per-cell identity maps with a gate drawn on "
                    "held-out primary cells")
    ap.add_argument("--cells", required=True,
                    help="composition_<tag>_cells.csv from analysis/06 run with "
                         "--cell-calls")
    ap.add_argument("--tag", default="identity")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--containment", type=float, default=0.95,
                    help="fraction of control cells the gate must contain")
    ap.add_argument("--ood-quantile", type=float, default=0.99,
                    help="must match the value analysis/06 was run with; only "
                         "the position of the drawn threshold line depends on it")
    ap.add_argument("--min-consensus", type=float, default=0.0,
                    help="drop cells whose fold-to-fold call agreed less often "
                         "than this. 0 keeps everything, which is the honest "
                         "default for a picture of the whole culture.")
    ap.add_argument("--gate", default="auto", choices=["auto", "on", "off"],
                    help="draw the two-dimensional control gate. 'auto' (the "
                         "default) draws it only when the control actually "
                         "occupies a region on BOTH axes; if its identity vote "
                         "is pinned at 1.0 the contour is a boundary around a "
                         "cluster that does not exist, so the flat control "
                         "floor is used instead.")
    ap.add_argument("--gate-bootstrap", type=int, default=20,
                    help="resamples of the control used to put a spread on "
                         "every gate percentage. 0 disables.")
    ap.add_argument("--control-floor-quantile", type=float, default=0.05,
                    help="the control percentile that defines the "
                         "one-dimensional readout reported beside the gate")
    ap.add_argument("--order", nargs="*", default=None,
                    help="population order, left to right. The control is "
                         "always placed first.")
    args = ap.parse_args()

    cells = pd.read_csv(args.cells)
    need = {"population", "consensus", "mean_target_vote", "null_percentile"}
    missing = need - set(cells.columns)
    if missing:
        raise SystemExit(
            f"{args.cells} is missing {sorted(missing)}. It was written by an "
            "older analysis/06 -- re-run it with --cell-calls on the current "
            "code, which also scores the held-out primary control per cell.")
    if ANCHOR not in set(cells["population"]):
        raise SystemExit(
            f"no {ANCHOR!r} rows in {args.cells}. Without the control there is "
            "no gate to draw and no scale to read the engineered populations "
            "against. Re-run analysis/06 --cell-calls on the current code.")
    cells = cells.rename(columns={"mean_target_vote": "identity_vote"})
    if args.min_consensus > 0:
        before = len(cells)
        cells = cells[cells["consensus_frac"] >= args.min_consensus]
        print(f"dropped {before - len(cells):,} of {before:,} cells below "
              f"consensus {args.min_consensus}")

    outdir = Path(args.outdir or f"results/{args.tag}")
    outdir.mkdir(parents=True, exist_ok=True)

    anchor = cells[cells["population"] == ANCHOR]
    gate = build_gate(anchor, containment=args.containment)
    cells = cells.copy()
    cells["in_gate"] = inside_gate(*gate, cells)

    rest = [p for p in cells["population"].unique() if p != ANCHOR]
    if args.order:
        unknown = [p for p in args.order if p not in set(rest) | {ANCHOR}]
        if unknown:
            raise SystemExit(f"--order names populations not in the file: {unknown}")

        rest = [p for p in args.order if p != ANCHOR] + \
               [p for p in rest if p not in set(args.order)]
    order = [ANCHOR] + rest

    at_ceiling = float((anchor["identity_vote"] >= 0.999).mean())
    use_gate = (args.gate == "on") or (args.gate == "auto" and at_ceiling <= 0.80)
    if not use_gate:
        print(f"  drawing the control floor instead of the gate: "
              f"{at_ceiling:.0%} of control cells sit at an identity vote of "
              "1.0, so a contour there encloses no region the data supports.")
    spread = gate_spread(anchor, cells, order, containment=args.containment,
                         n_boot=args.gate_bootstrap)
    band, floor_thr = band_statistic(anchor, cells, order,
                                     q=args.control_floor_quantile)
    fsd = floor_spread(anchor, cells, order, q=args.control_floor_quantile,
                       n_boot=args.gate_bootstrap)
    summary = make_figure(cells, order, gate, outdir, args.tag,
                          args.containment, 1.0 - args.ood_quantile,
                          spread=spread, floor=floor_thr, use_gate=use_gate,
                          floor_sd=fsd, floor_q=args.control_floor_quantile)
    summary["pct_in_gate_sd"] = [100.0 * spread.get(p, float("nan"))
                                 for p in summary["population"]]
    summary["pct_above_floor_sd"] = [100.0 * fsd.get(p, float("nan"))
                                     for p in summary["population"]]
    summary = summary.merge(
        band.drop(columns=["n_cells", "pct_on_target"]), on="population",
        how="left")
    band.to_csv(outdir / f"identity_band_{args.tag}.csv", index=False)
    print("\n" + band.to_string(index=False))
    summary.to_csv(outdir / f"identity_map_{args.tag}.csv", index=False)
    cells.to_csv(outdir / f"identity_map_{args.tag}_cells.csv", index=False)
    print(summary.to_string(index=False))
    _gv = gate_verdict(summary)
    if _gv.status != "ok":
        print(f"\n  GATE GUARD [{_gv.status.upper()}]")
        for _r in _gv.reasons:
            print(f"    - {_r}")
        if _gv.status == "refuse":
            print("    pct_in_gate is NOT a headline for this run; quote the "
                  "ordering and the separation from the control instead.")
        print()
    write_report(outdir, args.tag, summary, args.containment, len(anchor),
                 {"source": Path(args.cells).name, "band": band,
                  "floor_thr": floor_thr,
                  "floor_q": args.control_floor_quantile,
                  "at_ceiling": float(
                      (anchor["identity_vote"] >= 0.999).mean()),
                  "n_boot": args.gate_bootstrap})
    print(f"\nwrote {outdir}/fig_identity_map_{args.tag}.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
