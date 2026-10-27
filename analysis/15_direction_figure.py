"""The direction-test figure: does TGF-beta move iAT2 along a primary axis?

Three panels, in the order the result has to be read:

A. Specific cosine of each engineered movement against every primary
   destination, after the shared "away from AT2" direction is removed. The two
   outer facets are known answers and set the scale; the middle one is the
   question.
B. Why the control was needed. The AT1 and KRT5-/KRT17+ axes are 0.55
   collinear raw, so the raw cosine credits AT1 with a direction it shares.
C. Leave-one-donor-out range on every axis that carries a claim.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

sys.path.insert(0, str(Path(__file__).resolve().parents[1]
                      / "results/presentation_2026-10-12/figure_scripts"))
from vizstyle import INK, INK2, MUTED, GRID, C1, C2, C8, SURFACE  # noqa: E402

POS, NEG = C1, C8
COHORT = "ILD_only"
ORDER = ["AT1", "Transitional AT2", "KRT5-/KRT17+", "Basal",
         "Proliferating Epithelial Cells", "SCGB3A2+", "SCGB3A2+ SCGB1A1+",
         "MUC5B+", "Differentiating Ciliated", "Ciliated"]
SHORT = {"Proliferating Epithelial Cells": "Proliferating",
         "Differentiating Ciliated": "Diff. Ciliated",
         "SCGB3A2+ SCGB1A1+": "SCGB3A2+/1A1+",
         "Transitional AT2": "Transitional AT2",
         "KRT5-/KRT17+": "KRT5−/KRT17+"}
MOVES = [("iAT1s L+DCI", "iAT2 → iAT1", "known answer: AT1"),
         ("iAT2s TGFB+DCI", "iAT2 + TGF-β", "the question"),
         ("iBCs PneumacultEx", "iAT2 → iBC", "known answer: Basal")]


def main(d: Path, out: Path) -> int:
    g = pd.read_csv(d / "axis_geometry.csv")
    jk = pd.read_csv(d / "axis_jackknife.csv")
    g = g[(g.cohort == COHORT) & (g.gene_space == "all_shared")]

    fig = plt.figure(figsize=(13.4, 9.6))
    gs = GridSpec(2, 7, figure=fig, height_ratios=[1.45, 1.0],
                  hspace=0.46, wspace=0.55,
                  left=0.125, right=0.985, top=0.855, bottom=0.095)
    SPAN = [slice(0, 2), slice(2, 4), slice(4, 6)]

    ys = np.arange(len(ORDER))[::-1]
    for k, (mv, title, sub) in enumerate(MOVES):
        ax = fig.add_subplot(gs[0, SPAN[k]])
        s = g[g.movement == mv].set_index("axis")["cosine_specific"]
        v = np.array([s.get(a, np.nan) for a in ORDER])
        cols = [POS if x >= 0 else NEG for x in v]
        ax.hlines(ys, 0, v, color=cols, lw=2.4, zorder=3)
        ax.scatter(v, ys, s=58, c=cols, zorder=4,
                   edgecolors=SURFACE, linewidths=1.6)
        ax.axvline(0, color=MUTED, lw=1.0, zorder=2)
        hi = np.nanmax(v)
        marks = [i for i in range(len(v)) if v[i] >= hi - 0.03]
        lo = int(np.nanargmin(v))
        if v[lo] < -0.20:
            marks.append(lo)
        for i in marks:
            off, ha = (9, "left") if v[i] >= 0 else (-9, "right")
            ax.annotate(f"{v[i]:.2f}", (v[i], ys[i]),
                        xytext=(off, 0), textcoords="offset points",
                        va="center", ha=ha, fontsize=10.5,
                        fontweight="bold", color=INK if v[i] > 0 else NEG)
        ax.set_xlim(-0.46, 0.60)
        ax.set_ylim(-0.75, len(ORDER) - 0.25)
        ax.set_yticks(ys)
        ax.set_yticklabels([SHORT.get(a, a) for a in ORDER] if k == 0 else [])
        if k == 0:
            for lab, a in zip(ax.get_yticklabels(), ORDER):
                if a in ("AT1", "KRT5-/KRT17+", "Basal"):
                    lab.set_color(INK); lab.set_fontweight("bold")
        ax.set_xlabel("specific cosine", color=INK2)
        ax.set_title(title, pad=16)
        ax.text(0.5, 1.015, sub, transform=ax.transAxes, ha="center",
                va="bottom", fontsize=9.5, color=MUTED, style="italic")
        ax.xaxis.grid(True, color=GRID, lw=0.8, zorder=0)
        ax.set_axisbelow(True)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)

    # ---- B: the flip -------------------------------------------------------
    axb = fig.add_subplot(gs[1, 0:3])
    raw = pd.read_csv(d / "axis_geometry.csv")
    raw = raw[(raw.cohort == COHORT) & (raw.movement == "iAT2s TGFB+DCI")]
    pairs, labels = [], []
    for sp, spl in (("all_shared", "whole tx"),
                    ("marker_union", "marker genes")):
        r = raw[raw.gene_space == sp].set_index("axis")
        for kind, col in (("raw", "cosine_raw"),
                          ("specific", "cosine_specific")):
            pairs.append((r.loc["AT1", col], r.loc["KRT5-/KRT17+", col]))
            labels.append(f"{spl}\n{kind}")
    x = np.arange(len(pairs)); w = 0.34
    a1 = [p[0] for p in pairs]; k1 = [p[1] for p in pairs]
    axb.bar(x - w / 2, a1, w, color=C2, label="AT1 axis", zorder=3)
    axb.bar(x + w / 2, k1, w, color=C1, label="KRT5−/KRT17+ axis", zorder=3)
    for xi, (a, kk) in zip(x, pairs):
        lead = kk > a + 0.005
        axb.text(xi - w / 2, a + 0.012, f"{a:.2f}", ha="center",
                 va="bottom", fontsize=9.5,
                 color=INK2 if lead else INK,
                 fontweight="normal" if lead else "bold")
        axb.text(xi + w / 2, kk + 0.012, f"{kk:.2f}", ha="center",
                 va="bottom", fontsize=9.5,
                 color=INK if lead else INK2,
                 fontweight="bold" if lead else "normal")
    axb.set_xticks(x); axb.set_xticklabels(labels, fontsize=9.5)
    axb.set_ylim(0, 0.60)
    axb.set_ylabel("cosine with the TGF-β movement", color=INK2)
    axb.set_title("Why the control was needed", pad=22)
    axb.text(0.5, 1.025, "the two axes are 0.53 collinear; 0.24 once "
             "the shared direction is removed",
             transform=axb.transAxes, ha="center", va="bottom",
             fontsize=9.5, color=MUTED, style="italic")
    axb.legend(frameon=False, fontsize=9.5, loc="upper left",
               bbox_to_anchor=(0.005, 0.99), labelcolor=INK2)
    axb.yaxis.grid(True, color=GRID, lw=0.8, zorder=0)
    axb.set_axisbelow(True)
    for sp in ("top", "right"):
        axb.spines[sp].set_visible(False)

    # ---- C: donor jackknife ------------------------------------------------
    axc = fig.add_subplot(gs[1, 4:7])
    want = [("iAT1s L+DCI", "AT1", "iAT1 → AT1"),
            ("iAT2s TGFB+DCI", "AT1", "TGF-β → AT1"),
            ("iAT2s TGFB+DCI", "KRT5-/KRT17+", "TGF-β → KRT5−/17+"),
            ("iBCs PneumacultEx", "Basal", "iBC → Basal")]
    j = jk[jk.cohort == COHORT]
    yy = np.arange(len(want))[::-1]
    for y, (mv, ax_, lab) in zip(yy, want):
        s = j[(j.movement == mv) & (j.axis == ax_)]["cosine"]
        axc.hlines(y, s.min(), s.max(), color=POS, lw=4.5,
                   alpha=0.38, zorder=3)
        axc.scatter([s.mean()], [y], s=62, c=POS, zorder=4,
                    edgecolors=SURFACE, linewidths=1.6)
        axc.text(s.max() + 0.025, y,
                 f"{s.min():.3f}\u2013{s.max():.3f}   n={len(s)}",
                 va="center", fontsize=9, color=MUTED)
    axc.set_yticks(yy); axc.set_yticklabels([w[2] for w in want])
    axc.set_xlim(-0.02, 0.50)
    axc.set_ylim(-0.6, len(want) - 0.4)
    axc.set_xlabel("raw cosine, leave-one-donor-out", color=INK2)
    axc.set_title("No donor drives it", pad=22)
    axc.text(0.5, 1.025, "range across donor drop-outs",
             transform=axc.transAxes, ha="center", va="bottom",
             fontsize=9.5, color=MUTED, style="italic")
    axc.xaxis.grid(True, color=GRID, lw=0.8, zorder=0)
    axc.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        axc.spines[sp].set_visible(False)

    fig.suptitle("Direction test: engineered movements against primary "
                 "AT2→X axes (Habermann GSE135893, ILD donors)",
                 fontsize=14.5, fontweight="bold", color=INK, y=0.965)
    fig.text(0.5, 0.915, "Each axis is a within-donor difference from AT2; "
             "each movement is a within-run difference from iAT2s CK+DCI. "
             "Cosine is scale-invariant, so depth cannot move it.",
             ha="center", fontsize=10, color=INK2)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200)
    fig.savefig(out.with_suffix(".pdf"))
    print("wrote", out, "and", out.with_suffix(".pdf"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(Path(sys.argv[1]), Path(sys.argv[2])))
