"""Does the fidelity percentile still have resolution where these cells sit?

The question
------------
A percentile against a null has no resolution outside the null's range. Once
every query cell is further from the reference than every null cell, the score
is pinned near zero and stops moving, however much further the population
actually is. Two populations that differ enormously then score almost the same,
and the difference between them is noise.

The V3 run on the SFTPC I73T pair produced exactly that signature: all four
engineered populations between 0.016 and 0.038, against a null band of
0.247-0.753. Read as scores, that is "a small difference between arms". Read as
a saturated measurement, it is "the instrument could not tell them apart". The
two readings call for completely different next steps, so the ambiguity has to
be resolved before anything is written down.

This script resolves it by looking at the distances underneath the percentile,
on the same folds, with the same embedder. The columns that matter:

``frac_beyond_null``
    Fraction of query cells further from the reference than the largest null
    distance. At 1.0 the percentile carries no information whatever.
``n_spreads``
    Distance past the null median in units of the null's own 10-90% width. This
    keeps increasing after the percentile has stopped, so it can rank
    populations that the score has flattened together.

``primary (held out)`` is the anchor: a genuine primary study scored as a
foreign population on the same folds. It is what "indistinguishable from real
primary tissue" looks like in these units.

Usage
-----
    python analysis/05_dynamic_range.py --h5ad HLCA.h5ad \\
        --engineered data/sftpc_export \\
        --genotype-col genotype --timepoint-col timepoint \\
        --outdir results/v3_sftpc_i73t
"""

from __future__ import annotations

import argparse
import datetime as _dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.embeddings import HVGPCA, RankPCA           # noqa: E402
from cellfidelity.io import LINEAGE_PATTERNS, harmonise, load_engineered, load_reference  # noqa: E402
from cellfidelity.replication import distance_diagnostics, paired_within_fold  # noqa: E402
from cellfidelity.io import as_table  # noqa: E402

INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
BLUE, ORANGE, RED = "#2a78d6", "#eb6834", "#e34948"   # slots 1, 2, 8


def make_figure(df, outdir, tag):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = df.iloc[::-1].reset_index(drop=True)      # anchor at the top of the axes
    fig, ax = plt.subplots(figsize=(9.0, 0.55 * len(d) + 2.8))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    ax.axvline(0.0, color=BASELINE, lw=1.4, zorder=1)
    # Left-aligned, not centred: at x=0 a centred label hangs off the axes.
    ax.annotate("null median (primary reference)", xy=(0.0, 1.0),
                xycoords=ax.get_xaxis_transform(), xytext=(6, 8),
                textcoords="offset points", fontsize=9, color=MUTED,
                ha="left", va="bottom")

    for i, r in d.iterrows():
        # Three states, not two: in range / in the tail / past the end. The
        # middle one is still a measurement, so it must not share a colour with
        # the floor.
        sat, tail = bool(r["saturated"]), bool(r.get("in_null_tail", False))
        colour = RED if sat else (ORANGE if tail else BLUE)
        ax.plot([0, r["n_spreads"]], [i, i], color=GRID, lw=2.0, zorder=2,
                solid_capstyle="round")
        # +/- 1 SD across folds. Drawn because the whole point of the fold
        # dispersion is that a difference smaller than it cannot be read.
        sd = float(r.get("n_spreads_sd", float("nan")))
        if np.isfinite(sd) and sd > 0:
            ax.plot([r["n_spreads"] - sd, r["n_spreads"] + sd], [i, i],
                    color=colour, lw=2.0, alpha=0.45, zorder=3,
                    solid_capstyle="butt")
        ax.scatter([r["n_spreads"]], [i], s=95, color=colour, edgecolor=SURFACE,
                   linewidth=2, zorder=4)
        ax.annotate(f"{r['frac_beyond_null']:.0%} past the null"
                    f"   ·   score {r['fidelity']:.3f}",
                    xy=(r["n_spreads"] + max(sd, 0.0) if np.isfinite(sd) else r["n_spreads"], i),
                    xytext=(12, 0),
                    textcoords="offset points", fontsize=9,
                    color=colour if (sat or tail) else MUTED, va="center")

    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(d["population"], fontsize=10, color=INK_2)
    ax.set_ylim(-0.7, len(d) - 0.3)
    hi = float(d["n_spreads"].max())
    ax.set_xlim(min(-0.5, float(d["n_spreads"].min()) - 0.5), hi * 1.62 + 0.8)
    ax.set_xlabel("distance past the primary reference, in null spreads "
                  "(null 10-90% width = 1)", fontsize=10, color=INK_2, labelpad=8)
    ax.set_title(f"Dynamic range — {tag}", fontsize=12, color=INK,
                 loc="left", pad=34)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(BASELINE)
    ax.tick_params(colors=MUTED, length=3)
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_dynamic_range_{tag}.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def write_report(outdir, tag, df, meta):
    anchor = df[df["population"] == "primary (held out)"]
    a = float(anchor["n_spreads"].iloc[0]) if len(anchor) else float("nan")
    eng = df[df["population"] != "primary (held out)"]
    n_sat = int(eng["saturated"].sum())

    L = [f"# Dynamic range — {tag}\n",
         f"_Generated {_dt.date.today().isoformat()}_\n",
         f"_Reference: {meta['n_ref']:,} primary cells from {meta['n_studies']} "
         f"studies; {meta['n_genes']:,} shared genes_\n",
         "## The question\n",
         "A fidelity percentile has no resolution outside the null's range. If",
         "every query cell is further from the reference than every null cell,",
         "the score is pinned near zero and cannot distinguish populations that",
         "differ by a lot. This checks whether that happened.\n",
         f"![dynamic range](fig_dynamic_range_{tag}.png)\n",
         "**Figure.** Distance past the primary reference, measured in units of",
         "the null's own 10-90% width; the bar through each point is +/- 1 SD",
         "across folds. Blue is in range. Orange is in the null's",
         "tail (score below 0.05) -- still a measurement, but on a compressed",
         "scale. Red is saturated: over 99% of cells beyond every null cell, so",
         "the score is a floor rather than a measurement.\n",
         "## Numbers\n",
         as_table(df, index=False, floatfmt=".3f"), "\n",
         "## Reading\n"]

    n_tail = int(eng["in_null_tail"].sum())
    if n_sat:
        L += [f"**{n_sat} of {len(eng)} engineered populations are saturated** --",
              "over 99% of their cells sit beyond every null cell. Those scores",
              "are a floor rather than a measurement and the ordering among them",
              "is not interpretable. Use the distance columns, a representation",
              "that keeps them in range, or a coarser readout such as the",
              "off-target fraction.\n"]
    elif n_tail:
        L += [f"**No population saturated, but {n_tail} of {len(eng)} sit in the "
              "null's tail** (score below 0.05). The scores are measurements, not",
              "a floor -- but the percentile is severely compressed out there,",
              "because it counts null mass and there is almost none. A modest",
              "displacement therefore reads as a catastrophic score.\n",
              "Read the percentile as a calibrated yes/no -- *is this inside the",
              "range of genuine primary variation?* -- and read `n_spreads` as the",
              "magnitude. Quoting a tail score as an effect size overstates the",
              "gap, by a lot.\n"]
    else:
        L += ["No population saturated and none in the null's tail. Score",
              "differences can be read directly as population differences.\n"]

    L += [f"A genuine held-out primary study sits {a:.2f} spreads from the null",
          "median on these same folds. That is the yardstick for every other row:",
          "it is what a population that passes looks like.\n"]

    if meta.get("paired") is not None and len(meta["paired"]):
        L += ["## Paired comparison, within fold\n",
              "Folds share the same cells and differ only in which two studies were",
              "held out, so fold-to-fold scatter is numerical rather than",
              "biological. Subtracting within a fold removes it. A negative",
              "difference is the predicted direction (the first arm closer to",
              "primary).\n",
              as_table(meta["paired"], index=False, floatfmt=".3f"), "\n",
              "**There is deliberately no p-value here.** Folds are re-draws of one",
              "dataset, not independent replicates; a test over them would",
              "manufacture significance in precisely the way this package exists to",
              "warn about. `frac_folds_negative` says how *stable* the measurement",
              "is, not how much evidence there is. Evidence about lines still needs",
              "independent lines, and two is below this repository's own minimum of",
              "three.\n"]

    L += ["## Caveat\n",
          "This diagnoses the *measurement*, not the cells. A saturated score is",
          "consistent with the cells being genuinely far from primary tissue and",
          "equally consistent with the embedding throwing out-of-distribution",
          "cells a long way -- HVG+PCA selects its genes from the reference, so",
          "it is prone to exactly that. Separating the two needs a second",
          "representation, not a second look at this one.\n"]
    (outdir / f"dynamic_range_{tag}.md").write_text("\n".join(L))


def main() -> int:
    ap = argparse.ArgumentParser(description="Dynamic-range diagnostic")
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--lineage", default="AT2", choices=sorted(LINEAGE_PATTERNS))
    ap.add_argument("--genotype-col", default="genotype")
    ap.add_argument("--timepoint-col", default=None)
    ap.add_argument("--corrected-label", default=None,
                    help="value of --genotype-col naming the arm predicted to "
                         "be CLOSER to primary. Enables the paired comparison.")
    ap.add_argument("--cell-type-col", default="ann_level_3")
    ap.add_argument("--study-col", default="study")
    ap.add_argument("--ref-gene-col", default=None)
    ap.add_argument("--max-cells-per-study", type=int, default=1500)
    ap.add_argument("--min-cells-per-study", type=int, default=100)
    ap.add_argument("--min-overlap", type=int, default=5000)
    ap.add_argument("--n-repeats", type=int, default=8)
    ap.add_argument("--n-eval", type=int, default=300)
    ap.add_argument("--embedder", default="hvgpca", choices=["hvgpca", "rank"],
                    help="hvgpca: CP10K + log1p + HVG + PCA, the default "
                         "everything so far was measured on. rank: RankPCA, "
                         "which encodes each cell by its gene RANK order and is "
                         "largely depth-invariant. Use it as a control whenever "
                         "the populations being compared differ in sequencing "
                         "depth -- a difference that disappears under rank "
                         "encoding was depth.")
    ap.add_argument("--k-top", type=int, default=1000,
                    help="RankPCA only: how many ranks are kept per cell")
    ap.add_argument("--pca-components", type=int, default=30)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    ap.add_argument("--tag", default="dynamic_range")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    eng_M, eng_genes, meta = load_engineered(Path(args.engineered))
    print(f"engineered: {eng_M.shape[0]:,} cells x {eng_M.shape[1]:,} genes")

    ref_M, ref_var, ref_study = load_reference(
        args.h5ad, args.cell_type_col, args.study_col,
        args.max_cells_per_study, args.min_cells_per_study,
        LINEAGE_PATTERNS[args.lineage])
    print(f"reference: {ref_M.shape[0]:,} cells x {ref_M.shape[1]:,} genes, "
          f"{len(np.unique(ref_study))} studies")

    ref_M, eng_M, shared = harmonise(ref_M, ref_var, eng_M, eng_genes,
                                     args.ref_gene_col, args.min_overlap)

    if args.genotype_col not in meta.columns:
        raise SystemExit(f"--genotype-col {args.genotype_col!r} not in metadata")

    outdir = Path(args.outdir or f"results/{args.tag}")
    outdir.mkdir(parents=True, exist_ok=True)

    geno = meta[args.genotype_col].astype(str).values
    tp = (meta[args.timepoint_col].astype(str).values if args.timepoint_col
          else np.full(len(meta), "all"))

    line_data = {}
    for g in pd.unique(geno):
        for t in pd.unique(tp[geno == g]):
            m = (geno == g) & (tp == t)
            if m.sum() < 50:
                print(f"  skipping {g}/{t}: only {m.sum()} cells")
                continue
            line_data[f"{g}_{t}"] = np.asarray(eng_M[m].todense(), dtype=np.float64)
    if not line_data:
        raise SystemExit("no group had >= 50 cells")
    print(f"\npopulations: {list(line_data)}")

    ref_dense = np.asarray(ref_M.todense(), dtype=np.float64)
    if args.embedder == "rank":
        mk = lambda: RankPCA(n_components=args.pca_components,  # noqa: E731
                             n_top_genes=args.n_top_genes, k_top=args.k_top)
    else:
        mk = lambda: HVGPCA(n_components=args.pca_components,  # noqa: E731
                            n_top_genes=args.n_top_genes)
    print(f"embedder: {args.embedder}")

    df, folds = distance_diagnostics(ref_dense, ref_study, line_data,
                                     embedder_factory=mk, n_repeats=args.n_repeats,
                                     n_eval=args.n_eval, return_folds=True)
    print("\n" + df.to_string(index=False))

    paired = None
    if args.corrected_label is not None:
        if args.corrected_label not in set(geno):
            raise SystemExit(
                f"--corrected-label {args.corrected_label!r} is not a value of "
                f"{args.genotype_col!r}. Present: {sorted(set(geno))}")
        others = [g for g in pd.unique(geno) if g != args.corrected_label]
        pairs = {}
        for t in pd.unique(tp):
            for o in others:
                a_, b_ = f"{args.corrected_label}_{t}", f"{o}_{t}"
                if a_ in line_data and b_ in line_data:
                    pairs[f"{t}: {args.corrected_label} - {o}"] = (a_, b_)
        if pairs:
            paired = paired_within_fold(folds, pairs)
            print("\npaired within fold (negative = predicted direction):")
            print(paired.to_string(index=False))

    df.to_csv(outdir / f"dynamic_range_{args.tag}.csv", index=False)
    folds.to_csv(outdir / f"dynamic_range_{args.tag}_folds.csv", index=False)
    if paired is not None:
        paired.to_csv(outdir / f"dynamic_range_{args.tag}_paired.csv", index=False)
    try:
        make_figure(df, outdir, args.tag)
    except ImportError:
        print("matplotlib unavailable; no figure", file=sys.stderr)
    write_report(outdir, args.tag, df,
                 {"n_ref": ref_M.shape[0], "n_studies": len(np.unique(ref_study)),
                  "n_genes": len(shared), "paired": paired})
    print(f"\nwrote {outdir}/dynamic_range_{args.tag}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
