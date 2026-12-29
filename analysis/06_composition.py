"""Is the fidelity gap composition, or identity?

The motivating result
---------------------
In the SFTPC I73T pair the two arms differed by 0.257 null-spreads at day 113,
stable in 8 of 8 folds -- and the arm that scored worse also had 22 percentage
points fewer cells in the dominant AT2-like cluster, and a lower score on two
independent AT2 marker panels. The distance was reading *how many* cells were
AT2, not *how good* the AT2 cells were. A single whole-culture score cannot
separate those, and they call for opposite responses.

What this does
--------------
Classifies every query cell against a reference spanning all annotated primary
cell types -- on-target / off-target / out-of-distribution -- then reports
fidelity twice: over all cells, and over the on-target cells only.

    difference survives on-target restriction  ->  identity
    difference disappears                      ->  differentiation efficiency

A genuine held-out primary study goes through the identical pipeline on every
fold and appears as `primary (held out)`. That is not decoration: selecting
cells for being near the target type and then measuring how near they are is
biased upward, and the bias only cancels if the anchor is selected the same
way. Compare against the anchor, never against 0.5.

Usage
-----
    python analysis/06_composition.py --h5ad HLCA.h5ad \\
        --engineered data/sftpc_export --lineage AT2 \\
        --genotype-col genotype --timepoint-col timepoint \\
        --corrected-label corrected --outdir results/v3_sftpc_i73t
"""

from __future__ import annotations

import argparse
import datetime as _dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.composition import ANCHOR, composition_diagnostics  # noqa: E402
from cellfidelity.io import check_caps  # noqa: E402
from cellfidelity.embeddings import HVGPCA, RankPCA                            # noqa: E402
from cellfidelity.io import (LINEAGE_PATTERNS, downsample_to_common_depth,  # noqa: E402
                             harmonise, load_engineered,
                             load_multitype_reference)
from cellfidelity.replication import paired_within_fold                # noqa: E402
from cellfidelity.io import as_table  # noqa: E402

INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
ON, OFF, OOD = "#2a78d6", "#eda100", "#e34948"      # slots 1, 4, 8


def make_figure(df, outdir, tag):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = df.iloc[::-1].reset_index(drop=True)
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.0, 0.62 * len(d) + 3.0),
        gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.30})
    fig.patch.set_facecolor(SURFACE)

    # -- A: composition ----------------------------------------------------
    ax1.set_facecolor(SURFACE)
    for i, r in d.iterrows():
        left = 0.0
        for frac, colour in ((r["frac_on_target"], ON),
                             (r["frac_off_target"], OFF),
                             (r["frac_ood"], OOD)):
            ax1.barh(i, frac, left=left, height=0.46, color=colour,
                     edgecolor=SURFACE, linewidth=1.2, zorder=2)
            left += frac
        # Inside the bar, not beyond it: an annotation past x=1 is clipped.
        if r["frac_on_target"] > 0.14:
            ax1.annotate(f"{r['frac_on_target']:.0%}", xy=(0.012, i),
                         fontsize=9, color=SURFACE, va="center", ha="left",
                         fontweight="bold", zorder=3)
    ax1.set_xlim(0, 1.0)
    ax1.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax1.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
    ax1.set_xlabel("composition against the primary reference", fontsize=10,
                   color=INK_2, labelpad=8)
    ax1.set_title("A  ·  what the cells match", fontsize=11, color=INK,
                  loc="left", pad=14)
    handles = [plt.Line2D([0], [0], marker="s", linestyle="", markersize=9,
                          color=c, label=l)
               for c, l in ((ON, "on-target"), (OFF, "off-target"), (OOD, "no match"))]
    ax1.legend(handles=handles, frameon=False, fontsize=9, loc="lower center",
               bbox_to_anchor=(0.5, -0.30), ncol=3, labelcolor=INK_2)

    # -- B: all cells vs on-target only ------------------------------------
    ax2.set_facecolor(SURFACE)
    ax2.axvline(0.0, color=BASELINE, lw=1.4, zorder=1)
    for i, r in d.iterrows():
        a, b = r["n_spreads_all"], r["n_spreads_on_target"]
        if np.isfinite(a) and np.isfinite(b):
            ax2.plot([b, a], [i, i], color=GRID, lw=2.0, zorder=2,
                     solid_capstyle="round")
        if np.isfinite(a):
            ax2.scatter([a], [i], s=85, color=MUTED, edgecolor=SURFACE,
                        linewidth=2, zorder=3,
                        label="all cells" if i == 0 else None)
        if np.isfinite(b):
            ax2.scatter([b], [i], s=85, color=ON, edgecolor=SURFACE,
                        linewidth=2, zorder=4,
                        label="on-target only" if i == 0 else None)
    ax2.set_xlabel("distance past the primary reference, in null spreads",
                   fontsize=10, color=INK_2, labelpad=8)
    ax2.set_title("B  ·  does restriction close the gap?", fontsize=11,
                  color=INK, loc="left", pad=14)
    ax2.legend(frameon=False, fontsize=9, loc="lower center",
               bbox_to_anchor=(0.5, -0.30), ncol=2, labelcolor=INK_2)

    for ax in (ax1, ax2):
        ax.set_yticks(range(len(d)))
        ax.set_ylim(-0.7, len(d) - 0.3)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(BASELINE)
        ax.tick_params(colors=MUTED, length=3)
        ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
    ax1.set_yticklabels(d["population"], fontsize=10, color=INK_2)
    ax2.set_yticklabels([])
    ax2.tick_params(axis="y", length=0)

    fig.suptitle(f"Composition vs identity — {tag}", fontsize=12.5,
                 color=INK, x=0.012, ha="left", y=0.99)
    # subplots_adjust, not tight_layout: the legends sit outside the axes, and
    # tight_layout warns about them and mislays the panels.
    fig.subplots_adjust(left=0.17, right=0.98, top=0.85, bottom=0.22, wspace=0.07)
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_composition_{tag}.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)



def _git_commit():
    """Short HEAD, or None outside a checkout. Never raises: provenance must
    not be the thing that kills a six-hour job."""
    import subprocess
    try:
        r = subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                           capture_output=True, text=True, timeout=5)
        return r.stdout.strip() or None
    except Exception:
        return None


def write_report(outdir, tag, df, paired, meta):
    anchor = df[df["population"] == ANCHOR]
    eng = df[df["population"] != ANCHOR]
    a_on = float(anchor["frac_on_target"].iloc[0]) if len(anchor) else float("nan")

    L = [f"# Composition vs identity — {tag}\n",
         f"_Generated {_dt.date.today().isoformat()}_\n",
         f"_Reference: {meta['n_ref']:,} primary cells, {meta['n_types']} cell "
         f"types, {meta['n_studies']} studies; target `{meta['target']}`; "
         f"{meta['n_genes']:,} shared genes; embedder `{meta['embedder']}`; "
         f"depth `{meta['downsample']}`_\n",
         # Written on its own line so it survives being quoted out of context.
         (f"_Built from `{meta.get('h5ad','?')}` "
          f"(`{meta.get('cell_type_col','?')}` / `{meta.get('study_col','?')}`, "
          f"lineage `{meta.get('lineage','?')}`, caps {meta.get('caps','?')}, "
          f"seed {meta.get('seed', 0)}, folds {meta.get('folds', 'random')}) "
          f"and `{meta.get('engineered','?')}`"
          + (f", commit `{meta['commit']}`" if meta.get("commit") else "")
          + "_\n"),
         "## Why\n",
         "A whole-culture fidelity score answers two questions at once: are the",
         "target cells good copies, and how many of the cells are the target",
         "type at all. A culture can score badly for either reason, and the two",
         "call for opposite responses.\n",
         f"![composition](fig_composition_{tag}.png)\n",
         "**Figure.** *A*: what each population's cells match in a reference",
         "spanning every annotated primary type. *B*: distance past the",
         "reference over all cells (grey) and over on-target cells only (blue).",
         "A long connector means restriction moved the population a lot --",
         "its gap was substantially composition.\n",
         "## Numbers\n",
         as_table(df, index=False, floatfmt=".3f"), "\n",
         "## Reading\n",
         f"The held-out primary study is {a_on:.0%} on-target. That is the",
         "ceiling this pipeline can give a population, and it is below 100%",
         "because annotation is imperfect and neighbouring types overlap.",
         "Every other row is read against it, not against 100%.\n"]

    if len(eng):
        worst = eng.loc[eng["frac_on_target"].idxmin()]
        L += [f"Lowest on-target fraction: **{worst['population']}** at "
              f"{worst['frac_on_target']:.0%}"
              + (f", with off-target cells mostly matching "
                 f"`{worst['top_off_target_label']}`."
                 if isinstance(worst.get("top_off_target_label"), str)
                 and worst["top_off_target_label"] else ".") + "\n"]
        moved = (eng["n_spreads_all"] - eng["n_spreads_on_target"]).abs()
        if moved.notna().any():
            L += [f"Restricting to on-target cells moves the engineered",
                  f"populations by {moved.min():.2f}-{moved.max():.2f} spreads.",
                  "Compare that with the differences between populations in the",
                  "same column: if restriction moves a population further than",
                  "the populations differ from each other, the whole-culture",
                  "comparison was dominated by composition.\n"]

    if paired is not None and len(paired):
        L += ["## Paired comparison, within fold\n",
              "The same contrast computed on all cells and on on-target cells",
              "only. If the difference shrinks toward zero in the second table,",
              "it was composition; if it survives, it is identity.\n",
              "### All cells\n",
              as_table(paired["all"], index=False, floatfmt=".3f"), "\n",
              "### On-target cells only\n",
              as_table(paired["on"], index=False, floatfmt=".3f"), "\n",
              "No p-value, for the reason given in the dynamic-range report:",
              "folds are re-draws of one dataset, not independent replicates.\n"]
        thin = df[(df["population"] != ANCHOR) & (df["n_folds_on_target"] < 4)]
        if len(thin):
            L += ["> **The on-target comparison is underpowered here.** "
                  + ", ".join(f"`{r.population}` produced an on-target number in "
                              f"{int(r.n_folds_on_target)} fold(s)"
                              for r in thin.itertuples())
                  + ". A population whose on-target subset falls below "
                  "`--min-on-target` yields NaN for that fold, so the mean "
                  "above is taken over fewer folds than the header suggests. "
                  "Raise `--n-eval`, or read the composition columns and leave "
                  "the restriction alone.\n"]

    L += ["## What this cannot do\n",
          "The on-target subset is selected for being close to the target type",
          "and then measured on how close it is, which biases it upward. The",
          "bias cancels only in the *comparison* -- against the anchor, and",
          "between populations -- never in the absolute number. Do not quote an",
          "on-target fidelity on its own.\n",
          "Off-target labels are only as good as the reference annotation. A",
          "cell called `off-target: X` means its neighbours were labelled X in",
          "this reference, not that it is an X.\n"]
    if meta.get("cells_path"):
        L += ["## Per-cell calls\n",
              f"`{meta['cells_path']}` carries one row per cell, with the",
              "fraction of folds in which it was called on-target / off-target",
              "/ OOD, a consensus call, and `null_percentile` -- where its",
              "distance to the reference fell among the distances achieved by",
              "genuine primary cells from an unseen study, calibrated within",
              "each fold before averaging. Raw `mean_knn_distance` is averaged",
              "across folds that each fit their own embedding, so it is on no",
              "single scale; use the percentile for anything quantitative.\n",
              f"The held-out primary control is in the table too, as",
              f"`{ANCHOR}`, keyed `primary_ref:<row>` rather than by a barcode.",
              "It is what `analysis/09_identity_map.py` draws the gate from.",
              "Filter it out before matching back into Seurat.\n",
              "To characterise the unmatched population in R:\n",
              "```r",
              "calls <- read.csv(\"<this file>\")",
              "calls <- calls[calls$population != \"primary (held out)\", ]",
              "sc$consensus <- calls$consensus[match(colnames(sc), calls$cell_id)]",
              "Idents(sc) <- sc$consensus",
              "FindMarkers(sc, ident.1 = \"ood\", ident.2 = \"on_target\")",
              "```\n",
              "Restrict to `consensus_frac >= 0.75` first. A cell the reference",
              "places differently from fold to fold is not evidence of anything,",
              "and including it only blurs the contrast.\n"]
    (outdir / f"composition_{tag}.md").write_text("\n".join(L))


def main() -> int:
    ap = argparse.ArgumentParser(description="Composition vs identity decomposition")
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--lineage", default="AT2", choices=sorted(LINEAGE_PATTERNS))
    ap.add_argument("--genotype-col", default="genotype")
    ap.add_argument("--timepoint-col", default=None)
    ap.add_argument("--corrected-label", default=None)
    ap.add_argument("--cell-type-col", default="ann_level_3")
    ap.add_argument("--study-col", default="study")
    ap.add_argument("--ref-gene-col", default=None)
    ap.add_argument("--max-per-study-target", type=int, default=800,
                    help="cells per study for the TARGET type. Drives the "
                         "distance reference density -- match it to what "
                         "analysis/04 and 05 used, or n_spreads is not "
                         "comparable (DESIGN.md trap 4).")
    ap.add_argument("--max-per-study-other", type=int, default=800,
                    help="cells per study for every other type. Defaults to the "
                         "same value as the target: an unequal split biases the "
                         "neighbour vote toward the target and flatters every "
                         "query population.")
    ap.add_argument("--allow-unequal-caps", action="store_true",
                    help="permit --max-per-study-other to differ from the target "
                         "cap. Only for a deliberate cap-sensitivity run.")
    ap.add_argument("--exclude-types", nargs="*", default=["Rare", "None"],
                    help="labels to drop outright. 'Rare' is HLCA's grab-bag of "
                         "ionocyte/tuft/neuroendocrine and acts as an attractor "
                         "for anything unusual; 'None' is ann_level_3's "
                         "unannotated bucket, which can never vote for the "
                         "target and whose off-target label names nothing. "
                         "MUST match the analysis/10 run that calibrates this "
                         "rule -- a different exclude list is a different "
                         "reference, and 10's verdict then does not transfer.")
    ap.add_argument("--min-cells-per-type", type=int, default=300)
    ap.add_argument("--min-studies-per-type", type=int, default=3)
    ap.add_argument("--min-overlap", type=int, default=5000)
    ap.add_argument("--n-repeats", type=int, default=8)
    ap.add_argument("--n-eval", type=int, default=800,
                    help="query cells scored per population. Must be large "
                         "enough that the on-target subset clears "
                         "--min-on-target even at a low on-target fraction.")
    ap.add_argument("--n-null", type=int, default=800,
                    help="null cells used to estimate the OOD quantile. The "
                         "0.99 quantile of 500 points sits on about the fifth "
                         "largest, which is why its fold-to-fold SD can exceed "
                         "the estimate (DESIGN trap 9). Raised to the per-study "
                         "cap by default; the cells are already loaded. MUST "
                         "match the analysis/10 run that calibrates this rule.")
    ap.add_argument("--min-on-target", type=int, default=20)
    ap.add_argument("--cell-calls", action="store_true",
                    help="also write a per-cell table with a consensus call "
                         "across folds, keyed by the ORIGINAL cell barcode -- "
                         "so the OOD cells can be pulled straight back into "
                         "Seurat for differential expression.")
    ap.add_argument("--min-target-per-study", type=int, default=100,
                    help="a study needs this many target cells before it can be "
                         "drawn as the null or the held-out query. Matches "
                         "analysis/03's --min-cells-per-study. Thin studies stay "
                         "in the reference; they just are not drawn.")
    ap.add_argument("--downsample", default=None, metavar="UMI|auto",
                    help="thin every population AND the reference to a common "
                         "median library size before scoring. 'auto' uses the "
                         "smallest median present. THIS is the depth control: "
                         "RankPCA was measured at +3.65 spreads on a simulated "
                         "pure-depth difference where the truth is zero, worse "
                         "than HVGPCA's +2.01, while thinning brings both under "
                         "+0.20. Use it whenever the populations being compared "
                         "differ in depth.")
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
    ap.add_argument("--vote-threshold", type=float, default=0.5,
                    help="majority rule only")
    ap.add_argument("--vote-rule", default="plurality",
                    choices=["plurality", "majority"],
                    help="plurality: target is the most common neighbour label. "
                         "majority needs --vote-threshold of k neighbours, which "
                         "is far too strict with 20+ reference types.")
    ap.add_argument("--folds", default="random", choices=["random", "all-pairs"],
                    help="random: --n-repeats pairs of held-out studies drawn "
                         "from the seed (every run before 29 Dec 2026). "
                         "all-pairs: every ordered (null study, control study) "
                         "pair once; --n-repeats is ignored and the result no "
                         "longer depends on which studies were drawn. About "
                         "five times the folds with seven usable studies.")
    ap.add_argument("--seed", type=int, default=0,
                    help="Seed for every random draw of the run: which cells a "
                         "capped reference study contributes, the depth thinning, "
                         "and the fold, null and evaluation subsamples. 0 (the "
                         "default) reproduces runs made before this option "
                         "existed. Runs with different seeds are seed replicates: "
                         "their spread is the run-to-run noise of a score. Give "
                         "every batch of one panel the same seed.")
    for _opt, _what in (("--seed-reference", "which cells a capped reference study contributes"),
                        ("--seed-thin-reference", "the depth thinning of the reference"),
                        ("--seed-thin-query", "the depth thinning of the query populations")):
        ap.add_argument(_opt, type=int, default=None,
                        help=f"Seed for {_what} only; default: --seed. For finding "
                             "out WHICH draw moves a score: change one of these and "
                             "leave --seed, and with it the folds and the evaluation "
                             "subsamples, where it was.")
    ap.add_argument("--tag", default="composition")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--check-only", action="store_true",
                    help="stop after loading and harmonisation")
    args = ap.parse_args()
    seed_ref = args.seed if args.seed_reference is None else args.seed_reference
    seed_thin_ref = args.seed if args.seed_thin_reference is None else args.seed_thin_reference
    seed_thin_query = args.seed if args.seed_thin_query is None else args.seed_thin_query
    seed_note = str(args.seed)
    if (seed_ref, seed_thin_ref, seed_thin_query) != (args.seed,) * 3:
        seed_note += (f" [reference draw {seed_ref}, reference thinning {seed_thin_ref}, "
                      f"query thinning {seed_thin_query}]")
    print(f"seed: {seed_note}")
    check_caps(args.max_per_study_target,
               args.max_per_study_other,
               args.allow_unequal_caps)

    eng_M, eng_genes, meta = load_engineered(Path(args.engineered))
    print(f"engineered: {eng_M.shape[0]:,} cells x {eng_M.shape[1]:,} genes")

    ref_M, ref_var, ref_study, ref_label, target_label = load_multitype_reference(
        args.h5ad, args.cell_type_col, args.study_col,
        LINEAGE_PATTERNS[args.lineage],
        args.max_per_study_target, args.max_per_study_other,
        args.min_cells_per_type, args.min_studies_per_type,
        args.exclude_types, allow_unequal_caps=args.allow_unequal_caps,
        random_state=seed_ref)
    print(f"reference: {ref_M.shape[0]:,} cells x {ref_M.shape[1]:,} genes, "
          f"{len(np.unique(ref_study))} studies, "
          f"{len(np.unique(ref_label))} types")

    ref_M, eng_M, shared = harmonise(ref_M, ref_var, eng_M, eng_genes,
                                     args.ref_gene_col, args.min_overlap)
    if args.check_only:
        print("\n--check-only: stopping here.")
        return 0

    if args.genotype_col not in meta.columns:
        raise SystemExit(f"--genotype-col {args.genotype_col!r} not in metadata")

    outdir = Path(args.outdir or f"results/{args.tag}")
    outdir.mkdir(parents=True, exist_ok=True)

    geno = meta[args.genotype_col].astype(str).values
    tp = (meta[args.timepoint_col].astype(str).values if args.timepoint_col
          else np.full(len(meta), "all"))

    # Validate here, not after the scoring run. This check used to sit beside
    # the paired contrast ~40 lines below every CSV write, so a mistyped label
    # threw away the whole run: four jobs scored, printed their tables and
    # exited without writing a file (17 Nov). An argument that cannot be
    # satisfied must fail before the expensive part, not after it.
    if args.corrected_label is not None and args.corrected_label not in set(geno):
        raise SystemExit(
            f"--corrected-label {args.corrected_label!r} is not a value of "
            f"{args.genotype_col!r}. Present: {sorted(set(geno))}")

    line_data, barcodes = {}, {}
    all_ids = np.asarray(meta.index).astype(str)
    for g in pd.unique(geno):
        for t in pd.unique(tp[geno == g]):
            m = (geno == g) & (tp == t)
            if m.sum() < 50:
                print(f"  skipping {g}/{t}: only {m.sum()} cells")
                continue
            line_data[f"{g}_{t}"] = np.asarray(eng_M[m].todense(), dtype=np.float64)
            # Row order inside line_data is the row order of this mask, which is
            # what cell_index refers to. Keep the barcodes in the same order or
            # the per-cell table points at the wrong cells.
            barcodes[f"{g}_{t}"] = all_ids[m]
    if not line_data:
        raise SystemExit("no group had >= 50 cells")
    print(f"\npopulations: {list(line_data)}")

    ref_dense = np.asarray(ref_M.todense(), dtype=np.float64)
    if args.downsample is not None:
        tgt = None if args.downsample == "auto" else float(args.downsample)
        if seed_thin_ref == seed_thin_query:
            pack = {"reference": ref_dense, **line_data}
            pack, used = downsample_to_common_depth(pack, target=tgt,
                                                    random_state=seed_thin_ref)
            ref_dense = pack.pop("reference")
            line_data = pack
        else:
            # Each cell is thinned on its own to the target, and each matrix has
            # its own stream seeded by its name, so thinning the reference and
            # the queries in two calls with one target is the same computation
            # as one call -- except that the two seeds can now differ.
            if tgt is None:
                tgt = min(float(np.median(np.asarray(M).sum(axis=1)))
                          for M in [ref_dense, *line_data.values()])
            ref_pack, used = downsample_to_common_depth(
                {"reference": ref_dense}, target=tgt, random_state=seed_thin_ref)
            ref_dense = ref_pack["reference"]
            line_data, _ = downsample_to_common_depth(
                line_data, target=tgt, random_state=seed_thin_query)
        args.downsample = f"{used:.0f}"
    if args.embedder == "rank":
        mk = lambda: RankPCA(n_components=args.pca_components,  # noqa: E731
                             n_top_genes=args.n_top_genes, k_top=args.k_top)
    else:
        mk = lambda: HVGPCA(n_components=args.pca_components,  # noqa: E731
                            n_top_genes=args.n_top_genes)
    print(f"embedder: {args.embedder}")

    res = composition_diagnostics(
        ref_dense, ref_study, ref_label, target_label, line_data,
        embedder_factory=mk, n_repeats=args.n_repeats, n_eval=args.n_eval,
        vote_threshold=args.vote_threshold, vote_rule=args.vote_rule,
        n_null=args.n_null, min_on_target=args.min_on_target,
        min_target_per_study=args.min_target_per_study, return_folds=True,
        return_cells=args.cell_calls, random_state=args.seed,
        fold_scheme=args.folds.replace("-", "_"))
    df, folds = res[0], res[1]
    cells = res[2] if args.cell_calls else None
    print("\n" + df.to_string(index=False))

    paired = None
    if args.corrected_label is not None:
        others = [g for g in pd.unique(geno) if g != args.corrected_label]
        pairs = {}
        for t in pd.unique(tp):
            for o in others:
                a_, b_ = f"{args.corrected_label}_{t}", f"{o}_{t}"
                if a_ in line_data and b_ in line_data:
                    pairs[f"{t}: {args.corrected_label} - {o}"] = (a_, b_)
        if pairs:
            paired = {
                "all": paired_within_fold(folds, pairs, column="n_spreads_all"),
                "on": paired_within_fold(folds, pairs, column="n_spreads_on_target"),
            }
            print("\npaired within fold, ALL cells:")
            print(paired["all"].to_string(index=False))
            print("\npaired within fold, ON-TARGET only:")
            print(paired["on"].to_string(index=False))

    # Fingerprint the reference in the output itself. The OOD rule is
    # calibrated by analysis/10 against ITS reference, and the two agree only if
    # the references do. They silently did not, once: `None` was added to 10's
    # exclude list and not to 06's, so a 22-type calibration was quoted against
    # a 23-type composition for a day. Carrying the numbers makes that visible
    # instead of inferable.
    df["n_ref_cells"] = int(ref_M.shape[0])
    df["n_ref_types"] = int(len(np.unique(ref_label)))
    # Which representation produced these numbers. A qsub variable that is unset
    # at submit time falls back to a default silently, and two runs then differ
    # only in a directory name. Twice now: GENOTYPE_COL, then EMBEDDER. If the
    # answer is in the output, no one has to trust the directory.
    # Reference provenance travels with the table rather than the job log.
    for _k, _v in df.attrs.get("reference_provenance", {}).items():
        df[_k] = _v
    df["embedder"] = args.embedder
    df["downsampled_to"] = args.downsample if args.downsample else "none"
    df.to_csv(outdir / f"composition_{args.tag}.csv", index=False)
    folds.to_csv(outdir / f"composition_{args.tag}_folds.csv", index=False)
    if cells is not None:
        # Engineered cells keep their original barcode so they can go straight
        # back into Seurat. The held-out primary control has no barcode here --
        # it is a row of the reference matrix -- so it is keyed by that row
        # index, which is stable across folds and obviously not a barcode.
        cells["cell_id"] = [
            f"primary_ref:{i}" if p == ANCHOR else barcodes[p][i]
            for p, i in zip(cells["population"], cells["cell_index"])]
        cols = ["cell_id", "population", "consensus", "consensus_frac",
                "frac_on_target", "frac_off_target", "frac_ood",
                "mean_target_vote", "null_percentile", "mean_knn_distance",
                "modal_off_target_label", "n_folds"]
        cells = cells[cols]
        path = outdir / f"composition_{args.tag}_cells.csv"
        cells.to_csv(path, index=False)
        tab = cells.groupby(["population", "consensus"]).size().unstack(fill_value=0)
        print("\nper-cell consensus calls:")
        print(tab.to_string())
        unstable = float((cells["consensus_frac"] < 0.75).mean())
        print(f"\n{unstable:.1%} of cells have a consensus below 0.75 -- the "
              "reference cannot place them consistently across folds.")
        print(f"wrote {path}")
    if paired is not None:
        paired["all"].to_csv(outdir / f"composition_{args.tag}_paired_all.csv", index=False)
        paired["on"].to_csv(outdir / f"composition_{args.tag}_paired_ontarget.csv", index=False)
    try:
        make_figure(df, outdir, args.tag)
    except ImportError:
        print("matplotlib unavailable; no figure", file=sys.stderr)
    write_report(outdir, args.tag, df, paired,
                 {"n_ref": ref_M.shape[0], "n_studies": len(np.unique(ref_study)),
                  "n_types": len(np.unique(ref_label)), "target": target_label,
                  "n_genes": len(shared), "embedder": args.embedder,
                  "downsample": args.downsample or "as sequenced",
                  # Provenance. A report that records only the reference's
                  # SHAPE cannot be used to reproduce or even to identify the
                  # run: four iCD4 runs in this project share a shape and used
                  # different reference files and label columns, and a run was
                  # lost on 19 Dec to a stale path in a usage comment. Record
                  # the inputs, not just their dimensions.
                  "h5ad": str(args.h5ad),
                  "engineered": str(args.engineered),
                  "cell_type_col": args.cell_type_col,
                  "study_col": args.study_col,
                  "lineage": args.lineage,
                  "caps": f"{args.max_per_study_target}/{args.max_per_study_other}",
                  "seed": seed_note,
                  "folds": args.folds,
                  "commit": _git_commit(),
                  "cells_path": (f"composition_{args.tag}_cells.csv"
                                 if cells is not None else None)})
    print(f"\nwrote {outdir}/composition_{args.tag}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
