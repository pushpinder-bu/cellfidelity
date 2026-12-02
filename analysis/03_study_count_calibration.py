"""How few reference studies can the null tolerate?

The density QC found that cells-per-study is comfortable in the HLCA core
(medians 551-2,916) but the number of *studies* is scarce: 11 at study level,
and 5-11 per lineage. That is the binding constraint, and it is not the axis
trap 4 measured.

This script answers the question that matters for study design:

    With k reference studies, what is the smallest fidelity shift that
    n independent lines can actually detect?

Method
------
For each k, sample k studies from the lineage's reference and measure:

* **cell-level positive control** -- held-out genuine primary cells scored
  against a null built from the other half of their own study. Must be
  Uniform(0, 1); the KS statistic says how far off it is.
* **study-level null** -- each genuine study scored as if it were a foreign
  population, excluded from the reference entirely. Symmetric about 0.5 by
  construction, but it goes bimodal when few studies contribute, because each
  pair essentially asks which of two single batch draws landed further out.
* **minimum detectable shift** -- bootstrapped from that empirical null: the
  smallest constant offset applied to n_lines line-scores that a one-sided
  Mann-Whitney rejects at alpha in `power` of draws. This is the number to
  quote in a methods section.

Usage
-----
    python analysis/03_study_count_calibration.py \\
        --h5ad /path/hlca_core.h5ad --lineage ciliated --exclude tissue=nose

Develop on the best-covered lineage (ciliated, 11 studies) because it gives the
longest ladder; then read off what AT2 at 7 studies and AT1 at 5 actually buy.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from cellfidelity.embeddings import HVGPCA
from cellfidelity.nulls import (
    POSITIVE_CONTROL,
    leave_one_study_out_fitted,
    summarise_folds,
)
from cellfidelity.replication import study_level_null
from cellfidelity.io import as_table  # noqa: E402

# Kept in sync with analysis/00_reference_density.py by hand. They are small and
# duplicating them beats importing across a module name that starts with a digit.
TARGET_LINEAGES = {
    "AT2": ["type ii pneumocyte", "alveolar type 2", "at2", "pulmonary alveolar type 2"],
    "AT1": ["type i pneumocyte", "alveolar type 1", "at1", "pulmonary alveolar type 1"],
    "basal": ["basal"],
    "endothelial": ["endothelial", "ec ", "ec_"],
    "ciliated": ["ciliated"],
}

LINE_GRID = (3, 5, 10, 20)
#: categorical slots 1-4; legend AND direct labels, so identity is never colour alone
SERIES = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100")

INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE, SURFACE, BLUE = "#e1e0d9", "#c3c2b7", "#fcfcfb", "#2a78d6"


# --------------------------------------------------------------------------
# data loading
# --------------------------------------------------------------------------

def load_lineage(h5ad, lineage, cell_type_col, study_col, excludes,
                 max_cells_per_study, min_cells_per_gene=10,
                 min_cells_per_study=100, random_state=0):
    """Load raw counts for one lineage, capped per study.

    Capping matters. HLCA studies contribute between ~25 and ~30,000 cells of a
    given lineage; without a cap the reference manifold is defined almost
    entirely by whichever study sequenced deepest, and the cross-study null
    stops being cross-study in any meaningful sense.
    """
    import anndata as ad

    adata = ad.read_h5ad(h5ad, backed="r")
    obs = adata.obs
    for col in (cell_type_col, study_col):
        if col not in obs.columns:
            raise SystemExit(f"column {col!r} not in obs. Present: "
                             f"{sorted(obs.columns)}")
    # --exclude is checked here, before any loading, and both halves of it are
    # checked. A missing column used to raise with no list of what was there;
    # worse, a value that matched nothing excluded nothing and still printed
    # "--exclude col=val" as though it had worked -- a silent no-op of exactly
    # the shape as trap 16. Both now fail with the candidates in the message.
    for spec in excludes:
        if "=" not in spec:
            raise SystemExit(f"--exclude {spec!r} must be COL=VALUE")
        col, val = spec.split("=", 1)
        if col not in obs.columns:
            cand = [c for c in obs.columns
                    if any(w in c.lower()
                           for w in ("tissue", "region", "anatom", "sample",
                                     "organ", "site"))]
            raise SystemExit(
                f"--exclude names column {col!r}, which is not in obs.\n"
                f"  columns that look like a location: {cand}\n"
                f"  all columns: {sorted(obs.columns)}")
        present = set(obs[col].astype(str).unique())
        if val not in present:
            raise SystemExit(
                f"--exclude {col}={val!r} matches no value, so it would "
                f"exclude nothing.\n  values of {col!r}: {sorted(present)[:40]}")

    pats = TARGET_LINEAGES[lineage]
    labels = [c for c in obs[cell_type_col].unique()
              if any(p in str(c).lower() for p in pats)]
    if not labels:
        raise SystemExit(f"no labels matched lineage {lineage!r} in {cell_type_col!r}")
    print(f"lineage {lineage!r} matched: {labels}")

    mask = obs[cell_type_col].isin(labels).values
    for spec in excludes:
        col, val = spec.split("=", 1)
        mask &= (obs[col].astype(str) != val).values
        print(f"  --exclude {col}={val}")

    idx = np.flatnonzero(mask)
    rng = np.random.default_rng(random_state)
    studies = obs[study_col].values[idx]

    # Drop studies too thin to supply a null. A study contributing 12 cells is
    # still a study by the `unique()` count, and study_level_null will happily
    # pick it as the source of null distances -- producing percentiles against
    # a six-point null that look like numbers and are not. The density QC
    # already reports how many studies clear each threshold; this makes the
    # ladder use that same honest count.
    counts_per = pd.Series(studies).value_counts()
    thin = sorted(counts_per[counts_per < min_cells_per_study].index)
    if thin:
        print(f"  dropping {len(thin)} study(ies) below {min_cells_per_study} "
              f"cells: {', '.join(f'{t} ({counts_per[t]})' for t in thin)}")
        mask_thin = np.isin(studies, thin)
        idx, studies = idx[~mask_thin], studies[~mask_thin]
    if len(np.unique(studies)) < 3:
        raise SystemExit(
            f"only {len(np.unique(studies))} studies clear "
            f"{min_cells_per_study} cells; nothing to subsample. Lower "
            "--min-cells-per-study if you accept a coarser null."
        )

    # Cap per study before materialising, so we never load more than we use.
    keep = []
    for s in pd.unique(studies):
        rows = idx[studies == s]
        keep.append(rows if len(rows) <= max_cells_per_study
                    else rng.choice(rows, max_cells_per_study, replace=False))
    keep = np.sort(np.concatenate(keep))

    sub = adata[keep].to_memory()
    counts, source, n_kept, n_total = _raw_counts(sub, min_cells_per_gene)
    study = sub.obs[study_col].astype(str).values

    n_per = pd.Series(study).value_counts().sort_index()
    print(f"loaded {counts.shape[0]:,} cells x {counts.shape[1]:,} genes "
          f"from {len(n_per)} studies (matrix: {source}; "
          f"{n_kept:,}/{n_total:,} genes kept, dense size "
          f"{counts.nbytes / 1e9:.1f} GB)")
    print("  cells per study:", dict(n_per))
    return counts, study


def _raw_counts(adata, min_cells_per_gene=10):
    """Return a dense raw-count matrix, refusing to proceed on transformed data.

    CELLxGENE objects carry normalised values in `X` and the counts in `raw`.
    Feeding log-normalised values into HVGPCA -- which does its own CP10K and
    log1p -- would silently double-transform and quietly change every result.

    Genes are filtered on the sparse matrix *before* densifying. HLCA carries
    ~56k genes, and 15,000 cells x 56k genes in float64 is 6.7 GB of mostly
    zeros; dropping genes detected in fewer than `min_cells_per_gene` cells
    typically cuts that several-fold. It cannot change the HVG selection
    meaningfully, since a gene detected in under ten cells is never among the
    top 2,000 by variance.
    """
    import scipy.sparse as sp

    candidates = []
    if adata.raw is not None:
        candidates.append(("raw.X", adata.raw.X))
    candidates.append(("X", adata.X))

    for name, M in candidates:
        # Integer check on the stored values only -- cheap and exact for sparse,
        # and it never densifies a matrix we are about to reject.
        vals = M.data if sp.issparse(M) else np.asarray(M).ravel()
        vals = vals[np.isfinite(vals)]
        if vals.size == 0:
            continue
        if not (np.allclose(vals, np.round(vals)) and vals.max() > 50):
            continue

        detected = (np.asarray((M > 0).sum(axis=0)).ravel() if sp.issparse(M)
                    else (np.asarray(M) > 0).sum(axis=0))
        keep = detected >= min_cells_per_gene
        if keep.sum() == 0:
            raise SystemExit(
                f"no genes detected in >= {min_cells_per_gene} cells; lower "
                "--min-cells-per-gene or check the matrix"
            )
        if keep.sum() < 500:
            print(f"  WARNING: only {int(keep.sum())} genes pass the detection "
                  f"filter. Fine for a test object, suspicious for real data.",
                  file=sys.stderr)
        Msub = M[:, keep]
        A = np.asarray(Msub.todense()) if sp.issparse(Msub) else np.asarray(Msub)
        return A.astype(np.float64), name, int(keep.sum()), int(len(keep))

    raise SystemExit(
        "could not find a raw-count matrix in `raw.X` or `X` -- both look "
        "transformed (non-integer, or max <= 50). HVGPCA applies CP10K + log1p "
        "itself, so passing normalised values double-transforms. Point this at "
        "an object that retains counts."
    )


# --------------------------------------------------------------------------
# the measurement
# --------------------------------------------------------------------------

def min_detectable_shift(null, n_lines, alpha=0.05, power=0.8,
                         grid=np.arange(0.0, 0.85, 0.025), n_boot=400, rng=None):
    """Smallest median shift that n_lines can detect against this empirical null.

    Lines are drawn from the null itself and shifted down by delta, so the only
    thing varying is the effect size -- the null's own shape, bimodality
    included, is carried through rather than assumed away.
    """
    rng = rng or np.random.default_rng(0)
    null = np.asarray(null, dtype=float)
    # Below ~12 pairs the rank test has too few distinct outcomes for the
    # bootstrap to mean anything. Returning NaN is the honest answer.
    if len(null) < 12:
        return float("nan")
    for delta in grid:
        rejects = 0
        for _ in range(n_boot):
            lines = np.clip(rng.choice(null, size=n_lines, replace=True) - delta, 1e-6, 1 - 1e-6)
            if stats.mannwhitneyu(lines, null, alternative="less").pvalue < alpha:
                rejects += 1
        if rejects / n_boot >= power:
            return float(delta)
    return float("nan")   # not detectable at any shift within the grid


def run_ladder(counts, study, k_values, n_reps, pair_cap, n_eval,
               n_lines, pca_components, n_top_genes, random_state=0,
               checkpoint=None):
    """One row per (study count, repetition).

    ``checkpoint`` is a path rewritten after every row. A 25-repetition sweep
    of the best-covered lineage does not finish inside a 12-hour wall clock,
    and before this the whole run was written once at the end -- so a kill at
    85% left an empty directory and the only copy of the numbers was the job
    log (23 Nov). Each row now reaches disk as it is produced."""
    rng = np.random.default_rng(random_state)
    mk = lambda: HVGPCA(n_components=pca_components, n_top_genes=n_top_genes)  # noqa: E731
    all_studies = np.unique(study)
    rows = []

    for k in k_values:
        if k > len(all_studies):
            continue
        for rep in range(n_reps):
            chosen = rng.choice(all_studies, size=k, replace=False)
            m = np.isin(study, chosen)
            c, s = counts[m], study[m]

            folds = leave_one_study_out_fitted(
                c, s, {}, mk, n_eval=n_eval, random_state=int(rng.integers(1e6)),
            )
            pc = summarise_folds(folds).set_index("group").loc[POSITIVE_CONTROL]

            # All k(k-1) ordered pairs, capped only for compute. At k=3 that
            # is 6 pairs and no cap binds -- the null is coarse because the data
            # is, which is the point of the experiment.
            n_pairs = min(k * (k - 1), pair_cap)
            null = study_level_null(
                c, s, embedder_factory=mk, n_pairs=n_pairs, n_eval=n_eval,
                random_state=int(rng.integers(1e6)),
            )
            grid = tuple(sorted(set(LINE_GRID) | {n_lines}))
            shifts = {m: min_detectable_shift(null, n_lines=m, rng=rng)
                      for m in grid}
            mds = shifts[n_lines]   # same computation, not a second draw

            rows.append({
                "n_studies": k, "rep": rep,
                "cell_pc_median": float(pc["median_fidelity"]),
                "cell_pc_ks": float(pc["median_ks"]),
                "study_null_mean": float(np.mean(null)),
                "study_null_sd": float(np.std(null)),
                "study_null_bimodality": float(np.mean((null < 0.2) | (null > 0.8))),
                "min_detectable_shift": mds,
                "n_null_pairs": len(null),
                **{f"shift_n{m}": v for m, v in shifts.items()},
            })
            print(f"  k={k:>2} rep={rep}  pc_median={pc['median_fidelity']:.3f}  "
                  f"null_mean={np.mean(null):.3f}  pairs={len(null):>3}  "
                  f"bimodal={rows[-1]['study_null_bimodality']:.2f}  "
                  f"min_shift={mds:.3f}", flush=True)
            if checkpoint is not None:
                tmp = Path(checkpoint).with_suffix(".partial.tmp")
                pd.DataFrame(rows).to_csv(tmp, index=False)
                tmp.replace(checkpoint)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# figure + report
# --------------------------------------------------------------------------

def _style(ax):
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(BASELINE)
    ax.tick_params(colors=MUTED, labelsize=9, length=3)
    for lbl in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
        lbl.set_color(INK_2)
    ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)


def make_figure(df, lineage, available, outdir, n_lines):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    g = df.groupby("n_studies")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))
    fig.patch.set_facecolor(SURFACE)

    # Panel A -- is the null still centred?
    _style(ax1)
    ax1.axhline(0.5, color=INK_2, lw=1.4, zorder=2)
    ax1.annotate("0.5 = calibrated", xy=(1.0, 0.5), xycoords=ax1.get_yaxis_transform(),
                 xytext=(6, 0), textcoords="offset points", fontsize=9, color=INK_2,
                 va="center")
    for col, label, marker in (("cell_pc_median", "cell-level positive control", "o"),
                               ("study_null_mean", "study-level null mean", "s")):
        mean, sd = g[col].mean(), g[col].std().fillna(0)
        ax1.errorbar(mean.index, mean.values, yerr=sd.values, color=BLUE, lw=2.0,
                     marker=marker, markersize=8, markeredgecolor=SURFACE,
                     markeredgewidth=2, capsize=4, zorder=3,
                     alpha=1.0 if marker == "o" else 0.45, label=label)
    ax1.set_ylim(0.2, 0.8)
    ax1.legend(frameon=False, fontsize=9, loc="lower left", labelcolor=INK_2)
    ax1.set_xlabel("reference studies", fontsize=10, color=INK_2, labelpad=8)
    ax1.set_ylabel("fidelity score", fontsize=10, color=INK_2, labelpad=8)
    ax1.set_title("A  Calibration holds as studies are removed", fontsize=11,
                  color=INK, loc="left", pad=10)
    ax1.set_xticks(sorted(df["n_studies"].unique()))

    # Panel B -- the design question: how many lines buy what?
    _style(ax2)
    for colour, m in zip(SERIES, LINE_GRID):
        col = f"shift_n{m}"
        if col not in df.columns:
            continue
        mean = g[col].mean()
        ax2.plot(mean.index, mean.values, color=colour, lw=2.0, marker="o",
                 markersize=7, markeredgecolor=SURFACE, markeredgewidth=2,
                 zorder=3, label=f"{m} lines")
        last = mean.dropna()
        if len(last):
            ax2.annotate(f"{m}", (last.index[-1], last.values[-1]),
                         xytext=(7, 0), textcoords="offset points", fontsize=9.5,
                         color=INK_2, va="center")
    if available in g.groups:
        ax2.axvline(available, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=2)
        ax2.annotate(f"{lineage} has {available}", xy=(available, 0.02),
                     xycoords=ax2.get_xaxis_transform(), xytext=(-6, 0),
                     textcoords="offset points", fontsize=9, color=MUTED,
                     rotation=90, ha="right", va="bottom")
    ax2.margins(x=0.14)
    ax2.legend(frameon=False, fontsize=9, loc="lower left", labelcolor=INK_2,
               title="independent lines", title_fontsize=9)
    ax2.set_xlabel("reference studies", fontsize=10, color=INK_2, labelpad=8)
    ax2.set_ylabel("smallest detectable shift\n(score units)", fontsize=10,
                   color=INK_2, labelpad=8)
    ax2.set_title("B  What more lines buy you", fontsize=11, color=INK, loc="left", pad=10)
    ax2.set_xticks(sorted(df["n_studies"].unique()))

    fig.suptitle(f"Study-count calibration — {lineage}", fontsize=12.5, color=INK,
                 x=0.005, ha="left", y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_study_count_{lineage}.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def write_report(df, lineage, available, outdir, meta):
    g = df.groupby("n_studies").mean(numeric_only=True).round(3)
    L = [f"# Study-count calibration — {lineage}\n",
         f"_Generated {_dt.date.today().isoformat()} from `{meta['h5ad']}`_\n",
         f"_{meta['n_cells']:,} cells, {available} studies, "
         f"capped at {meta['cap']:,} cells per study, "
         f"studies below {meta['min_cells_per_study']} cells dropped_\n"]
    if meta["excludes"]:
        L.append(f"_Excluded: {', '.join(meta['excludes'])}_\n")

    L += ["## The question\n",
          "The density QC found cells-per-study is comfortable in this reference",
          "but studies are scarce. This measures what that costs: how few studies",
          "the null tolerates, and what effect size survives at the count each",
          "lineage actually has.\n",
          f"![study-count calibration](fig_study_count_{lineage}.png)\n",
          "**Figure.** (A) Both calibration readouts against reference study count;",
          "0.5 is correct for each. (B) The smallest shift in score units that",
          f"{meta['n_lines']} independent lines can detect at alpha=0.05, 80% power,",
          "bootstrapped from the empirical study-level null at each count.\n",
          "## Results\n", as_table(g), "\n",
          "## Reading this\n",
          "- `cell_pc_median` and `study_null_mean` must both sit near 0.5. Drift",
          "  means the null is miscalibrated at that study count and no score",
          "  computed there can be believed.",
          "- `study_null_bimodality` is the fraction of study-level scores outside",
          "  [0.2, 0.8]. It rises as studies are removed, because each pair reduces",
          "  to asking which of two single batch draws landed further out.",
          "- `shift_n3/5/10/20` is the headline: the smallest detectable shift",
          "  with that many independent lines. A value of 0.30 means a fidelity gap",
          "  below 0.30 score units is invisible to the design, however many cells",
          "  are sequenced. `NaN` means nothing in the grid was detectable, which",
          "  at low study counts is the honest answer rather than a failure.",
          "- A calibrated population scores 0.5, so a required shift above ~0.45",
          "  means only a near-total collapse is detectable. Read that as the",
          "  design being underpowered, not as the cells being fine.\n"]

    row = g.loc[available] if available in g.index else None
    if row is not None:
        L += [f"## At the {available} studies this lineage has\n",
              f"- positive control: {row['cell_pc_median']:.3f} (want 0.5)",
              f"- study-level null mean: {row['study_null_mean']:.3f} (want 0.5)",
              f"- bimodality: {row['study_null_bimodality']:.2f}",
              f"- **minimum detectable shift: {row['min_detectable_shift']:.3f}**\n"]
    (outdir / f"study_count_calibration_{lineage}.md").write_text("\n".join(L))


# --------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description="Study-count calibration")
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--lineage", required=True, choices=sorted(TARGET_LINEAGES))
    ap.add_argument("--cell-type-col", default="ann_level_3")
    ap.add_argument("--study-col", default="study")
    ap.add_argument("--exclude", action="append", default=[], metavar="COL=VALUE")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--max-cells-per-study", type=int, default=1500)
    ap.add_argument("--min-cells-per-gene", type=int, default=10,
                    help="drop genes below this before densifying; saves memory")
    ap.add_argument("--min-cells-per-study", type=int, default=100,
                    help="drop studies below this; they cannot supply a null")
    ap.add_argument("--n-reps", type=int, default=3)
    ap.add_argument("--pair-cap", type=int, default=40,
                    help="max study pairs per fit; k(k-1) is used when smaller")
    ap.add_argument("--n-eval", type=int, default=300)
    ap.add_argument("--n-lines", type=int, default=5,
                    help="independent iPSC lines the power calculation assumes")
    ap.add_argument("--pca-components", type=int, default=30)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    ap.add_argument("--quick", action="store_true", help="fewer reps/pairs, for a smoke test")
    args = ap.parse_args()

    if args.quick:
        args.n_reps, args.pair_cap, args.n_eval = 1, 20, 150

    outdir = Path(args.outdir or f"results/study_count_{args.lineage}")
    outdir.mkdir(parents=True, exist_ok=True)

    counts, study = load_lineage(
        args.h5ad, args.lineage, args.cell_type_col, args.study_col,
        args.exclude, args.max_cells_per_study, args.min_cells_per_gene,
        args.min_cells_per_study,
    )
    available = len(np.unique(study))
    if available < 4:
        print(f"only {available} studies -- nothing to subsample", file=sys.stderr)
        return 1

    k_values = sorted({available} | set(range(3, available, 2)), reverse=True)
    print(f"\nladder: {k_values}  ({args.n_reps} reps each)\n")
    partial = outdir / f"study_count_{args.lineage}_partial.csv"
    df = run_ladder(counts, study, k_values, args.n_reps, args.pair_cap,
                    args.n_eval, args.n_lines, args.pca_components,
                    args.n_top_genes, checkpoint=partial)

    df.to_csv(outdir / f"study_count_{args.lineage}.csv", index=False)
    partial.unlink(missing_ok=True)   # the complete table supersedes it
    print("\n" + df.groupby("n_studies").mean(numeric_only=True).round(3).to_string())

    try:
        make_figure(df, args.lineage, available, outdir, args.n_lines)
    except ImportError:
        print("matplotlib unavailable; table written without figure", file=sys.stderr)
    write_report(df, args.lineage, available, outdir,
                 {"h5ad": args.h5ad, "n_cells": len(study), "cap": args.max_cells_per_study,
                  "excludes": args.exclude, "n_lines": args.n_lines,
                  "min_cells_per_study": args.min_cells_per_study})
    print(f"\nwrote {outdir}/study_count_calibration_{args.lineage}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
