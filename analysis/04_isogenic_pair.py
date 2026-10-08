"""V3: do isogenic mutant and corrected lines differ in fidelity, as predicted?

Why this experiment and not V1 first
------------------------------------
An isogenic pair shares donor, protocol, lab and often sequencing run, so the
batch confound is removed by construction rather than normalised away. It is
therefore the one place in this project where a single line is defensible --
which matters, because the study-count calibration says ten independent lines
are needed before the line-level test has useful power, and no single CReM study
provides ten.

What it can and cannot show
---------------------------
It CAN show whether the corrected genotype scores closer to primary AT2 than the
mutant, which is a direction predicted in advance.

It CANNOT put a confidence interval on that difference from one pair alone.
There is no replication of the mutant-vs-corrected contrast: one differentiation
per genotype means n=1 per arm. The honest design is therefore a **sign test
across every independent pair and timepoint available** -- GSE160801 (SFTPC
I73T) and GSE272862 (C121Y) give two genetic backgrounds, each at several
timepoints -- asking whether the predicted direction holds consistently. Weak
evidence, pre-registered direction, stated as such.

Usage
-----
    # 1. check gene harmonisation BEFORE committing to a run
    python analysis/04_isogenic_pair.py --h5ad HLCA.h5ad \\
        --engineered exported_dir/ --check-genes

    # 2. the real thing
    python analysis/04_isogenic_pair.py --h5ad HLCA.h5ad \\
        --engineered exported_dir/ --genotype-col genotype \\
        --timepoint-col day --outdir results/v3_sftpc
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
from cellfidelity.metrics import empirical_fidelity, knn_distance
from cellfidelity.offtarget import off_target_report
from cellfidelity.replication import score_lines, study_level_null

AT2_PATTERNS = ["type ii pneumocyte", "alveolar type 2", "at2", "pulmonary alveolar type 2"]

INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
MUT, COR = "#eb6834", "#2a78d6"     # categorical slots 2 and 1


# --------------------------------------------------------------------------
# loading
# --------------------------------------------------------------------------

def load_engineered(path: Path):
    """Read a directory written by scripts/seurat_export.R."""
    import scipy.io as sio
    import scipy.sparse as sp

    need = ["counts.mtx", "barcodes.tsv", "features.tsv", "metadata.csv"]
    missing = [f for f in need if not (path / f).exists()]
    if missing:
        raise SystemExit(f"{path} is missing {missing}. Run scripts/seurat_export.R first.")

    M = sio.mmread(path / "counts.mtx")          # genes x cells, as Seurat stores it
    M = sp.csr_matrix(M).T.tocsr()               # -> cells x genes
    genes = [l.strip() for l in (path / "features.tsv").read_text().splitlines() if l.strip()]
    cells = [l.strip() for l in (path / "barcodes.tsv").read_text().splitlines() if l.strip()]
    meta = pd.read_csv(path / "metadata.csv")

    if M.shape != (len(cells), len(genes)):
        raise SystemExit(
            f"shape mismatch: counts is {M.shape} but there are {len(cells)} "
            f"barcodes and {len(genes)} features"
        )
    if len(meta) != len(cells):
        raise SystemExit(f"metadata has {len(meta)} rows for {len(cells)} cells")
    meta.index = cells
    return M, np.array(genes), meta


def load_reference(h5ad, cell_type_col, study_col, max_per_study, min_per_study):
    """Primary AT2 from HLCA, capped per study, thin studies dropped."""
    import anndata as ad

    adata = ad.read_h5ad(h5ad, backed="r")
    obs = adata.obs
    labels = [c for c in obs[cell_type_col].unique()
              if any(p in str(c).lower() for p in AT2_PATTERNS)]
    if not labels:
        raise SystemExit(f"no AT2 labels matched in {cell_type_col!r}")
    print(f"reference AT2 labels: {labels}")

    idx = np.flatnonzero(obs[cell_type_col].isin(labels).values)
    studies = obs[study_col].values[idx]
    per = pd.Series(studies).value_counts()
    thin = sorted(per[per < min_per_study].index)
    if thin:
        print(f"  dropping {len(thin)} thin study(ies): "
              f"{', '.join(f'{t} ({per[t]})' for t in thin)}")
        m = ~np.isin(studies, thin)
        idx, studies = idx[m], studies[m]

    rng = np.random.default_rng(0)
    keep = []
    for s in pd.unique(studies):
        rows = idx[studies == s]
        keep.append(rows if len(rows) <= max_per_study
                    else rng.choice(rows, max_per_study, replace=False))
    keep = np.sort(np.concatenate(keep))

    sub = adata[keep].to_memory()
    import scipy.sparse as sp
    M = sub.raw.X if sub.raw is not None else sub.X
    vals = M.data if sp.issparse(M) else np.asarray(M).ravel()
    if not (np.allclose(vals, np.round(vals)) and vals.max() > 50):
        raise SystemExit("reference matrix does not look like raw counts")

    var = sub.raw.var if sub.raw is not None else sub.var
    return sp.csr_matrix(M), var, sub.obs[study_col].astype(str).values


def harmonise(ref_M, ref_var, eng_M, eng_genes, ref_gene_col, min_overlap):
    """Put both matrices on a shared gene space, keyed on symbols.

    This is the step that silently ruins cross-source comparisons. HLCA from
    CELLxGENE is indexed by Ensembl ID with symbols in a `var` column; a Seurat
    object from a CellRanger pipeline carries symbols as rownames. Mapping on
    the wrong key, or quietly dropping half the library, produces a fidelity
    gap that is an annotation artefact.
    """
    cols = list(ref_var.columns)
    if ref_gene_col and ref_gene_col in cols:
        ref_syms = ref_var[ref_gene_col].astype(str).values
        key = ref_gene_col
    elif "feature_name" in cols:
        ref_syms = ref_var["feature_name"].astype(str).values
        key = "feature_name"
    else:
        ref_syms = ref_var.index.astype(str).values
        key = "var index"
    print(f"reference gene key: {key}  (var columns: {cols})")

    # Ambiguous symbols are dropped rather than arbitrarily resolved.
    ref_s = pd.Series(np.arange(len(ref_syms)), index=ref_syms)
    dupes = ref_s.index.duplicated(keep=False)
    if dupes.any():
        print(f"  dropping {int(dupes.sum())} reference genes with duplicate symbols")
        ref_s = ref_s[~dupes]

    eng_s = pd.Series(np.arange(len(eng_genes)), index=eng_genes.astype(str))
    edup = eng_s.index.duplicated(keep=False)
    if edup.any():
        print(f"  dropping {int(edup.sum())} engineered genes with duplicate symbols")
        eng_s = eng_s[~edup]

    shared = ref_s.index.intersection(eng_s.index)
    ref_i, eng_i = ref_s[shared].values, eng_s[shared].values

    eng_total = eng_M.sum()
    captured = eng_M[:, eng_i].sum() / eng_total if eng_total else 0.0
    print(f"\ngene harmonisation")
    print(f"  reference genes : {ref_M.shape[1]:,}")
    print(f"  engineered genes: {eng_M.shape[1]:,}")
    print(f"  shared          : {len(shared):,}")
    print(f"  fraction of engineered counts retained: {captured:.3f}")

    if len(shared) < min_overlap:
        raise SystemExit(
            f"only {len(shared):,} shared genes (need >= {min_overlap:,}). The "
            "two sources are probably keyed differently -- check --ref-gene-col "
            "against the var columns printed above."
        )
    if captured < 0.70:
        raise SystemExit(
            f"shared genes capture only {captured:.1%} of the engineered library. "
            "Scoring on this gene space would measure the annotation mismatch, "
            "not the cells."
        )
    return ref_M[:, ref_i], eng_M[:, eng_i], np.asarray(shared)


# --------------------------------------------------------------------------
# figure + report
# --------------------------------------------------------------------------

def _is_corrected(label: str, corrected: str | None) -> bool:
    """Which arm is the corrected one.

    Falls back to a substring guess only when the caller did not say. Real
    genotype labels are often opaque -- "B2" and "C11" contain neither "corr"
    nor "wt" -- and a silent guess produces an empty paired-difference table
    and a figure in the wrong colours, with no error anywhere. Pass
    --corrected-label.
    """
    if corrected is not None:
        return str(label) == str(corrected)
    return "corr" in str(label).lower() or "wt" in str(label).lower()


def make_figure(scores, null, groups, outdir, tag, corrected=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    tps = sorted({g["timepoint"] for g in groups})
    fig, ax = plt.subplots(figsize=(8.0, 0.75 * len(tps) + 2.4))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    lo, hi = np.percentile(null, [10, 90])
    ax.axvspan(lo, hi, color=GRID, zorder=0)
    ax.axvline(float(np.median(null)), color=BASELINE, lw=1.4, zorder=1)
    ax.annotate("primary studies, 10-90%", xy=(float(np.median(null)), 1.0),
                xycoords=ax.get_xaxis_transform(), xytext=(0, 8),
                textcoords="offset points", fontsize=9, color=MUTED,
                ha="center", va="bottom")

    for i, tp in enumerate(tps):
        pair = {g["genotype"]: scores[g["name"]] for g in groups if g["timepoint"] == tp}
        if len(pair) == 2:
            xs = list(pair.values())
            ax.plot(xs, [i, i], color=MUTED, lw=1.2, zorder=2)
        for geno, val in pair.items():
            colour = COR if _is_corrected(geno, corrected) else MUT
            ax.scatter([val], [i], s=90, color=colour, edgecolor=SURFACE,
                       linewidth=2, zorder=3,
                       label=geno if i == 0 else None)

    ax.set_yticks(range(len(tps)))
    ax.set_yticklabels(tps, fontsize=10, color=INK_2)
    ax.set_ylim(-0.7, len(tps) - 0.3)
    ax.invert_yaxis()
    ax.set_xlim(-0.02, 1.02)
    ax.set_xlabel("calibrated fidelity against primary AT2", fontsize=10,
                  color=INK_2, labelpad=8)
    ax.set_title(f"Isogenic pair \u2014 {tag}", fontsize=12, color=INK,
                 loc="left", pad=26)
    ax.legend(frameon=False, fontsize=9, loc="lower right", labelcolor=INK_2)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(BASELINE)
    ax.tick_params(colors=MUTED, length=3)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_isogenic_{tag}.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def write_report(outdir, tag, table, null, diffs, offtarget, meta):
    L = [f"# Isogenic pair — {tag}\n",
         f"_Generated {_dt.date.today().isoformat()}_\n",
         f"_Reference: {meta['n_ref']:,} primary AT2 cells from {meta['n_studies']} "
         f"studies; {meta['n_genes']:,} shared genes_\n",
         "## What this can show\n",
         "An isogenic pair shares donor, protocol and lab, so the batch confound",
         "is removed by construction rather than normalised away. That makes a",
         "single line defensible here, which it is nowhere else in this project.\n",
         "It cannot put a confidence interval on the difference: one",
         "differentiation per genotype is n=1 per arm. The test below is a sign",
         "test over every pair and timepoint, against a direction predicted in",
         "advance -- corrected should score closer to primary AT2 than mutant.\n",
         f"![isogenic](fig_isogenic_{tag}.png)\n",
         "**Figure.** Each row is a timepoint; the two points are the genotypes,",
         "joined. The shaded band is the 10-90% range of scores achieved by",
         "genuine primary studies scored as foreign populations -- a population",
         "inside it is indistinguishable from real primary AT2.\n",
         "## Scores\n", table.to_markdown(index=False), "\n"]

    if diffs is not None and len(diffs):
        n_pos = int((diffs["difference"] > 0).sum())
        p = stats.binomtest(n_pos, len(diffs), 0.5, alternative="greater").pvalue
        L += ["## Paired differences (corrected minus mutant)\n",
              diffs.to_markdown(index=False), "\n",
              f"Predicted direction in **{n_pos} of {len(diffs)}** pairs; "
              f"sign test p = {p:.3f}.\n"]
        if len(diffs) < 4:
            L.append("With fewer than four pairs a sign test cannot reach "
                     "conventional significance however consistent the direction. "
                     "Report the direction and the effect size, not the p-value.\n")

    if offtarget:
        L += ["## Off-target fraction\n",
              "The most batch-robust readout: cells with no good match anywhere in",
              "the primary reference, or whose neighbours are a different cell type.\n"]
        for name, r in offtarget.items():
            L.append(f"- **{name}**: {r}")
        L.append("")

    L += ["## Null context\n",
          f"- study-level null: median {np.median(null):.3f}, "
          f"10-90% {np.percentile(null, 10):.3f}-{np.percentile(null, 90):.3f}, "
          f"n = {len(null)} study pairs",
          "- a score inside that band is indistinguishable from a genuine primary",
          "  population from an unseen study\n"]
    (outdir / f"isogenic_{tag}.md").write_text("\n".join(L))


# --------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description="V3 isogenic pair scoring")
    ap.add_argument("--h5ad", required=True, help="HLCA reference")
    ap.add_argument("--engineered", required=True, help="dir from seurat_export.R")
    ap.add_argument("--genotype-col", default="genotype")
    ap.add_argument("--timepoint-col", default=None)
    ap.add_argument("--corrected-label", default=None,
                    help="value of --genotype-col naming the CORRECTED arm. "
                         "Without it the corrected arm is guessed from the "
                         "label text and opaque labels silently yield no "
                         "paired differences.")
    ap.add_argument("--cell-type-col", default="ann_level_3")
    ap.add_argument("--study-col", default="study")
    ap.add_argument("--ref-gene-col", default=None)
    ap.add_argument("--max-cells-per-study", type=int, default=1500)
    ap.add_argument("--min-cells-per-study", type=int, default=100)
    ap.add_argument("--min-overlap", type=int, default=5000)
    ap.add_argument("--n-repeats", type=int, default=8)
    ap.add_argument("--n-pairs", type=int, default=40)
    ap.add_argument("--n-eval", type=int, default=300)
    ap.add_argument("--pca-components", type=int, default=30)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    ap.add_argument("--tag", default="isogenic")
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--check-genes", action="store_true",
                    help="stop after harmonisation; run this first")
    args = ap.parse_args()

    eng_M, eng_genes, meta = load_engineered(Path(args.engineered))
    print(f"engineered: {eng_M.shape[0]:,} cells x {eng_M.shape[1]:,} genes")
    print(f"metadata columns: {list(meta.columns)}\n")

    ref_M, ref_var, ref_study = load_reference(
        args.h5ad, args.cell_type_col, args.study_col,
        args.max_cells_per_study, args.min_cells_per_study)
    print(f"reference: {ref_M.shape[0]:,} cells x {ref_M.shape[1]:,} genes, "
          f"{len(np.unique(ref_study))} studies")

    ref_M, eng_M, shared = harmonise(ref_M, ref_var, eng_M, eng_genes,
                                     args.ref_gene_col, args.min_overlap)
    if args.check_genes:
        print("\n--check-genes: stopping here. Harmonisation looks usable.")
        return 0

    if args.genotype_col not in meta.columns:
        raise SystemExit(f"--genotype-col {args.genotype_col!r} not in "
                         f"metadata: {list(meta.columns)}")

    outdir = Path(args.outdir or f"results/v3_{args.tag}")
    outdir.mkdir(parents=True, exist_ok=True)

    geno = meta[args.genotype_col].astype(str).values
    tp = (meta[args.timepoint_col].astype(str).values if args.timepoint_col
          else np.full(len(meta), "all"))

    if args.corrected_label is not None and args.corrected_label not in set(geno):
        raise SystemExit(
            f"--corrected-label {args.corrected_label!r} is not a value of "
            f"{args.genotype_col!r}. Present: {sorted(set(geno))}")

    groups, line_data = [], {}
    for g in pd.unique(geno):
        for t in pd.unique(tp[geno == g]):
            m = (geno == g) & (tp == t)
            if m.sum() < 50:
                print(f"  skipping {g}/{t}: only {m.sum()} cells")
                continue
            name = f"{g}_{t}"
            groups.append({"name": name, "genotype": g, "timepoint": t,
                           "n_cells": int(m.sum())})
            line_data[name] = np.asarray(eng_M[m].todense(), dtype=np.float64)
    if not groups:
        raise SystemExit("no group had >= 50 cells")
    print(f"\nscoring {len(groups)} groups: {[g['name'] for g in groups]}")

    ref_dense = np.asarray(ref_M.todense(), dtype=np.float64)
    mk = lambda: HVGPCA(n_components=args.pca_components,  # noqa: E731
                        n_top_genes=args.n_top_genes)

    null = study_level_null(ref_dense, ref_study, embedder_factory=mk,
                            n_pairs=args.n_pairs, n_eval=args.n_eval)
    scores = score_lines(ref_dense, ref_study, line_data, embedder_factory=mk,
                         n_repeats=args.n_repeats, n_eval=args.n_eval)

    table = pd.DataFrame(groups)
    table["fidelity"] = [scores[g["name"]] for g in groups]
    table["inside_null_band"] = [
        np.percentile(null, 10) <= v <= np.percentile(null, 90)
        for v in table["fidelity"]]
    print("\n" + table.to_string(index=False))

    rows = []
    for t in pd.unique(tp):
        at_t = {g["genotype"]: scores[g["name"]] for g in groups if g["timepoint"] == t}
        corr = [k for k in at_t if _is_corrected(k, args.corrected_label)]
        mut = [k for k in at_t if k not in corr]
        if len(corr) == 1 and len(mut) == 1:
            rows.append({"timepoint": t, "mutant": mut[0], "corrected": corr[0],
                         "difference": at_t[corr[0]] - at_t[mut[0]]})
    diffs = pd.DataFrame(rows) if rows else None
    if diffs is not None:
        print("\npaired differences (corrected - mutant):")
        print(diffs.to_string(index=False))

    offtarget = {}
    try:
        make_figure(scores, null, groups, outdir, args.tag,
                    corrected=args.corrected_label)
    except ImportError:
        print("matplotlib unavailable; no figure", file=sys.stderr)

    table.to_csv(outdir / f"isogenic_{args.tag}.csv", index=False)
    np.save(outdir / "study_level_null.npy", null)
    write_report(outdir, args.tag, table, null, diffs, offtarget,
                 {"n_ref": ref_M.shape[0], "n_studies": len(np.unique(ref_study)),
                  "n_genes": len(shared)})
    print(f"\nwrote {outdir}/isogenic_{args.tag}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
