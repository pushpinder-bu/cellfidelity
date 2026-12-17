#!/usr/bin/env python3
"""Fidelity scored against the primary cells in the same capture.

Why this exists
---------------
Scoring iCD4 against a CELLxGENE Census reference put PBMC_Tcell -- genuine
primary human T cells -- at 73.8% OOD and 3.8% above the control floor. A
primary cell cannot be out-of-distribution against a primary blood reference,
so that number is not about the cells: the Census null measures variation
*within* uniformly reprocessed Census data and does not contain the variation
this lab's pipeline introduces. Every query from outside Census fails it, and
the engineered numbers are bounded above by whatever the primary control can
reach -- 3.8%.

The fix is the one the bulk instrument uses on GSE184143 and the one
RUN_COMMANDS.md already prescribes for iLM: build the yardstick from primary
cells captured and processed alongside the engineered ones. Here that is
PBMC_Tcell, in the same export, same lane structure, same pipeline.

What it measures
----------------
How far each engineered cell sits from primary CD4 T cells, in units of how
far a held-out primary CD4 cell sits from the rest of them.

Design
------
* The comparator is the CD4 subset of PBMC, not all of PBMC. PBMC_Tcell is
  CD3-isolated and deliberately mixed CD4/CD8 (datainfo.txt), so scoring
  against the whole of it would measure distance to a mixture. The subset is
  taken from the identity axis of an existing Census run -- neighbour voting
  is the part that works, the distance calibration is the part that does not.
* Depth is equalised by binomial thinning before anything else (trap 10).
* The embedding is fitted on primary cells only and everything is projected
  into it, so the primary defines the space rather than the engineered cells
  pulling it.
* The null is leave-one-fold-out *within* the primary CD4 cells, refitting the
  embedding each fold. Held-out primary distances are the null; every query
  cell gets a percentile inside it.

The honest limit
----------------
PBMC here is ONE lane from ONE donor, so this null captures sampling and
within-sample heterogeneity, not donor-to-donor variation. It is therefore
NARROWER than a true primary-to-primary null, which makes engineered cells
look worse, not better. The ratio this reports is an upper bound on how far
out they are. Adding a second primary donor is the single change that would
most improve it -- see --extra-primary.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp


# Sex-linked genes. The iCD4 export pairs a female PBMC donor (XIST in 81% of
# cells) with a male iPSC line (RPS4Y1 in 96%), so these genes separate the
# arms for a reason that has nothing to do with T-cell identity -- and being
# highly variable, they can enter the HVG set and inflate every distance.
# Symbols only, because the export carries no chromosome annotation: XIST /
# TSIX on X, the expressed chrY genes, and the TTTY lncRNA family by pattern.
SEX_GENES = {
    "XIST", "TSIX", "JPX",
    "RPS4Y1", "RPS4Y2", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY", "USP9Y",
    "NLGN4Y", "TXLNGY", "PRKY", "TMSB4Y", "SRY", "TBL1Y", "PCDH11Y", "AMELY",
    "LINC00278", "GYG2P1", "TTTY14", "TTTY15", "KDM5D", "CYorf15A", "CYorf15B",
}
SEX_PATTERN = re.compile(r"^TTTY\d")


# ---------------------------------------------------------------- loading --
def load_export(path: Path) -> tuple[sp.csr_matrix, pd.Index, pd.DataFrame]:
    M = sp.load_npz(path / "counts.npz").tocsr()
    genes = pd.Index([l.strip() for l in
                      (path / "features.tsv").read_text().splitlines() if l.strip()])
    meta = pd.read_csv(path / "metadata.csv")
    if M.shape[0] != len(meta) or M.shape[1] != len(genes):
        raise SystemExit(f"export is inconsistent: counts {M.shape}, "
                         f"{len(meta)} metadata rows, {len(genes)} features")
    return M, genes, meta


def thin_to_depth(M: sp.csr_matrix, target: int, seed: int) -> sp.csr_matrix:
    """Binomial thinning to a common depth.

    Ranks are not depth control (trap 10) and neither is CP10K: a deeper cell
    detects more genes, and no rescaling puts the undetected ones back.
    """
    rng = np.random.default_rng(seed)
    M = M.tocsr().astype(np.int64)
    tot = np.asarray(M.sum(axis=1)).ravel()
    out = M.copy()
    for i in range(M.shape[0]):
        if tot[i] <= target:
            continue
        lo, hi = M.indptr[i], M.indptr[i + 1]
        vals = M.data[lo:hi]
        p = target / tot[i]
        out.data[lo:hi] = rng.binomial(vals, p)
    out.eliminate_zeros()
    return out


# -------------------------------------------------------------- embedding --
def fit_space(X: sp.csr_matrix, n_hvg: int, n_pcs: int, seed: int):
    """CP10K -> log1p -> HVG -> PCA, fitted on the reference cells alone."""
    from sklearn.decomposition import PCA

    def norm_log(A):
        A = A.tocsr().astype(np.float64)
        tot = np.asarray(A.sum(axis=1)).ravel()
        tot[tot == 0] = 1.0
        A = sp.diags(1e4 / tot) @ A
        A.data = np.log1p(A.data)
        return A

    L = norm_log(X)
    mu = np.asarray(L.mean(axis=0)).ravel()
    sq = np.asarray(L.multiply(L).mean(axis=0)).ravel()
    var = np.maximum(sq - mu ** 2, 0.0)
    hvg = np.argsort(var)[::-1][:n_hvg]
    hvg.sort()

    sub = L[:, hvg].toarray()
    centre = sub.mean(axis=0)
    scale = sub.std(axis=0)
    scale[scale == 0] = 1.0
    pca = PCA(n_components=min(n_pcs, sub.shape[0] - 1, len(hvg)),
              random_state=seed).fit((sub - centre) / scale)

    def project(Y: sp.csr_matrix) -> np.ndarray:
        S = norm_log(Y)[:, hvg].toarray()
        return pca.transform((S - centre) / scale)

    return project, hvg


def knn_distance(Q: np.ndarray, R: np.ndarray, k: int) -> np.ndarray:
    """Mean distance from each query row to its k nearest reference rows."""
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=min(k, len(R)), metric="euclidean").fit(R)
    d, _ = nn.kneighbors(Q)
    return d.mean(axis=1)


# ------------------------------------------------------------------- main --
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True,
                    help="directory with counts.npz / features.tsv / metadata.csv")
    ap.add_argument("--cells", default=None,
                    help="cells CSV from a Census run, used ONLY to pick the CD4 "
                         "subset of PBMC off the identity axis")
    ap.add_argument("--primary", default="PBMC_Tcell",
                    help="substring identifying the primary population")
    ap.add_argument("--cd4-vote", type=float, default=0.5,
                    help="minimum mean_target_vote for a PBMC cell to count as "
                         "primary CD4")
    ap.add_argument("--population-col", default="population")
    ap.add_argument("--target-depth", default="auto")
    ap.add_argument("--k", type=int, default=15)
    ap.add_argument("--n-folds", type=int, default=8)
    ap.add_argument("--n-hvg", type=int, default=2000)
    ap.add_argument("--pcs", type=int, default=30)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--exclude-sex-genes", action="store_true",
                    help="drop XIST/TSIX and chrY genes before anything else; "
                         "use whenever primary and engineered differ in sex")
    ap.add_argument("--exclude-genes", default=None,
                    help="file of gene symbols to drop, one per line")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    M, genes, meta = load_export(Path(a.export))

    dropped: list[str] = []
    if a.exclude_sex_genes or a.exclude_genes:
        drop = set()
        if a.exclude_sex_genes:
            drop |= {g for g in genes if g in SEX_GENES or SEX_PATTERN.match(g)}
        if a.exclude_genes:
            want = {l.strip() for l in Path(a.exclude_genes).read_text().splitlines()
                    if l.strip() and not l.startswith("#")}
            drop |= want & set(genes)
        keep_cols = np.array([g not in drop for g in genes])
        dropped = sorted(drop)
        M = M[:, keep_cols].tocsr()
        genes = genes[keep_cols]
        print(f"excluded {len(dropped)} genes before thinning: {', '.join(dropped)}")
    pop = meta[a.population_col].astype(str)
    print(f"export: {M.shape[0]:,} cells x {M.shape[1]:,} genes")
    for p, n in pop.value_counts().items():
        print(f"   {p:22s} {n:,}")

    # -- the primary comparator ------------------------------------------
    is_prim = pop.str.contains(a.primary, case=False, na=False)
    if not is_prim.any():
        raise SystemExit(f"no population matching {a.primary!r}")
    prim_idx = np.where(is_prim.to_numpy())[0]

    note = "all primary cells (no --cells given)"
    if a.cells:
        cc = pd.read_csv(a.cells)
        if "mean_target_vote" not in cc.columns:
            raise SystemExit("--cells has no mean_target_vote column")
        key = "cell_id" if "cell_id" in cc.columns else None
        if key is None:
            raise SystemExit("--cells has no cell_id column")
        vote = cc.set_index(key)["mean_target_vote"]
        bc = meta["cell_id"].astype(str) if "cell_id" in meta.columns else \
            pd.Series(meta.index.astype(str))
        v = bc.iloc[prim_idx].map(vote)
        keep = (v >= a.cd4_vote).fillna(False).to_numpy()
        matched = int(v.notna().sum())
        print(f"\nprimary CD4 subset: {matched:,}/{len(prim_idx):,} primary cells "
              f"matched the Census run; {int(keep.sum()):,} have "
              f"mean_target_vote >= {a.cd4_vote}")
        if keep.sum() < 200:
            raise SystemExit("fewer than 200 primary CD4 cells -- lower "
                             "--cd4-vote or check the cell_id join")
        prim_idx = prim_idx[keep]
        note = (f"PBMC cells with mean_target_vote >= {a.cd4_vote} "
                f"({len(prim_idx):,} of {int(is_prim.sum()):,})")

    query_idx = np.where((~is_prim).to_numpy())[0]
    print(f"\nprimary CD4 : {len(prim_idx):,}   ({note})")
    print(f"queries     : {len(query_idx):,}")

    # -- depth ------------------------------------------------------------
    tot = np.asarray(M.sum(axis=1)).ravel()
    med = pd.Series(tot).groupby(pop.to_numpy()).median()
    print("\nmedian counts per cell, before thinning:")
    for p, v in med.items():
        print(f"   {p:22s} {v:,.0f}")
    target = int(med.min()) if a.target_depth == "auto" else int(a.target_depth)
    print(f"thinning every cell to {target:,} counts "
          f"({'auto = shallowest population median' if a.target_depth=='auto' else 'set'})")
    Mt = thin_to_depth(M, target, a.seed)

    # -- folds -------------------------------------------------------------
    rng = np.random.default_rng(a.seed)
    fold_of = rng.permutation(len(prim_idx)) % a.n_folds
    rows = []
    for f in range(a.n_folds):
        ref = prim_idx[fold_of != f]
        held = prim_idx[fold_of == f]
        project, _ = fit_space(Mt[ref], a.n_hvg, a.pcs, a.seed + f)
        R = project(Mt[ref])
        d_null = knn_distance(project(Mt[held]), R, a.k)
        d_q = knn_distance(project(Mt[query_idx]), R, a.k)
        srt = np.sort(d_null)
        for idx, d in zip(held, d_null):
            rows.append({"fold": f, "row": int(idx), "population": pop.iloc[idx],
                         "is_null": True, "d": float(d),
                         "pct_of_null": float(np.searchsorted(srt, d) / len(srt))})
        for idx, d in zip(query_idx, d_q):
            rows.append({"fold": f, "row": int(idx), "population": pop.iloc[idx],
                         "is_null": False, "d": float(d),
                         "pct_of_null": float(np.searchsorted(srt, d) / len(srt))})
        print(f"  fold {f}: ref {len(ref):,}  held-out {len(held):,}  "
              f"null median d={np.median(d_null):.4f}")

    F = pd.DataFrame(rows)
    F.to_csv(out / "pbmc_null_folds.csv.gz", index=False)

    cells = (F.groupby(["row", "population", "is_null"], as_index=False)
               .agg(d=("d", "median"), pct_of_null=("pct_of_null", "median"),
                    n_folds=("fold", "nunique")))
    cells.to_csv(out / "pbmc_null_cells.csv.gz", index=False)

    null_med = float(cells.loc[cells.is_null, "d"].median())
    summ = []
    for p, g in cells.groupby("population"):
        summ.append({
            "population": p,
            "n_cells": len(g),
            "is_primary_null": bool(g.is_null.iloc[0]),
            "median_distance": float(g.d.median()),
            "ratio_vs_primary": float(g.d.median() / null_med),
            "pct_inside_null_p95": 100.0 * float((g.pct_of_null <= 0.95).mean()),
            "pct_inside_null_p99": 100.0 * float((g.pct_of_null <= 0.99).mean()),
            "median_pct_of_null": float(g.pct_of_null.median()),
        })
    S = pd.DataFrame(summ).sort_values("ratio_vs_primary")
    S.to_csv(out / "pbmc_null_summary.csv", index=False)

    print("\n" + "=" * 78)
    print(f"yardstick: held-out primary CD4 median distance = {null_med:.4f}")
    print(S.to_string(index=False))
    print("=" * 78)
    print("\nREAD THIS BEFORE QUOTING THE RESULT:")
    print("  Quote pct_inside_null_p95, not ratio_vs_primary. Distances")
    print("  concentrate in high dimensions, so the ratio compresses: on the")
    print("  synthetic check a population shifted 6x on 15% of its genes gave")
    print("  a ratio of only 1.13 while sitting 13.5% inside the null. The")
    print("  percentile separates; the ratio understates.")
    print("  The primary cells are ONE lane from ONE donor, so this null holds")
    print("  sampling and within-sample spread but NOT donor variation. It is")
    print("  narrower than a true primary-to-primary null, so these ratios are")
    print("  an UPPER bound on how far the engineered cells sit. A second")
    print("  primary donor is the one change that would most improve it.")

    (out / "provenance.json").write_text(json.dumps({
        "export": str(a.export), "primary": a.primary, "cd4_vote": a.cd4_vote,
        "excluded_genes": dropped,
        "primary_subset": note, "n_primary_cd4": int(len(prim_idx)),
        "target_depth": target, "k": a.k, "n_folds": a.n_folds,
        "n_hvg": a.n_hvg, "pcs": a.pcs, "seed": a.seed,
        "null_median_distance": null_med,
    }, indent=2))
    print(f"\nwrote -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
