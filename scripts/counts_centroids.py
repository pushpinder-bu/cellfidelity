"""Pseudobulk centroids straight from raw counts: an .h5ad atlas or an export folder.

    # atlas: one centroid per cell type per donor
    python scripts/counts_centroids.py --h5ad HLCA.h5ad \
        --groups "ann_level_3+donor_id" --downsample 3230 --outdir out/hlca

    # engineered: one centroid per population of a cellfidelity export
    python scripts/counts_centroids.py --export data/crem_exports/iat1_d2 \
        --group-col population --downsample auto --outdir out/iat1_d2

Writes the two files `analysis/13_direction_test.py` reads, in the format of
`scripts/seurat_centroids.py` and `scripts/export_centroids.R`:

    centroids_<slug>.csv.gz   genes x groups, mean of log1p(CP10K) from COUNTS
    groups_<slug>.csv         group, n_cells, the columns that made it, and the
                              median UMI per cell before and after thinning

Why a third centroid writer. The other two read a Seurat object. The atlas
this project scores against is an .h5ad, and the engineered data already sit
in export folders made for the scoring runs. Building centroids from those
same files means the direction test and the fidelity score see the same
cells and the same counts.

Depth. `--downsample N` binomially thins every cell above N UMI to N before
normalising; cells at or below N are left alone (thinning up would invent
counts). `--downsample auto` (exports only) uses the lowest per-group median,
so every population of one run is compared at one depth. A mean of
log1p(CP10K) is not depth-invariant: a shallower cell has more zeros, and
log1p is not linear. The thinning draw is seeded (`--seed`).

Refusals: a matrix that is not integer counts; a grouping column that is not
in the file (the columns present are printed).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def slug_of(spec: str) -> str:
    return "".join(ch if ch.isalnum() else "_" for ch in spec).strip("_")


def require_counts(M, what: str) -> None:
    vals = M.data if sp.issparse(M) else np.asarray(M).ravel()
    if len(vals) and not np.allclose(vals, np.round(vals)):
        raise SystemExit(f"{what} is not integer counts; centroids are built "
                         "from raw counts only")


def thin_rows(M, target: float, rng) -> sp.csr_matrix:
    """Binomially thin the rows whose total exceeds `target`.

    Each count of such a row is kept with probability target / row total, the
    generative model for sequencing that cell less deeply. Rows at or below
    the target are returned unchanged.
    """
    M = sp.csr_matrix(M, dtype=np.int64, copy=True)
    tot = np.asarray(M.sum(axis=1)).ravel()
    p = np.clip(float(target) / np.maximum(tot, 1), 0.0, 1.0)
    per_nnz = np.repeat(p, np.diff(M.indptr))
    over = per_nnz < 1.0
    if over.any():
        M.data[over] = rng.binomial(M.data[over], per_nnz[over])
        M.eliminate_zeros()
    return M


def thin_and_measure(M, target, rng):
    """Thin on the whole library; return (counts, UMI before, UMI after)."""
    M = sp.csr_matrix(M)
    before = np.asarray(M.sum(axis=1)).ravel()
    if target is not None:
        M = thin_rows(M, target, rng)
    return M, before, np.asarray(M.sum(axis=1)).ravel()


def lognorm(M, totals=None) -> sp.csr_matrix:
    """log1p(CP10K) per cell, sparse in and out. `totals` is each cell's
    library size when `M` holds only some of its genes; the denominator is
    the whole library, not the genes that happen to be kept."""
    M = sp.csr_matrix(M, dtype=np.float64)
    tot = np.asarray(M.sum(axis=1)).ravel() if totals is None else np.asarray(totals, dtype=np.float64)
    M = sp.csr_matrix(sp.diags(1e4 / np.maximum(tot, 1.0)) @ M)
    M.data = np.log1p(M.data)
    return M


class Accumulator:
    """Running per-group sums of normalised expression, one block at a time."""

    def __init__(self, groups, n_genes: int):
        self.groups = list(groups)
        self.ix = {g: i for i, g in enumerate(self.groups)}
        self.S = np.zeros((len(self.groups), n_genes))
        self.n = np.zeros(len(self.groups), dtype=np.int64)
        self.before = {g: [] for g in self.groups}
        self.after = {g: [] for g in self.groups}

    def add(self, counts, labels, umi_before, umi_after) -> None:
        """`counts`: cells x genes, already thinned. The two depth vectors are
        per cell on the whole library: the second is the CP10K denominator,
        and both go into the groups table."""
        labels = np.asarray(labels)
        gi = np.array([self.ix[l] for l in labels])
        G = sp.csr_matrix((np.ones(len(gi)), (gi, np.arange(len(gi)))),
                          shape=(len(self.groups), len(gi)))
        self.S += np.asarray((G @ lognorm(counts, umi_after)).todense())
        self.n += np.bincount(gi, minlength=len(self.groups))
        for g in pd.unique(labels):
            m = labels == g
            self.before[g].append(umi_before[m]); self.after[g].append(umi_after[m])

    def write(self, outdir: Path, slug: str, genes, parts: pd.DataFrame) -> None:
        outdir.mkdir(parents=True, exist_ok=True)
        means = self.S / np.maximum(self.n, 1)[:, None]
        df = pd.DataFrame(means.T, index=pd.Index(genes, name="gene"), columns=self.groups)
        df.to_csv(outdir / f"centroids_{slug}.csv.gz")
        g = parts.copy()
        g.insert(0, "group", self.groups); g.insert(1, "n_cells", self.n)
        g["median_umi_before"] = [float(np.median(np.concatenate(self.before[k]))) for k in self.groups]
        g["median_umi_after"] = [float(np.median(np.concatenate(self.after[k]))) for k in self.groups]
        g.to_csv(outdir / f"groups_{slug}.csv", index=False)
        print(f"  wrote {outdir}/centroids_{slug}.csv.gz  ({df.shape[0]:,} genes x {df.shape[1]:,} groups)")


def symbols(var: pd.DataFrame, fallback: pd.DataFrame | None = None) -> np.ndarray:
    """Gene symbols for an .h5ad var table (CELLxGENE keeps them in a column)."""
    if "feature_name" in var.columns:
        return var["feature_name"].astype(str).to_numpy()
    if fallback is not None and "feature_name" in fallback.columns and var.index.equals(fallback.index):
        return fallback["feature_name"].astype(str).to_numpy()
    return var.index.astype(str).to_numpy()


def from_h5ad(args) -> None:
    import anndata as ad

    adata = ad.read_h5ad(args.h5ad, backed="r")
    obs = adata.obs
    cols = args.groups.split("+")
    missing = [c for c in cols if c not in obs.columns]
    if missing:
        raise SystemExit(f"{missing} not in the file. Columns present: {list(obs.columns)}")
    if args.downsample == "auto":
        raise SystemExit("--downsample auto is for export folders; give the atlas a number")
    target = None if args.downsample is None else float(args.downsample)

    parts = obs[cols].astype(str)
    labels = parts.agg("|".join, axis=1).to_numpy()
    vc = pd.Series(labels).value_counts()
    keep = sorted(vc[vc >= args.min_cells].index)
    rows = np.flatnonzero(np.isin(labels, keep))
    print(f"{args.h5ad}: {len(obs):,} cells, {len(vc):,} groups of {'+'.join(cols)}; "
          f"{len(keep):,} have >= {args.min_cells} cells ({len(rows):,} cells)")
    if not keep:
        raise SystemExit("no group reaches --min-cells")

    acc = genes = ok = None
    for start in range(0, len(rows), args.block):
        r = rows[start:start + args.block]
        sub = adata[r].to_memory()
        M = sub.raw.X if sub.raw is not None else sub.X
        require_counts(M, f"{args.h5ad} (block at row {start})")
        if acc is None:
            var = sub.raw.var if sub.raw is not None else sub.var
            sym = symbols(var, sub.var)
            ok = ~pd.Index(sym).duplicated(keep=False)
            genes = sym[ok]
            print(f"  genes: {len(sym):,}; {int((~ok).sum())} with a duplicated symbol dropped")
            acc = Accumulator(keep, int(ok.sum()))
        # thin on the whole library, then drop the duplicated symbols
        counts, u0, u1 = thin_and_measure(M, target, np.random.default_rng([args.seed, start]))
        acc.add(counts[:, np.flatnonzero(ok)], labels[r], u0, u1)
        print(f"  {min(start + args.block, len(rows)):,} / {len(rows):,} cells", flush=True)

    first = pd.DataFrame([k.split("|") for k in keep], columns=cols)
    acc.write(Path(args.outdir), slug_of(args.groups), genes, first)


def from_export(args) -> None:
    from cellfidelity.io import load_engineered

    M, genes, meta = load_engineered(Path(args.export))
    require_counts(M, args.export)
    if args.group_col not in meta.columns:
        raise SystemExit(f"{args.group_col!r} not in metadata.csv. Columns present: {list(meta.columns)}")
    labels = meta[args.group_col].astype(str).to_numpy()
    vc = pd.Series(labels).value_counts()
    keep = sorted(vc[vc >= args.min_cells].index)
    dropped = sorted(set(vc.index) - set(keep))
    if dropped:
        print(f"  dropping {len(dropped)} group(s) below {args.min_cells} cells: {dropped}")
    tot = np.asarray(M.sum(axis=1)).ravel()
    med = {g: float(np.median(tot[labels == g])) for g in keep}
    if args.downsample is None:
        target = None
    elif args.downsample == "auto":
        target = min(med.values())
    else:
        target = float(args.downsample)
    print(f"{args.export}: {M.shape[0]:,} cells, {len(keep)} groups; median UMI per group "
          + ", ".join(f"{g} {m:,.0f}" for g, m in med.items()))
    print("  thinning to " + (f"{target:,.0f} UMI per cell" if target is not None else "nothing (no --downsample)"))

    dup = pd.Index(genes).duplicated(keep=False)
    acc = Accumulator(keep, int((~dup).sum()))
    m = np.isin(labels, keep)
    counts, u0, u1 = thin_and_measure(sp.csr_matrix(M)[np.flatnonzero(m)], target,
                                      np.random.default_rng([args.seed, 0]))
    acc.add(counts[:, np.flatnonzero(~dup)], labels[m], u0, u1)
    acc.write(Path(args.outdir), slug_of(args.group_col), np.asarray(genes)[~dup],
              pd.DataFrame({args.group_col: keep}))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--h5ad", help="an .h5ad with raw counts (in .raw or .X)")
    src.add_argument("--export", help="a cellfidelity export folder")
    ap.add_argument("--groups", default="ann_level_3+donor_id",
                    help='h5ad: obs columns joined by "+", cell type first')
    ap.add_argument("--group-col", default="population", help="export: metadata.csv column")
    ap.add_argument("--downsample", default=None, metavar="UMI|auto",
                    help="thin cells above this many UMI; 'auto' (exports) = lowest group median")
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--block", type=int, default=20000, help="h5ad: cells read at a time")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    (from_h5ad if args.h5ad else from_export)(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
