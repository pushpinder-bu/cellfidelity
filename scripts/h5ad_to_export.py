"""Write the pipeline's engineered export from an .h5ad, without scanpy.

    python scripts/h5ad_to_export.py --h5ad X.h5ad --outdir data/ilm \
        --population orig.ident [--keep "orig.ident=D17Tplus,D26Tplus"]

The h5ad twin of `scripts/seurat_to_export.py`, writing the same four files
that `cellfidelity.io.load_engineered` reads. Several objects in this project
arrived as .h5ad rather than .RDS, and converting them through R or scanpy
just to re-serialise a counts matrix is a dependency this does not need.

Two checks, both of which an .h5ad can fail silently:

* **X must be whole numbers.** An .h5ad very often holds log-normalised data
  in `X` with the counts in `raw` or a layer, or nothing raw at all. Depth
  matching thins counts and is meaningless on normalised values (trap 10), so
  a non-integer `X` is refused by name rather than scored.
* **Column sums are checked against `nCount_RNA`** where the object carries
  it, the same guard seurat_to_export.py applies, for the same reason.

`--keep COL=a,b,c` subsets cells before writing, so one object holding both
an engineered and a primary arm can be split into two exports that are scored
as separate populations rather than pooled by accident.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--population", default=None,
                    help="obs column(s) joined with '+' copied to `population`")
    ap.add_argument("--keep", default=None, metavar="COL=v1,v2",
                    help="keep only cells whose COL is one of these values")
    ap.add_argument("--layer", default=None, help="use this layer instead of X")
    ap.add_argument("--max-cols", type=int, default=200,
                    help="obs columns with more distinct values are dropped "
                         "unless they are QC columns (they are per-cell scores)")
    args = ap.parse_args()

    import anndata as ad
    import scipy.sparse as sp

    A = ad.read_h5ad(args.h5ad)
    obs = A.obs.copy()
    print(f"  {A.n_obs:,} cells x {A.n_vars:,} genes")

    if args.keep:
        col, vals = args.keep.split("=", 1)
        want = [v.strip() for v in vals.split(",")]
        if col not in obs.columns:
            raise SystemExit(f"--keep names {col!r}, which is not in obs: {list(obs.columns)[:12]}")
        m = obs[col].astype(str).isin(want).to_numpy()
        if not m.any():
            raise SystemExit(f"--keep matched no cells; {col} has "
                             f"{sorted(obs[col].astype(str).unique())[:12]}")
        A, obs = A[m].copy(), obs.loc[m]
        print(f"  --keep {col}={want}: {A.n_obs:,} cells")

    X = A.layers[args.layer] if args.layer else A.X
    M = sp.csr_matrix(X)
    vals = M.data
    if not np.allclose(vals, np.round(vals)):
        raise SystemExit(
            "X is not whole numbers -- this is normalised or scaled data, not raw "
            "counts. Depth matching thins counts and is meaningless on it "
            "(DESIGN.md trap 10). Point --layer at a raw counts layer.")
    M.data = np.round(M.data).astype(np.int32)
    M.sort_indices()

    tot = np.asarray(M.sum(axis=1)).ravel()
    nnz = np.diff(M.indptr)
    for name, want in (("nCount_RNA", tot), ("nFeature_RNA", nnz)):
        if name in obs.columns:
            bad = int((~np.isclose(obs[name].to_numpy(float), want)).sum())
            print(f"  check {name}: {'OK' if bad == 0 else f'{bad:,} of {len(obs):,} cells DISAGREE'}")
            if bad:
                raise SystemExit("the matrix as read does not reproduce the object's own metadata")

    ALWAYS = ["nCount_RNA", "nFeature_RNA", "percent.mito", "percent_mito", "percent.mt"]
    keep = [c for c in obs.columns
            if obs[c].dtype == object or str(obs[c].dtype) == "category"
            or obs[c].nunique() < args.max_cols]
    keep = list(dict.fromkeys([c for c in ALWAYS if c in obs.columns] + keep))
    meta = obs[keep].copy()
    meta.insert(0, "cell_id", obs.index.astype(str))
    if args.population:
        cols = args.population.split("+")
        miss = [c for c in cols if c not in obs.columns]
        if miss:
            raise SystemExit(f"--population names missing columns: {miss}")
        meta["population"] = obs[cols].astype(str).agg("_".join, axis=1).to_numpy()
        print(f"  population: {sorted(meta['population'].unique())}")

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    sp.save_npz(out / "counts.npz", M, compressed=True)
    (out / "features.tsv").write_text("\n".join(A.var_names.astype(str)) + "\n")
    (out / "barcodes.tsv").write_text("\n".join(A.obs_names.astype(str)) + "\n")
    meta.to_csv(out / "metadata.csv", index=False)
    print(f"  wrote {out}/counts.npz ({M.shape[0]:,} x {M.shape[1]:,}), "
          f"{len(meta.columns)} metadata columns")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
