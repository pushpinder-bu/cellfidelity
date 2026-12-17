#!/usr/bin/env python3
"""Build the Tsukui adult lung mesenchyme reference on RAW counts.

TsukuiHuman.h5ad carries corrected values, not counts: row sums 1,950-2,350,
non-integer, and its nCount_RNA equals those corrected sums. Depth cannot be
equalised on it (trap 10). GSE132771 deposits the raw per-sample 10x matrices,
and the 37,934 annotated cells join onto the six human `_Lin` samples at 100%
on (sample, 16-bp barcode) -- checked by scripts/inspect_tsukui_geo.py.

This puts Tsukui's labels on those raw counts.

Two checks, printed rather than assumed:
* every labelled cell is found (refuses otherwise);
* raw total / Tsukui's corrected total, per cell. It will NOT be 1 -- their
  nCount_RNA was computed after correction -- but a tight, sample-stable ratio
  says these are the same cells, and its size says how much was removed.

Genes: symbols, duplicates within a sample summed, then intersected across
the six samples (four ship Cell Ranger 2 `genes.tsv`, two ship Cell Ranger 3
`features.tsv`, which differ slightly in gene set).

  build_tsukui_reference.py --geo-dir data/reference_data/tsukui/GSE132771 \
      --labels data/reference_data/tsukui/tsukui_labels.csv --out data/ref_tsukui.h5ad
"""
from __future__ import annotations
import argparse, gzip
from pathlib import Path
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp


def one(gdir: Path, samp: str):
    mtx = next(gdir.glob(f"GSM*_{samp}_matrix.mtx.gz"))
    bcf = next(gdir.glob(f"GSM*_{samp}_barcodes.tsv.gz"))
    gf = next(iter(list(gdir.glob(f"GSM*_{samp}_genes.tsv.gz")) +
                   list(gdir.glob(f"GSM*_{samp}_features.tsv.gz"))))
    with gzip.open(mtx, "rb") as fh:
        M = sp.csr_matrix(scipy.io.mmread(fh))                       # genes x cells
    bc = pd.read_csv(bcf, header=None)[0].astype(str).str.replace(r"-\d+$", "", regex=True)
    g = pd.read_csv(gf, sep="\t", header=None)
    if g.shape[1] >= 3:   # CR3 features: keep gene expression rows only
        ge = (g[2].astype(str) == "Gene Expression").to_numpy()
        g, M = g[ge].reset_index(drop=True), M[ge]
    sym = g[1].astype(str).to_numpy()
    codes, uniq = pd.factorize(sym)
    agg = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))),
                        shape=(len(uniq), len(codes)))
    M = (agg @ M).tocsr()                                            # summed duplicates
    if M.shape[1] != len(bc):
        raise SystemExit(f"{samp}: {M.shape[1]} matrix columns vs {len(bc)} barcodes")
    return M, pd.Index(uniq), pd.Series(np.arange(len(bc)), index=bc.to_numpy()), \
        gf.name.split("_", 3)[-1], int((pd.Series(sym).duplicated()).sum())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--geo-dir", default="data/reference_data/tsukui/GSE132771")
    ap.add_argument("--labels", default="data/reference_data/tsukui/tsukui_labels.csv")
    ap.add_argument("--out", default="data/ref_tsukui.h5ad")
    a = ap.parse_args()
    import anndata as ad

    lab = pd.read_csv(a.labels)
    gdir = Path(a.geo_dir)
    parts = []
    for samp, L in lab.groupby("sample", sort=True):
        M, genes, pos, gfile, ndup = one(gdir, samp)
        idx = pos.reindex(L["barcode"].to_numpy())
        if idx.isna().any():
            raise SystemExit(f"{samp}: {int(idx.isna().sum())} labelled cells not in the GEO matrix")
        X = M[:, idx.to_numpy().astype(int)].T.tocsr()               # cells x genes
        raw = np.asarray(X.sum(axis=1)).ravel()
        r = raw / np.maximum(L["nCount_RNA"].to_numpy(), 1)
        print(f"{samp:9s} {len(L):6,} cells  {len(genes):6,} genes ({gfile}, {ndup} dup symbols summed)  "
              f"raw/corrected median {np.nanmedian(r):.3f}  IQR {np.nanpercentile(r,25):.3f}-{np.nanpercentile(r,75):.3f}  "
              f"corr {np.corrcoef(raw, L['nCount_RNA'])[0,1]:.3f}")
        parts.append((X, genes, L))

    shared = parts[0][1]
    for _, g, _ in parts[1:]:
        shared = shared.intersection(g)
    print(f"\ngenes shared by all {len(parts)} samples: {len(shared):,}")
    Xs, obs = [], []
    for X, g, L in parts:
        col = pd.Series(np.arange(len(g)), index=g).reindex(shared).to_numpy()
        Xs.append(X[:, col])
        obs.append(L)
    X = sp.vstack(Xs).tocsr().astype(np.int32)
    obs = pd.concat(obs, ignore_index=True)
    obs.index = obs["obs_name"].astype(str).to_numpy()
    obs = obs.rename(columns={"nCount_RNA": "nCount_tsukui_corrected"})
    obs["nCount_raw"] = np.asarray(X.sum(axis=1)).ravel()
    for c in ("subtype", "donor", "disease", "sample"):
        obs[c] = obs[c].astype(str).astype("category")
    assert np.all(X.data == np.round(X.data)), "non-integer counts"

    A = ad.AnnData(X=X, obs=obs[["subtype", "donor", "disease", "sample", "barcode",
                                  "nCount_raw", "nCount_tsukui_corrected"]],
                   var=pd.DataFrame(index=pd.Index(shared.astype(str), name=None)))
    A.uns["provenance"] = {"source": "GSE132771 human _Lin samples, raw counts",
                           "labels": "TsukuiHuman.h5ad newid / ID / disease",
                           "n_cells": int(A.n_obs), "n_genes": int(A.n_vars)}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    A.write_h5ad(a.out, compression="gzip")
    print(f"\nwrote {a.out}  ({A.n_obs:,} cells x {A.n_vars:,} genes, integer counts)")
    t = pd.crosstab(obs["subtype"], obs["donor"])
    t["donors>=100"] = (t >= 100).sum(1)
    print(t.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
