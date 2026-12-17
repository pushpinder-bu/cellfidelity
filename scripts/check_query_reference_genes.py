#!/usr/bin/env python3
"""Why are genuine primary query cells landing out-of-distribution?

When the held-out control scores normally but every query population is
80-99% OOD, the reference is not the problem -- the control is drawn from it
and passes. The queries arrive by a different path (`load_engineered` off a
Seurat export) and the usual cause is gene space: the two sides intersect on
symbols, and a symbol that was suffixed, aliased or left as an Ensembl id
matches nothing.

A raw shared-gene count hides this. 25,000 shared genes is useless if the
genes carrying the signal are the missing ones, so this weighs the overlap by
expression and checks the reference's HVGs specifically, since those are what
the PCA is fitted on.

  check_query_reference_genes.py --h5ad data/ref_blood_v2.h5ad \
      --export data/exports/icd4 [--n-hvg 2000]
"""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--export", required=True)
    ap.add_argument("--n-hvg", type=int, default=2000)
    a = ap.parse_args()

    import anndata as ad
    ref = ad.read_h5ad(a.h5ad, backed="r")
    ref_genes = pd.Index(ref.var_names.astype(str))

    exp = Path(a.export)
    q_genes = pd.Index(
        [l.strip() for l in (exp / "features.tsv").read_text().splitlines() if l.strip()])
    M = sp.load_npz(exp / "counts.npz").tocsc()
    if M.shape[1] != len(q_genes):
        raise SystemExit(f"export is inconsistent: {M.shape[1]} columns vs "
                         f"{len(q_genes)} features")

    shared = ref_genes.intersection(q_genes)
    print(f"reference genes : {len(ref_genes):,}")
    print(f"query genes     : {len(q_genes):,}")
    print(f"shared          : {len(shared):,}")
    print()

    # --- the number that actually matters -------------------------------
    tot = np.asarray(M.sum(axis=0)).ravel()
    per_gene = pd.Series(tot, index=q_genes)
    per_gene = per_gene.groupby(level=0).sum()
    kept = float(per_gene.reindex(shared).fillna(0).sum())
    allc = float(per_gene.sum())
    print(f"query counts inside the shared gene set : {100*kept/allc:6.2f}%")
    if 100 * kept / allc < 80:
        print("  ^^ below 80%: most of the query's signal is being discarded,")
        print("     which is enough on its own to push every cell out of the")
        print("     reference's distribution.")
    print()

    # --- what is being lost, by size ------------------------------------
    missing = per_gene.drop(index=shared, errors="ignore").sort_values(ascending=False)
    print("largest query genes with no match in the reference:")
    for g, v in missing.head(20).items():
        print(f"   {g:22s} {v/allc*100:6.3f}% of query counts")
    print()

    looks_ensembl = missing.index.str.startswith(("ENSG", "ENST"))
    print(f"unmatched genes that are Ensembl ids : {int(looks_ensembl.sum()):,}"
          f"  ({missing[looks_ensembl].sum()/allc*100:.2f}% of counts)")
    sfx = ref_genes[ref_genes.str.contains(r"-\d+$", regex=True)]
    print(f"reference symbols carrying a dedup suffix (-1, -2 ...): {len(sfx):,}")
    print()

    # --- the HVGs the embedding is fitted on -----------------------------
    try:
        import scanpy as sc
        sub = ref[:, :].to_memory() if ref.isbacked else ref
        tmp = sub.copy()
        sc.pp.normalize_total(tmp, target_sum=1e4)
        sc.pp.log1p(tmp)
        sc.pp.highly_variable_genes(tmp, n_top_genes=a.n_hvg)
        hvg = pd.Index(tmp.var_names[tmp.var["highly_variable"]].astype(str))
        hit = hvg.intersection(q_genes)
        print(f"reference HVGs ({len(hvg):,}) present in the query: {len(hit):,} "
              f"({100*len(hit)/len(hvg):.1f}%)")
        if len(hit) / len(hvg) < 0.9:
            print("  ^^ the PCA is fitted on genes the query largely does not")
            print("     have, so query cells are projected from near-zero rows.")
    except Exception as e:                                   # noqa: BLE001
        print(f"(HVG check skipped: {e})")


if __name__ == "__main__":
    main()
