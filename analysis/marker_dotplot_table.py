#!/usr/bin/env python3
"""Numbers behind a Seurat-style marker dot plot, optionally with reference rows.

For each group: percent of cells detecting each marker and Seurat's scaled
average expression (mean of expm1(log CP10K) per group, log1p, z-scored across
groups per gene, clipped to +/-2.5 -- what Seurat::DotPlot draws by default).

Unlike Seurat, every cell is first binomially thinned to one depth (trap 10):
groups sequenced at different depths otherwise differ in "% expressing" for no
biological reason. Thinning is independent per gene, so only the marker
columns are read: count ~ Binomial(count, depth / library size), library size
taken from the full row.

Markers: PSB's adult lung mesenchyme list (Adult_mesenchyme_makers_list.docx,
18 Dec 2026), seven populations.

  # co-culture samples only
  python analysis/marker_dotplot_table.py --query-h5ad data/reference_data/ilm/iLM_9_11_23.h5ad \
      --out results/private/marker_dotplot_coculture.csv
  # plus Tsukui adult reference populations (depth falls to the reference's)
  # every iLM/IPF population incl. GSE147066 and the epithelium control:
  python analysis/marker_dotplot_table.py --query-export data/merged_ilm_ipf \
      --groups invivo_GSE147066_Control invivo_GSE147066_IPF coculture_pLM_EPCAM_neg \
               coculture_B2andpLM_EPCAM_neg coculture_C11andpLM_EPCAM_neg coculture_iLM_EPCAM_neg \
               coculture_B2andiLM_EPCAM_neg coculture_C11andiLM_EPCAM_neg coculture_B2_EPCAM_pos \
      --ref-h5ad data/ref_tsukui.h5ad --depth 2500 --out results/private/panelB_markers.csv
  python analysis/marker_dotplot_table.py --query-h5ad data/reference_data/ilm/iLM_9_11_23.h5ad \
      --ref-h5ad data/ref_tsukui.h5ad --out results/private/marker_dotplot_with_tsukui.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

MARKERS = {
    # Embryonic lung mesenchyme, added 19 Dec on the first author's request:
    # does co-culture move iLM off a developmental programme? These genes are
    # NOT expected to be specific in an adult reference -- they are read on the
    # query rows, so the plot leaves them unmarked.
    "Embryonic lung mesenchyme": "TBX4 TBX5 FOXF1 WNT2 GLI1 PDGFRA",
    "Alveolar fibroblasts":      "NPNT INMT FGFR4 ITGA8 TCF21 RARRES2 CES1 FIBIN AOC3 LIMCH1",
    "Adventitial fibroblasts":   "MFAP5 SCARA5 IGFBP6 PTGIS ADH1B PI16 SFRP2 DCN FBLN1 PDGFRL",
    "Peribronchial fibroblasts": "CLU FGF18 WIF1 ASPN TGFBI HOXB6 ALDH2 BMPER NET1 DKK3",
    "Pericytes":                 "HIGD1B COX4I2 NOTCH3 RGS5 PDGFRB FAM162B PTN ADGRF5 CHN1 TESC",
    "Smooth muscle":             "TAGLN MYH11 MYL9 MYLK LMOD1 DES CNN1 ACTA2",
    "Fibrotic fibroblasts":      "CTHRC1 FN1 CTGF COL1A1 POSTN LGALS1 TNC COL3A1 COL1A2",
    "Inflammatory fibroblasts":  "CCL2 HAS2 CXCL2 CXCL12 PTGDS SFRP4",
}
QUERY_GROUPS = ["pLM_EPCAM_neg", "B2andpLM_EPCAM_neg", "C11andpLM_EPCAM_neg",
                "iLM_EPCAM_neg", "B2andiLM_EPCAM_neg", "C11andiLM_EPCAM_neg"]
# Tsukui populations in the marker list's order, so the reference rows read
# as a diagonal; Ductal has no marker set and goes last.
REF_ORDER = ["Alveolar", "Adventitial", "Peribronchial", "Pericyte", "VSM", "ASM",
             "Fibrotic", "Inflammatory", "Ductal"]


def marker_columns(A, genes):
    """Raw counts for the marker genes (cells x genes, dense) and full library sizes."""
    import scipy.sparse as sp
    var = pd.Index(A.var_names.astype(str))
    X = A.X[:, var.get_indexer(genes)]
    X = X.toarray() if sp.issparse(X) or hasattr(X, "toarray") else np.asarray(X)
    lib = None
    for c in ("nCount_raw", "nCount_RNA"):
        if c in A.obs.columns:
            lib = A.obs[c].to_numpy(float)
            break
    if lib is None:
        lib = np.asarray(A.X.sum(axis=1)).ravel().astype(float)
    if not np.allclose(X, np.round(X)):
        raise SystemExit("marker columns are not integer counts -- cannot thin")
    return X.astype(np.int64), lib


def summarise(X, lib, labels, order, depth, rng):
    p = np.minimum(1.0, depth / np.maximum(lib, 1))
    Xt = rng.binomial(X, p[:, None])
    norm = Xt / np.minimum(lib, depth)[:, None] * 1e4          # CP10K after thinning
    out = {}
    for g in order:
        m = labels == g
        out[g] = (int(m.sum()), (Xt[m] > 0).mean(0), norm[m].mean(0), np.log1p(norm[m]).mean(0))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--query-h5ad", help="query .h5ad (raw counts)")
    ap.add_argument("--query-export",
                    help="query as a counts.npz / features.tsv / metadata.csv export "
                         "(e.g. data/merged_ilm_ipf) instead of an .h5ad")
    ap.add_argument("--query-col", default="sample.annot")
    ap.add_argument("--groups", nargs="*", default=QUERY_GROUPS)
    ap.add_argument("--ref-h5ad")
    ap.add_argument("--ref-col", default="subtype")
    ap.add_argument("--depth", default="auto",
                    help="UMI per cell to thin to; 'auto' = lowest group median")
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    import anndata as ad
    rng = np.random.default_rng(a.seed)

    if bool(a.query_h5ad) == bool(a.query_export):
        raise SystemExit("give exactly one of --query-h5ad / --query-export")
    if a.query_export:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from pbmc_null_fidelity import load_export
        M, qgenes, qmeta = load_export(Path(a.query_export))
        Q = ad.AnnData(M.tocsr(), obs=qmeta.reset_index(drop=True))
        Q.var_names = pd.Index(qgenes).astype(str)
        Q.obs["nCount_RNA"] = np.asarray(M.sum(axis=1)).ravel()
        if a.query_col == "sample.annot":
            a.query_col = "population"
    else:
        Q = ad.read_h5ad(a.query_h5ad, backed="r")
    have = set(Q.var_names.astype(str))
    if a.ref_h5ad:
        R = ad.read_h5ad(a.ref_h5ad, backed="r")
        have &= set(R.var_names.astype(str))
    markers = {k: [g for g in v.split() if g in have] for k, v in MARKERS.items()}
    dropped = [g for v in MARKERS.values() for g in v.split() if g not in have]
    if dropped:
        print("not in every matrix, left out:", dropped)
    genes = [g for v in markers.values() for g in v]
    gene_group = {g: k for k, v in markers.items() for g in v}

    blocks = []
    qlab = Q.obs[a.query_col].astype(str).to_numpy()
    qX, qlib = marker_columns(Q, genes)
    keep = np.isin(qlab, a.groups)
    blocks.append(("query", qX[keep], qlib[keep], qlab[keep], [g for g in a.groups]))
    if a.ref_h5ad:
        rlab = R.obs[a.ref_col].astype(str).to_numpy()
        rX, rlib = marker_columns(R, genes)
        present = [g for g in REF_ORDER if g in set(rlab)] + sorted(set(rlab) - set(REF_ORDER))
        blocks.append(("reference", rX, rlib, rlab, present))

    meds = {f"{src}:{g}": np.median(lib[lab == g]) for src, _, lib, lab, order in blocks for g in order}
    depth = min(meds.values()) if a.depth == "auto" else float(a.depth)
    print("median UMI per group:", {k: int(v) for k, v in meds.items()})
    print(f"thinning every cell to {depth:,.0f} UMI")

    rows = []
    for src, X, lib, lab, order in blocks:
        for g, (n, det, avg, mlog) in summarise(X, lib, lab, order, depth, rng).items():
            for j, gene in enumerate(genes):
                rows.append({"source": src, "group": g, "n": n, "gene": gene,
                             "gene_group": gene_group[gene], "pct_exp": 100 * det[j],
                             "avg_exp": avg[j], "mean_log": mlog[j], "depth": depth})
    T = pd.DataFrame(rows)
    # Seurat DotPlot colour: log1p(avg_exp), z-scored across all groups per gene, clipped
    z = T.groupby("gene")["avg_exp"].transform(
        lambda s: (np.log1p(s) - np.log1p(s).mean()) / (np.log1p(s).std(ddof=1) or 1.0))
    T["avg_exp_scaled"] = z.clip(-2.5, 2.5)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    T.to_csv(a.out, index=False)
    print(f"wrote {a.out}: {T.group.nunique()} groups x {len(genes)} genes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
