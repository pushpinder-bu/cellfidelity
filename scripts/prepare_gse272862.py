"""Turn GSE272862's two CellRanger .h5 files into the export layout
``cellfidelity.io.load_engineered`` reads.

    python scripts/prepare_gse272862.py --dir data/GSE272862/raw \\
        --outdir data/gse272862_export

What the series is
------------------
Day-194 iAT2s from one patient line, SPC8, carrying *SFTPC* C121Y, and its
gene-corrected counterpart. Two libraries, one per genotype, CK+DCI+Y.

    GSM8413755  sample1  SPC8-ST-Corr  SFTPC tdTomato/WT     -> corrected
    GSM8413756  sample2  SPC8-ST-Mut   SFTPC C121Y/tdTomato  -> mutant

That mapping is copied from GEO's own sample records (series matrix, fetched
8 Dec 2026 by scripts/fetch_gse272862.sh), which name the file under each GSM.
It is written here rather than in a TSV the user fills in because, unlike
GSE193716, there is nothing to decide. **Nothing in the counts can confirm
it**: both lines carry the tdTomato reporter and no published ordering
separates them the way proliferation separates the GSE193716 arms. If GEO's
record is wrong, this is wrong.

What it is for, and what it is not for
--------------------------------------
It is a third iPSC-AT2 dataset from the same lab, for asking how far a
population's score moves with the company it is scored in
(scripts/run_company_matrix.sh).

It is NOT a second test of an isogenic contrast. One clone per genotype, one
10x channel per clone: genotype is perfectly confounded with the channel,
exactly as in GSE160801 (DESIGN.md, "genotype contrast not identified"). A
`corrected - mutant` number from this export reproduces as an estimator and
identifies nothing. Do not report it with an interval.

The labels match GSE160801's export on purpose -- `genotype` is `mutant` or
`corrected`, `timepoint` is `d194` -- so `merge_exports.py --labels
genotype+timepoint` names the populations the same way for both.

QC is the same as prepare_gse193716.py (>= 500 genes, <= 20% mitochondrial),
and for the same reason is reported per sample: a filter that bites one
library harder than the other is a difference the analyst put there.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

TIMEPOINT = "d194"
SAMPLES = [
    # gsm, file, genotype, line, GEO's genotype string
    ("GSM8413755", "GSM8413755_sample1_filtered_feature_bc_matrix.h5",
     "corrected", "SPC8-ST-Corr", "SFTPC tdTomato/WT"),
    ("GSM8413756", "GSM8413756_sample2_filtered_feature_bc_matrix.h5",
     "mutant", "SPC8-ST-Mut", "SFTPC C121Y/tdTomato"),
]


def main() -> int:
    ap = argparse.ArgumentParser(description="GSE272862 -> engineered export layout")
    ap.add_argument("--dir", required=True, help="directory holding the two .h5 files")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-genes", type=int, default=500)
    ap.add_argument("--max-mito", type=float, default=0.20)
    ap.add_argument("--min-cells-per-sample", type=int, default=100)
    args = ap.parse_args()

    src = Path(args.dir)
    # Fail before the imports and the reading, not after (trap 18).
    absent = [f for _, f, *_ in SAMPLES if not (src / f).exists()]
    if absent:
        raise SystemExit(f"not in {src}: {absent}. scripts/fetch_gse272862.sh "
                         "unpacks them into data/GSE272862/raw/.")

    import scanpy as sc
    import scipy.io as sio
    import scipy.sparse as sp

    mats, metas, qc_rows, gene_ref = [], [], [], None
    for gsm, fname, genotype, line, geo_genotype in SAMPLES:
        sample = f"SPC8_{genotype}_{TIMEPOINT}"
        a = sc.read_10x_h5(src / fname)
        a.var_names_make_unique()
        X = sp.csr_matrix(a.X)
        genes = np.asarray(a.var_names).astype(str)

        n_genes = np.asarray((X > 0).sum(axis=1)).ravel()
        total = np.asarray(X.sum(axis=1)).ravel()
        mito = np.array([g.upper().startswith("MT-") for g in genes])
        mito_frac = (np.asarray(X[:, mito].sum(axis=1)).ravel() /
                     np.maximum(total, 1.0)) if mito.any() else np.zeros(X.shape[0])
        lowgene = n_genes < args.min_genes
        highmito = mito_frac > args.max_mito
        keep = ~lowgene & ~highmito
        print(f"{sample:>22}  {X.shape[0]:>6,} -> {int(keep.sum()):>6,} "
              f"({keep.mean():5.1%} kept)   dropped: {int(lowgene.sum()):>5,} "
              f"low-gene, {int(highmito.sum()):>5,} high-mito, "
              f"{int((lowgene & highmito).sum()):>5,} both")
        qc_rows.append({"sample": sample, "gsm": gsm, "genotype": genotype,
                        "n_in": int(X.shape[0]), "n_kept": int(keep.sum()),
                        "frac_kept": float(keep.mean()),
                        "frac_lowgene": float(lowgene.mean()),
                        "frac_highmito": float(highmito.mean()),
                        "median_umi_prefilter": float(np.median(total))})
        if keep.sum() < args.min_cells_per_sample:
            raise SystemExit(
                f"{sample} keeps only {int(keep.sum())} cells. Either the QC is "
                "wrong for this library or the file is not what GEO says it is "
                "-- check before lowering the threshold.")
        if gene_ref is None:
            gene_ref = genes
        elif not np.array_equal(gene_ref, genes):
            raise SystemExit(
                f"{sample} has a different feature list from the first file "
                f"({len(genes):,} vs {len(gene_ref):,}). Do not intersect "
                "silently -- find out why they differ first.")

        mats.append(X[keep])
        metas.append(pd.DataFrame({
            "cell_id": [f"{sample}:{b}" for b in
                        np.asarray(a.obs_names).astype(str)[keep]],
            "genotype": genotype, "timepoint": TIMEPOINT, "line": line,
            "sample": sample, "gsm": gsm, "geo_genotype": geo_genotype,
            "n_genes": n_genes[keep], "n_umi": total[keep],
            "mito_frac": mito_frac[keep],
        }))

    M = sp.vstack(mats).tocsr()
    meta = pd.concat(metas, ignore_index=True)
    if not np.allclose(M.data, np.round(M.data)):
        raise SystemExit("the matrix is not integer counts. Depth-matching thins "
                         "counts binomially and is meaningless on anything else.")

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    sio.mmwrite(str(out / "counts.mtx"), M.T.tocoo())       # genes x cells
    (out / "features.tsv").write_text("\n".join(gene_ref) + "\n")
    (out / "barcodes.tsv").write_text("\n".join(meta["cell_id"]) + "\n")
    meta.to_csv(out / "metadata.csv", index=False)
    qc = pd.DataFrame(qc_rows)
    qc.to_csv(out / "qc_summary.csv", index=False)

    print(f"\n{M.shape[0]:,} cells x {M.shape[1]:,} genes -> {out}")
    print(meta.groupby(["genotype", "timepoint"]).size().to_string())
    spread = qc["frac_kept"].max() - qc["frac_kept"].min()
    if spread > 0.20:
        print(f"\n  WARNING: QC keeps {qc['frac_kept'].min():.0%} of one library "
              f"and {qc['frac_kept'].max():.0%} of the other. Re-run with "
              "--min-genes 0 --max-mito 1.0 into a second export and check any "
              "conclusion survives it.")

    dep = meta.groupby("genotype")[["n_umi", "n_genes"]].median()
    print("\nDepth by library -- read this before reading any fidelity number:")
    print(dep.to_string())
    print("\nThe canonical merged run is thinned to 4,140 UMI/cell, measured on "
          "the genes shared with the reference, which is fewer than the genes "
          "counted above. A library whose median here is not comfortably above "
          "that will set a LOWER common depth for every run it joins; "
          "run_company_matrix.sh reads the depth off the three-way run rather "
          "than assuming it.")

    # For information only. Neither of these can confirm the genotype mapping.
    gset = {g: i for i, g in enumerate(gene_ref)}
    for label, names in (("MKI67 or TOP2A", ("MKI67", "TOP2A")), ("SFTPC", ("SFTPC",))):
        idx = [gset[g] for g in names if g in gset]
        if idx:
            det = np.asarray((M[:, idx] > 0).sum(axis=1)).ravel() > 0
            frac = pd.Series(det).groupby(meta["genotype"].to_numpy()).mean()
            print(f"\ncells detecting {label}: " +
                  ", ".join(f"{k} {v:.1%}" for k, v in frac.items()))

    print("\nNext:  H5AD=<hlca core .h5ad> bash scripts/run_company_matrix.sh stage1")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
