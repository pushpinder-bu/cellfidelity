#!/usr/bin/env python3
"""GSE147066 (gene, cell, count) triples -> the pipeline's engineered export.

GSE147066 is the mesenchymal subset of a 61-lung cohort, re-deposited by
Tsukui et al.: 6,607 cells, 58 subjects, IPF 5,463 / Control 1,144. It has no
subtype labels and too few cells per subject to build a null from, but it is
real in vivo IPF and control mesenchyme from ANOTHER lab and cohort -- so it is
scored as a query, as an independent positive control. If it lands inside the
range of the GSE132771 reference, the reference generalises across labs and a
low engineered score cannot be put down to batch.

  triples_to_export.py --triples .../GSE147066_RawCounts_triples.txt.gz \
      --meta .../GSE147066_Cell_MetaData.txt.gz --outdir data/exports/gse147066
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--triples", required=True)
ap.add_argument("--meta", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--prefix", default="GSE147066")
a = ap.parse_args()

t = pd.read_csv(a.triples, sep="\t", dtype={"row": "category", "col": "category"})
t.columns = ["gene", "cell", "n"]
if not np.all(t["n"].to_numpy() == np.round(t["n"].to_numpy())):
    raise SystemExit("non-integer counts in the triples file")
gi, cj = t["gene"].cat.codes.to_numpy(), t["cell"].cat.codes.to_numpy()
genes = pd.Index(t["gene"].cat.categories.astype(str))
cells = pd.Index(t["cell"].cat.categories.astype(str))
M = sp.csr_matrix((t["n"].to_numpy().astype(np.int32), (cj, gi)),
                  shape=(len(cells), len(genes)))

m = pd.read_csv(a.meta, sep=None, engine="python").set_index("cellBarcode")
missing = cells.difference(m.index)
if len(missing):
    raise SystemExit(f"{len(missing)} cells in the counts have no metadata")
m = m.reindex(cells)
meta = pd.DataFrame({
    "cell_id": cells,
    "population": a.prefix + "_" + m["disease.ident"].astype(str).to_numpy(),
    "subject": m["subject.ident"].astype(str).to_numpy(),
    "disease": m["disease.ident"].astype(str).to_numpy(),
    "nCount_RNA": np.asarray(M.sum(axis=1)).ravel(),
})
out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
sp.save_npz(out / "counts.npz", M, compressed=True)
(out / "features.tsv").write_text("\n".join(genes) + "\n")
(out / "barcodes.tsv").write_text("\n".join(cells) + "\n")
meta.to_csv(out / "metadata.csv", index=False)
print(f"wrote {out}: {M.shape[0]:,} cells x {M.shape[1]:,} genes")
print(meta.groupby("population").agg(cells=("cell_id", "size"),
                                     subjects=("subject", "nunique"),
                                     median_umi=("nCount_RNA", "median")).to_string())
