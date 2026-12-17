#!/usr/bin/env python3
"""Do the subtype labels still mean something on the matrix they sit on?

A barcode join can be 100% and still be wrong in ways a match rate cannot see.
For the Tsukui reference the raw-vs-corrected totals per cell correlated at
-0.01 to -0.32, which is what scrambled labels would look like -- and also what
a depth-normalised "corrected" matrix (every cell pulled to ~2,200) would look
like. This tells the two apart without needing to know which correction was
used: if the labels are on the right cells, each subtype's canonical markers
are highest in that subtype, on raw counts as on the original object. If the
labels were scrambled, the diagonal disappears.

Reads only the marker columns (backed), so it is cheap on any size of object.
Run it on the original object and on the rebuilt one; the patterns must match.

  check_labels_on_counts.py --h5ad data/ref_tsukui.h5ad --type-col subtype --total-col nCount_raw
  check_labels_on_counts.py --h5ad TsukuiHuman.h5ad    --type-col newid   --total-col nCount_RNA
"""
from __future__ import annotations
import argparse
import numpy as np, pandas as pd, scipy.sparse as sp

# Canonical markers, chosen for sharp separation rather than completeness --
# this is a coherence check, not marker discovery.
MARKERS = {
    "Pericyte":    ["RGS5", "HIGD1B", "KCNJ8", "NOTCH3"],
    # MYH11/CNN1/DES mark smooth muscle, vascular AND airway. On Tsukui's own
    # object (labels certainly right) this set peaks in ASM, so a check that
    # demanded VSM would fail a correct object. Either smooth-muscle label owns it.
    "Smooth muscle": ["MYH11", "CNN1", "DES"],
    "Fibrotic":    ["CTHRC1", "POSTN", "COMP"],
    "Adventitial": ["PI16", "SFRP2", "MFAP5", "SCARA5"],
    "Alveolar":    ["NPNT", "ITGA8", "FGFR4", "LIMCH1"],
}

OWNERS = {"Smooth muscle": {"VSM", "ASM"}}

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--type-col", default="subtype")
ap.add_argument("--total-col", default=None,
                help="per-cell total for CP10K; default = row sums of the marker genes' matrix")
a = ap.parse_args()
import anndata as ad

A = ad.read_h5ad(a.h5ad, backed="r")
genes = pd.Index(A.var_names.astype(str))
want = [g for gl in MARKERS.values() for g in gl if g in genes]
miss = [g for gl in MARKERS.values() for g in gl if g not in genes]
cols = np.sort(genes.get_indexer(want))
X = A.X[:, cols]
X = X.toarray() if sp.issparse(X) else np.asarray(X)
names = genes[cols]
tot = A.obs[a.total_col].to_numpy().astype(float) if a.total_col else None
if tot is None:
    raise SystemExit("--total-col is required (CP10K needs each cell's full total)")
L = np.log1p(X / np.maximum(tot, 1)[:, None] * 1e4)
df = pd.DataFrame(L, columns=names)
df["type"] = A.obs[a.type_col].astype(str).to_numpy()

score = pd.DataFrame({k: df[[g for g in gl if g in names]].mean(axis=1)
                      for k, gl in MARKERS.items()})
score["type"] = df["type"]
tab = score.groupby("type").mean()
print(f"{a.h5ad}: {A.n_obs:,} cells; markers missing from this object: {miss or 'none'}")
print("\nmean log-CP10K of each marker set (rows = labelled subtype)\n")
print(tab.round(2).to_string())

print("\nfor each marker set: which subtype is highest, and by how much over the next")
ok = 0
for k in MARKERS:
    if not (OWNERS.get(k, {k}) & set(tab.index)):
        continue
    col = tab[k].sort_values(ascending=False)
    top, nxt = col.index[0], col.index[1]
    hit = top in OWNERS.get(k, {k})
    ok += hit
    print(f"   {k:12s} -> highest in {top:13s} {'OK ' if hit else 'MISS'}  "
          f"({col.iloc[0]:.2f} vs {nxt} {col.iloc[1]:.2f})")
print(f"\n{ok}/{len(MARKERS)} marker sets peak in their own subtype")
print("VERDICT:", "labels are on the right cells" if ok == len(MARKERS)
      else "labels and expression disagree -- do not score against this object")
