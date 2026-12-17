#!/usr/bin/env python3
"""Look at what GEO actually gave us before building a reference from it.

Two questions decide the design:

1. GSE132771 -- do the deposited per-sample matrices join onto the annotated
   cells? `tsukui_labels.csv` (extracted from TsukuiHuman.h5ad) carries
   sample + 16-bp barcode for 37,934 labelled mesenchymal cells, all from the
   `_Lin` fractions. A join rate near 100% means the 9 subtypes can be put on
   raw counts. Anything well short of that means the h5ad was filtered or
   renamed in ways we cannot see, and the null would quietly change.

2. GSE147066 -- what does the 61-lung mesenchymal subset carry? If its
   metadata has donor and disease, it can supply a real leave-one-donor-out
   null. If it also has subtype labels, it can be the reference outright.

Reads only; writes nothing.

  python scripts/inspect_tsukui_geo.py \
      --root data/reference_data/tsukui --labels data/reference_data/tsukui/tsukui_labels.csv
"""
from __future__ import annotations
import argparse, gzip, re
from pathlib import Path
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--root", default="data/reference_data/tsukui")
ap.add_argument("--labels", default="data/reference_data/tsukui/tsukui_labels.csv")
a = ap.parse_args()
root = Path(a.root)
pd.set_option("display.width", 200)

# ------------------------------------------------------------ GSE147066 --
print("=" * 78, "\nGSE147066 -- 61-lung mesenchymal subset\n" + "=" * 78)
g2 = root / "GSE147066"
meta_f = next(iter(g2.glob("*Cell_MetaData*")), None)
trip_f = next(iter(g2.glob("*RawCounts_triples*")), None)
if meta_f is None:
    print("metadata file not found under", g2)
else:
    print(f"{meta_f.name}  ({meta_f.stat().st_size/1e6:.1f} MB)")
    m = pd.read_csv(meta_f, sep=None, engine="python", nrows=None)
    print(f"shape {m.shape}\ncolumns: {list(m.columns)}\n")
    print(m.head(3).to_string())
    for c in m.columns:
        n = m[c].nunique()
        if n <= 60:
            print(f"\n--- {c}  ({n} levels)")
            print(m[c].value_counts().head(40).to_string())
        else:
            print(f"\n--- {c}  ({n} levels, e.g. {list(m[c].astype(str).head(3))})")
if trip_f is not None:
    print(f"\n{trip_f.name}  ({trip_f.stat().st_size/1e6:.1f} MB) -- first lines:")
    with gzip.open(trip_f, "rt") as fh:
        for i, line in enumerate(fh):
            print("   ", line.rstrip()[:160])
            if i >= 5:
                break

# ------------------------------------------------------------ GSE132771 --
print("\n" + "=" * 78, "\nGSE132771 -- join test against the annotated cells\n" + "=" * 78)
g1 = root / "GSE132771"
lab = pd.read_csv(a.labels)
print(f"labelled cells: {len(lab):,} over {lab['sample'].nunique()} samples\n")
rows = []
for samp, L in lab.groupby("sample"):
    bc = list(g1.glob(f"GSM*_{samp}_barcodes.tsv.gz"))
    if not bc:
        rows.append({"sample": samp, "labelled": len(L), "geo_barcodes": 0,
                     "matched": 0, "match_rate": 0.0, "note": "no GEO file"})
        continue
    geo = pd.read_csv(bc[0], header=None)[0].astype(str)
    geo = set(geo.str.replace(r"-\d+$", "", regex=True))
    hit = L["barcode"].isin(geo)
    feat = list(g1.glob(f"GSM*_{samp}_genes.tsv.gz")) + list(g1.glob(f"GSM*_{samp}_features.tsv.gz"))
    rows.append({"sample": samp, "labelled": len(L), "geo_barcodes": len(geo),
                 "matched": int(hit.sum()), "match_rate": round(100 * hit.mean(), 2),
                 "note": feat[0].name.split("_", 1)[1] if feat else "no gene file"})
J = pd.DataFrame(rows)
print(J.to_string(index=False))
tot = J["matched"].sum() / J["labelled"].sum()
print(f"\noverall: {J['matched'].sum():,} / {J['labelled'].sum():,} labelled cells found "
      f"in the GEO matrices ({100*tot:.2f}%)")
print("VERDICT:", "join is clean -- build the reference on raw counts" if tot > 0.98
      else "join is NOT clean -- stop and look at the barcode formats above")
