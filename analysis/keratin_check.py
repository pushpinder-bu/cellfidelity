#!/usr/bin/env python3
"""Are the KRT8/KRT18+ cells in the iLM fractions epithelium, mesothelium, or
mesenchyme that expresses simple keratins?

32-49% of iLM in the EPCAM-negative fractions carry KRT8/KRT18 (adult lung
mesenchyme: 1%). Two readings mean different things for the iLM numbers:
epithelial cells that slipped through the EPCAM-negative split should not be
scored as iLM at all; a mesothelial-like subset is real iLM biology. Detection
rates in the whole population cannot tell them apart -- what matters is what
the keratin-positive cells THEMSELVES co-express. Asked per cell, within each
population, against the keratin-negative cells of the same population.

The B2 iAT2 EPCAM-positive fraction is real epithelium and is the benchmark
for what "epithelial" looks like in this capture.

  python analysis/keratin_check.py --merged data/merged_ilm_ipf --out results/private/fidelity_ilm_ipf_alveolar
"""
from __future__ import annotations
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pbmc_null_fidelity import load_export   # noqa: E402

EPI = ["EPCAM", "CDH1", "KRT19", "NKX2-1", "SFTPC", "SFTPB"]
MESO = ["MSLN", "UPK3B", "WT1", "CALB2"]
MES = ["COL1A1", "COL3A1", "PDGFRA", "VIM", "DLK1", "FOXF1"]

ap = argparse.ArgumentParser()
ap.add_argument("--merged", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--population-col", default="population")
a = ap.parse_args()

M, genes, meta = load_export(Path(a.merged))
M = M.tocsc()
gi = {g: i for i, g in enumerate(genes)}
def det(g, rows):
    if g not in gi: return np.nan
    return float((M[rows, gi[g]].toarray().ravel() > 0).mean()) if len(rows) else np.nan
def pos(g):
    return (M[:, gi[g]].toarray().ravel() > 0) if g in gi else np.zeros(M.shape[0], bool)

krt = pos("KRT8") | pos("KRT18")
n_epi = sum(pos(g).astype(int) for g in EPI if g in gi)
n_meso = sum(pos(g).astype(int) for g in MESO if g in gi)
umi = np.asarray(M.tocsr().sum(axis=1)).ravel()
pop = meta[a.population_col].astype(str).to_numpy()
missing = [g for g in EPI + MESO + MES + ["KRT8", "KRT18"] if g not in gi]
print("genes absent from the merged export:", missing or "none", "\n")

rows = []
for p in sorted(set(pop)):
    if not p.startswith("coculture_"):
        continue
    idx = np.where(pop == p)[0]
    k, nk = idx[krt[idx]], idx[~krt[idx]]
    r = {"population": p.replace("coculture_", ""), "n": len(idx),
         "pct_KRT8or18": 100 * len(k) / len(idx),
         "medUMI_KRTpos": np.median(umi[k]) if len(k) else np.nan,
         "medUMI_KRTneg": np.median(umi[nk]) if len(nk) else np.nan,
         "KRTpos_epithelial_like_pct": 100 * float((n_epi[k] >= 2).mean()) if len(k) else np.nan,
         "KRTpos_mesothelial_like_pct": 100 * float((n_meso[k] >= 2).mean()) if len(k) else np.nan,
         "KRTneg_epithelial_like_pct": 100 * float((n_epi[nk] >= 2).mean()) if len(nk) else np.nan}
    for g in EPI + MESO + MES:
        r[f"{g}|KRT+"] = det(g, k); r[f"{g}|KRT-"] = det(g, nk)
    rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(Path(a.out) / "keratin_check.csv", index=False)
pd.set_option("display.width", 220)
print("keratin-positive cells: are they epithelial-like (>=2 of %s) or mesothelial-like (>=2 of %s)?\n"
      % ("/".join(EPI), "/".join(MESO)))
print(R[["population", "n", "pct_KRT8or18", "medUMI_KRTpos", "medUMI_KRTneg",
         "KRTpos_epithelial_like_pct", "KRTpos_mesothelial_like_pct",
         "KRTneg_epithelial_like_pct"]].round(1).to_string(index=False))
for block, gl in (("EPITHELIAL", EPI), ("MESOTHELIAL", MESO), ("MESENCHYMAL / FETAL", MES)):
    print(f"\n{block} markers -- detection in KRT+ | KRT- cells")
    print(f"   {'population':22s}" + "".join(f"{g:>14s}" for g in gl))
    for _, r in R.iterrows():
        print(f"   {r.population:22s}" + "".join(
            f"   {r[g+'|KRT+']:.2f}|{r[g+'|KRT-']:.2f}  " if not np.isnan(r[g+'|KRT+']) else f"{'absent':>14s}" for g in gl))
print("\nREAD: B2_EPCAM_pos is real epithelium -- its KRT+ cells set what 'epithelial-like' looks like here.")
