#!/usr/bin/env python3
"""
Bulk fidelity, Tier 1 -- within-dataset null.

The question this answers
-------------------------
How far is each engineered sample from primary, measured in units of how far
two REAL primary samples of the same cell type are from each other?

The whole point is that a distance has no meaning on its own (trap 19).  The
yardstick here is built from the dataset itself: the primary-primary pairwise
distances.  No external reference, so no reference-density or cross-platform
problem.  The cost is that the null is small -- with k primary samples there
are only k*(k-1)/2 pairs -- so this reports a RATIO and a rank, never a
percentile with decimals.

Unit of observation is the SAMPLE.  Replicate independence is an open question
for this dataset (wells vs differentiations); nothing here can fix that, and
the within-arm distances are labelled 'replicate' rather than 'biological'
for that reason.

Usage:
  bulk_fidelity_tier1.py --counts X.csv.gz --groups groups.tsv --out DIR
"""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from itertools import combinations

# ---- curated modules -------------------------------------------------------
# Hand-picked, stated openly, so the sensitivity test is auditable.  A
# data-driven module on n=12 samples would be unstable and partly circular.
ECM_FIBRO = """COL1A1 COL1A2 COL3A1 COL5A1 COL5A2 COL6A1 COL6A2 COL6A3 COL4A1
COL4A2 DCN LUM POSTN FN1 THY1 PDGFRA PDGFRB ACTA2 TAGLN FBN1 ELN SPARC MMP2
MMP14 TIMP1 TIMP2 SERPINE1 FBLN1 FBLN2 MGP VCAN BGN FAP S100A4 TWIST1 PRRX1
SNAI2 CDH2 VIM""".split()

PANELS = {
    "AT2":          "SFTPC SFTPB SFTPA1 SFTPA2 SFTPD NAPSA LAMP3 ABCA3 SLC34A2 PGC CTSH".split(),
    "AT1":          "AGER PDPN CAV1 HOPX CLIC5 SPOCK2".split(),
    "airway/basal": "KRT5 TP63 SCGB1A1 SCGB3A2 FOXJ1 MUC5AC MUC5B KRT17".split(),
    "lung TF":      "NKX2-1 SOX2 SOX9 FOXA2 CEBPA ETV5".split(),
    "proliferation":"MKI67 TOP2A CCNB1 CDK1 PCNA".split(),
    "fibroblast":   "COL1A1 COL1A2 COL3A1 DCN LUM POSTN THY1 PDGFRA".split(),
    "pluripotency": "POU5F1 NANOG LIN28A DNMT3B SALL4".split(),
}


def log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    lib = counts.sum(axis=0)
    return np.log2(counts / lib * 1e6 + 1.0)


def gene_filter(counts: pd.DataFrame, min_cpm=1.0, min_samples=3) -> pd.Index:
    cpm = counts / counts.sum(axis=0) * 1e6
    keep = (cpm >= min_cpm).sum(axis=1) >= min_samples
    return counts.index[keep]


def dist_matrix(lcpm: pd.DataFrame, method: str) -> pd.DataFrame:
    if method == "spearman":
        rho, _ = spearmanr(lcpm.values)
        rho = np.atleast_2d(rho)
    elif method == "pearson":
        rho = np.corrcoef(lcpm.values.T)
    else:
        raise ValueError(method)
    d = 1.0 - rho
    np.fill_diagonal(d, 0.0)
    return pd.DataFrame(d, index=lcpm.columns, columns=lcpm.columns)


def pair_table(D: pd.DataFrame, grp: pd.Series) -> pd.DataFrame:
    rows = []
    for a, b in combinations(D.index, 2):
        rows.append({"a": a, "b": b, "ga": grp[a], "gb": grp[b],
                     "pair": " vs ".join(sorted([grp[a], grp[b]])),
                     "same_group": grp[a] == grp[b],
                     "d": float(D.loc[a, b])})
    return pd.DataFrame(rows)


def run_one(counts, grp, primary_groups, engineered_groups, method, tag, out: Path):
    keep = gene_filter(counts)
    lcpm = log_cpm(counts).loc[keep]
    D = dist_matrix(lcpm, method)
    P = pair_table(D, grp)
    P["tag"] = tag
    P["metric"] = method
    P["n_genes"] = len(keep)

    # --- the null: primary-primary pairs, split by level -------------------
    is_prim = P.ga.isin(primary_groups) & P.gb.isin(primary_groups)
    null_rep = P[is_prim & P.same_group]            # replicate-level
    null_bio = P[is_prim & ~P.same_group]           # between primary arms

    lines = [f"[{tag} / {method}] genes kept: {len(keep)}"]
    lines.append(f"  null, within a primary arm  (n={len(null_rep):2d}): "
                 f"median {null_rep.d.median():.4f}  range {null_rep.d.min():.4f}-{null_rep.d.max():.4f}")
    lines.append(f"  null, between primary arms  (n={len(null_bio):2d}): "
                 f"median {null_bio.d.median():.4f}  range {null_bio.d.min():.4f}-{null_bio.d.max():.4f}")

    # --- each engineered group vs each primary arm -------------------------
    res = []
    for eg in engineered_groups:
        for pg in primary_groups:
            sel = P[((P.ga == eg) & (P.gb == pg)) | ((P.ga == pg) & (P.gb == eg))]
            if sel.empty:
                continue
            med = sel.d.median()
            # how many primary-primary pairs are at least as far apart?
            n_ge_rep = int((null_rep.d >= med).sum())
            n_ge_bio = int((null_bio.d >= med).sum())
            res.append({
                "tag": tag, "metric": method, "engineered": eg, "primary": pg,
                "n_pairs": len(sel),
                "d_median": med, "d_min": sel.d.min(), "d_max": sel.d.max(),
                "null_rep_median": null_rep.d.median(),
                "null_bio_median": null_bio.d.median(),
                "ratio_vs_replicate": med / null_rep.d.median(),
                "ratio_vs_between_arm": med / null_bio.d.median(),
                "n_rep_pairs_ge": n_ge_rep, "n_rep_pairs": len(null_rep),
                "n_bio_pairs_ge": n_ge_bio, "n_bio_pairs": len(null_bio),
            })
    R = pd.DataFrame(res)
    for _, r in R.iterrows():
        lines.append(
            f"  {r.engineered:14s} -> {r.primary:16s}  d={r.d_median:.4f}  "
            f"{r.ratio_vs_replicate:6.2f}x replicate noise   "
            f"{r.ratio_vs_between_arm:5.2f}x the two primary arms   "
            f"[{r.n_bio_pairs_ge}/{r.n_bio_pairs} primary-primary pairs are further]")

    # engineered-engineered, for context
    for ea, eb in combinations(engineered_groups, 2):
        sel = P[((P.ga == ea) & (P.gb == eb)) | ((P.ga == eb) & (P.gb == ea))]
        if not sel.empty:
            lines.append(f"  (context) {ea} vs {eb}: median {sel.d.median():.4f}")
    for eg in engineered_groups:
        sel = P[(P.ga == eg) & (P.gb == eg)]
        if not sel.empty:
            lines.append(f"  (context) {eg} replicate spread: median {sel.d.median():.4f}")

    print("\n".join(lines)); print()
    return D, P, R, "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", required=True)
    ap.add_argument("--groups", required=True)
    ap.add_argument("--primary", required=True, help="comma-separated group names")
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(a.counts, index_col=0)
    counts = counts[~counts.index.duplicated(keep="first")]
    gmap = pd.read_csv(a.groups, sep="\t", index_col=0)["group"]
    counts = counts[gmap.index]          # order columns by the group table
    primary = a.primary.split(",")
    engineered = a.engineered.split(",")

    # --- depth check (trap 10) --------------------------------------------
    lib = counts.sum(axis=0)
    print("library sizes (millions):")
    for s in counts.columns:
        print(f"  {s:34s} {lib[s]/1e6:7.2f}   [{gmap[s]}]")
    print(f"  max/min = {lib.max()/lib.min():.2f}x\n")

    allD, allP, allR, report = {}, [], [], []
    for method in ("spearman", "pearson"):
        for tag, mat in (("all genes", counts),
                         ("ECM removed", counts.drop(index=[g for g in ECM_FIBRO
                                                            if g in counts.index]))):
            D, P, R, txt = run_one(mat, gmap, primary, engineered, method, tag, out)
            allD[f"{tag}|{method}"] = D
            allP.append(P); allR.append(R); report.append(txt)

    pd.concat(allP).to_csv(out / "pairwise_distances.csv", index=False)
    pd.concat(allR).to_csv(out / "fidelity_ratios.csv", index=False)
    allD["all genes|spearman"].to_csv(out / "distance_matrix_spearman.csv")

    # --- marker panel ------------------------------------------------------
    cpm = counts / counts.sum(axis=0) * 1e6
    rows = []
    for panel, genes in PANELS.items():
        for g in genes:
            if g not in cpm.index:
                rows.append({"panel": panel, "gene": g, "status": "ABSENT"})
                continue
            r = {"panel": panel, "gene": g, "status": "ok"}
            for grp_name in gmap.unique():
                r[grp_name] = float(cpm.loc[g, gmap[gmap == grp_name].index].mean())
            rows.append(r)
    M = pd.DataFrame(rows)
    M.to_csv(out / "marker_panel_cpm.csv", index=False)
    missing = M[M.status == "ABSENT"].gene.tolist()
    if missing:
        print("genes absent from the matrix:", ", ".join(missing))

    (out / "report.txt").write_text("\n\n".join(report))
    print(f"\nwrote -> {out}")


if __name__ == "__main__":
    main()
