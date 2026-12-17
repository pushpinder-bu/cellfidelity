#!/usr/bin/env python3
"""What is the iCD4-to-primary gap made of?

`pbmc_null_fidelity.py` says the engineered cells sit 1.57x the primary-to-
primary distance, as one tight cluster rather than a mixture. That is a
distance, and a distance has no content. On GSE184143 the equivalent question
turned out to be the decisive one: the distance said "far", the gene list said
"the mature secretory program is missing and a fetal program is present",
which is an actionable statement about maturation rather than identity.

Two readouts, in that order:

* an UNBIASED ranking of the genes separating primary CD4 from each engineered
  arm. Run first and read first, because a curated panel only answers the
  question it was built to answer.
* CURATED panels, stated up front so they can be audited. The hypothesis worth
  testing explicitly is developmental arrest: the Census run sent iCD4 cells
  off-target to `double negative thymocyte`, `innate lymphoid cell` and
  `natural killer cell`, so thymocyte and innate markers are in the panel.

Detection rate is reported beside mean expression. In single cell a mean is
easily carried by a handful of high-expressing cells, and "what fraction of
cells have it at all" is usually the more honest number.

  pbmc_null_drivers.py --export data/exports/icd4 \
      --cells results/private/fidelity_icd4_v2ref2/composition_icd4_v2ref2_cells.csv \
      --out results/private/pbmc_null_icd4
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pbmc_null_fidelity import load_export, thin_to_depth   # noqa: E402

PANELS = {
    "T cell core":       "CD3D CD3E CD3G TRAC TRBC1 TRBC2 CD2 LCK ZAP70".split(),
    "CD4 lineage":       "CD4 CD40LG IL7R ITK THEMIS".split(),
    "CD8 lineage":       "CD8A CD8B".split(),
    "naive / recirc":    "CCR7 SELL TCF7 LEF1 KLF2 S1PR1 FOXP1".split(),
    "memory / effector": "IL2RB GZMA GZMK KLRG1 CCL5 PRF1 CD44".split(),
    "THYMOCYTE / devel": "RAG1 RAG2 PTCRA DNTT CD1A CD1B CD1E TDT MME NOTCH1 HES1".split(),
    "innate / NK-ILC":   "NCAM1 KLRD1 NKG7 GNLY KLRB1 IL2RG ID2 ZBTB16 RORC".split(),
    "proliferation":     "MKI67 TOP2A CCNB1 CDK1 PCNA".split(),
    "fetal / stemness":  "HMGA2 LIN28B SOX4 SOX11 CRABP2 MDK IGF2BP1 IGF2BP3".split(),
    "pluripotency":      "POU5F1 NANOG LIN28A DNMT3B SALL4".split(),
    "stress / culture":  "HSPA1A HSPA1B FOS JUN JUNB DDIT3 ATF3".split(),
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", required=True)
    ap.add_argument("--cells", required=True,
                    help="cells CSV from a Census run; used ONLY to pick the "
                         "CD4 subset of PBMC off the identity axis")
    ap.add_argument("--primary", default="PBMC_Tcell")
    ap.add_argument("--cd4-vote", type=float, default=0.5)
    ap.add_argument("--population-col", default="population")
    ap.add_argument("--min-detect", type=float, default=0.10,
                    help="a gene must be detected in this fraction of cells in "
                         "at least one population to enter the unbiased ranking")
    ap.add_argument("--top", type=int, default=30)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    M, genes, meta = load_export(Path(a.export))
    pop = meta[a.population_col].astype(str)

    # -- the same primary CD4 subset the scoring run used -------------------
    is_prim = pop.str.contains(a.primary, case=False, na=False)
    prim_rows = np.where(is_prim.to_numpy())[0]
    cc = pd.read_csv(a.cells)
    vote = cc.set_index("cell_id")["mean_target_vote"]
    bc = meta["cell_id"].astype(str)
    v = bc.iloc[prim_rows].map(vote)
    keep = (v >= a.cd4_vote).fillna(False).to_numpy()
    prim_rows = prim_rows[keep]
    print(f"primary CD4: {len(prim_rows):,} of {int(is_prim.sum()):,} PBMC cells")

    groups = {"primary_CD4": prim_rows}
    for p in sorted(pop[~is_prim].unique()):
        groups[p] = np.where((pop == p).to_numpy())[0]
    for g, idx in groups.items():
        print(f"   {g:18s} {len(idx):,}")

    # -- depth first, always (trap 10) --------------------------------------
    tot = np.asarray(M.sum(axis=1)).ravel()
    target = int(pd.Series(tot).groupby(pop.to_numpy()).median().min())
    print(f"\nthinning every cell to {target:,} counts")
    Mt = thin_to_depth(M, target, a.seed)

    # -- per-gene mean CP10K and detection rate -----------------------------
    stats = {}
    for g, idx in groups.items():
        S = Mt[idx].tocsr().astype(np.float64)
        libs = np.asarray(S.sum(axis=1)).ravel(); libs[libs == 0] = 1.0
        cp = sp.diags(1e4 / libs) @ S
        stats[f"{g}__mean"] = np.asarray(cp.mean(axis=0)).ravel()
        stats[f"{g}__detect"] = np.asarray((S > 0).mean(axis=0)).ravel()
    T = pd.DataFrame(stats, index=genes)
    T.index.name = "gene"

    eng = [g for g in groups if g != "primary_CD4"]
    T["eng_mean"] = T[[f"{g}__mean" for g in eng]].mean(axis=1)
    T["eng_detect"] = T[[f"{g}__detect" for g in eng]].mean(axis=1)
    T["log2fc_primary_over_eng"] = (np.log2(T["primary_CD4__mean"] + 1)
                                    - np.log2(T["eng_mean"] + 1))
    T["detect_diff"] = T["primary_CD4__detect"] - T["eng_detect"]
    T.to_csv(out / "drivers_all_genes.csv.gz")

    expressed = T[(T[[c for c in T.columns if c.endswith("__detect")]].max(axis=1)
                   >= a.min_detect)]
    print(f"genes passing the {a.min_detect:.0%} detection floor: {len(expressed):,}"
          f" of {len(T):,}")

    cols = ["primary_CD4__mean", "primary_CD4__detect"] + \
           [f"{g}__{k}" for g in eng for k in ("mean", "detect")]

    def show(title, frame):
        print(f"\n{title}")
        hdr = f"{'gene':14s} {'log2FC':>7s} {'primary':>9s} {'det':>5s}"
        for g in eng:
            hdr += f" {g[:11]:>11s} {'det':>5s}"
        print(hdr)
        for gene, r in frame.iterrows():
            line = (f"{gene:14s} {r['log2fc_primary_over_eng']:7.2f} "
                    f"{r['primary_CD4__mean']:9.1f} {r['primary_CD4__detect']:5.2f}")
            for g in eng:
                line += f" {r[f'{g}__mean']:11.1f} {r[f'{g}__detect']:5.2f}"
            print(line)

    show(f"TOP {a.top} HIGHER IN PRIMARY CD4  (what the engineered cells lack)",
         expressed.sort_values("log2fc_primary_over_eng", ascending=False).head(a.top)[
             cols + ["log2fc_primary_over_eng"]])
    show(f"TOP {a.top} HIGHER IN THE ENGINEERED CELLS  (what they carry instead)",
         expressed.sort_values("log2fc_primary_over_eng").head(a.top)[
             cols + ["log2fc_primary_over_eng"]])

    # -- curated panels, read AFTER the unbiased list -----------------------
    rows = []
    for panel, gl in PANELS.items():
        for gene in gl:
            if gene not in T.index:
                rows.append({"panel": panel, "gene": gene, "status": "ABSENT"})
                continue
            r = {"panel": panel, "gene": gene, "status": "ok",
                 "log2fc_primary_over_eng": float(T.loc[gene, "log2fc_primary_over_eng"])}
            for g in groups:
                r[f"{g}_mean"] = float(T.loc[gene, f"{g}__mean"])
                r[f"{g}_detect"] = float(T.loc[gene, f"{g}__detect"])
            rows.append(r)
    P = pd.DataFrame(rows)
    P.to_csv(out / "drivers_panels.csv", index=False)

    print("\n" + "=" * 78)
    print("CURATED PANELS -- detection rate per population (fraction of cells)")
    print("=" * 78)
    for panel in PANELS:
        s = P[(P.panel == panel) & (P.status == "ok")]
        if s.empty:
            continue
        print(f"\n{panel}")
        print(f"   {'gene':12s} {'primary':>8s}" +
              "".join(f" {g[:13]:>13s}" for g in eng))
        for _, r in s.iterrows():
            print(f"   {r.gene:12s} {r['primary_CD4_detect']:8.2f}" +
                  "".join(f" {r[f'{g}_detect']:13.2f}" for g in eng))
    miss = P[P.status == "ABSENT"].gene.tolist()
    if miss:
        print(f"\nabsent from the matrix: {', '.join(miss)}")
    print(f"\nwrote -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
