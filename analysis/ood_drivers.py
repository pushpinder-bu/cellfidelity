#!/usr/bin/env python3
"""What are the cells that fall outside the adult reference's range?

Being out-of-distribution is a statement about distance, not lineage: further
from every reference cell than 99% of real held-out cells are. In the iLM/IPF
run these cells still had mesenchymal nearest neighbours, and sat just past
the cut-off (median distance percentile 0.005-0.017). So the question is not
"are they mesenchyme" but "what state are they in that adult lung lacks".

The comparison that avoids batch: inside one lineage (iLM, or pLM), cells
OUTSIDE the range against cells INSIDE it -- same capture, same handling.
Real adult cells from the reference are printed alongside for context only.

Unbiased ranking first, then a curated panel separating the two obvious
explanations: developmental stage (fetal program, proliferation) and culture
state (myofibroblast/activation, stress), against adult fibroblast maturity
genes.

  python analysis/ood_drivers.py --merged data/merged_ilm_ipf \
     --cells results/private/fidelity_ilm_ipf_alveolar/composition_ilm_ipf_alveolar_cells.csv \
     --h5ad data/ref_tsukui.h5ad --out results/private/fidelity_ilm_ipf_alveolar
"""
from __future__ import annotations
import argparse, re, sys
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pbmc_null_fidelity import load_export, thin_to_depth   # noqa: E402

PANEL = {
    "mesenchyme core":        "COL1A1 COL1A2 COL3A1 PDGFRA PDGFRB VIM TCF21 FOXF1 TBX4 TBX5".split(),
    "adult fibroblast":       "NPNT ITGA8 SCN7A CES1 APOD PI16 SFRP2 GPX3".split(),
    "fetal / developmental":  "DLK1 IGF2 H19 MEST PEG10 HMGA2 LIN28B SOX11 CRABP1".split(),
    "proliferation":          "MKI67 TOP2A CENPF".split(),
    "myofibroblast / activ.": "ACTA2 TAGLN CTHRC1 POSTN TNC COL11A1".split(),
    "stress":                 "FOS JUN ATF3 HSPA1A".split(),
    "hypoxia / HIF":          "VEGFA ADM ANGPTL4 AK4 BNIP3 PGK1 SLC2A1 NDRG1".split(),
    "epithelial":             "EPCAM CDH1 KRT8 KRT18 KRT19 SFTPC".split(),
    "mesothelial":            "MSLN UPK3B WT1 CALB2".split(),
}


def stats(X: sp.csr_matrix):
    lib = np.asarray(X.sum(axis=1)).ravel(); lib[lib == 0] = 1
    cp = sp.diags(1e4 / lib) @ X.astype(np.float64)
    return np.asarray(cp.mean(axis=0)).ravel(), np.asarray((X > 0).mean(axis=0)).ravel()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--merged", required=True)
    ap.add_argument("--cells", required=True)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--type-col", default="subtype")
    ap.add_argument("--out", required=True)
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--by-population", action="store_true",
                    help="inside vs outside WITHIN each culture condition, not pooled per "
                         "lineage -- pooling confounds 'outside the range' with 'co-cultured' "
                         "(pLM outside cells come mostly from the co-cultures)")
    ap.add_argument("--min-cells", type=int, default=30)
    a = ap.parse_args()
    import anndata as ad

    M, genes, meta = load_export(Path(a.merged))
    cc = pd.read_csv(a.cells, usecols=["cell_id", "population", "consensus"])
    cc = cc[~cc.cell_id.str.startswith("primary_ref:")].copy()
    row = pd.Series(np.arange(len(meta)), index=meta["cell_id"].astype(str).to_numpy())
    cc["row"] = cc["cell_id"].map(row)
    if cc["row"].isna().any():
        ex = cc.loc[cc.row.isna(), "cell_id"].head(3).tolist()
        raise SystemExit(f"{int(cc.row.isna().sum())} cells not in the merged export, e.g. {ex}")
    cc["row"] = cc["row"].astype(int)
    cc["pop"] = cc["population"].str.replace(r"_all$", "", regex=True)
    cc["lineage"] = np.select([cc["pop"].str.contains("iLM"), cc["pop"].str.contains("pLM")],
                              ["iLM", "pLM"], default="")
    cc["state"] = np.where(cc["consensus"] == "ood", "outside", "inside")
    q = cc[cc["lineage"] != ""]
    print(q.groupby(["lineage", "state"]).size().unstack().to_string(), "\n")

    # reference, on the merged gene space
    R = ad.read_h5ad(a.h5ad)
    shared = pd.Index(genes).intersection(pd.Index(R.var_names.astype(str)))
    gi = pd.Index(genes).get_indexer(shared)
    ri = pd.Index(R.var_names.astype(str)).get_indexer(shared)
    Rx = sp.csr_matrix(R.X)[:, ri].tocsr()
    rtype = R.obs[a.type_col].astype(str).to_numpy()

    if a.by_population:
        groups = {}
        for (p, s), g in q.groupby(["pop", "state"]):
            if len(g) >= a.min_cells:
                groups[f"{p}|{s}"] = g["row"].to_numpy()
            else:
                print(f"   skipping {p}|{s}: {len(g)} cells < {a.min_cells}")
    else:
        groups = {f"{l}_{s}": q.loc[(q.lineage == l) & (q.state == s), "row"].to_numpy()
                  for l in ("iLM", "pLM") for s in ("inside", "outside")}
    Mq = M.tocsr()[:, gi].tocsr()
    tots = {g: np.median(np.asarray(Mq[idx].sum(axis=1)).ravel()) for g, idx in groups.items()}
    rtot = np.median(np.asarray(Rx.sum(axis=1)).ravel())
    target = int(min(list(tots.values()) + [rtot]))
    print("median UMI:", {k: int(v) for k, v in tots.items()}, "| adult ref", int(rtot))
    print(f"thinning everything to {target:,}\n")

    S = {}
    for g, idx in groups.items():
        S[g] = stats(thin_to_depth(Mq[idx], target, a.seed))
    Rt = thin_to_depth(Rx, target, a.seed)
    S["adult_Alveolar"] = stats(Rt[rtype == "Alveolar"])
    S["adult_all"] = stats(Rt)

    T = pd.DataFrame({f"{g}__{k}": v for g, (m, d) in S.items()
                      for k, v in (("mean", m), ("det", d))}, index=shared)
    if a.by_population:
        T.to_csv(Path(a.out) / "ood_drivers_by_population_all_genes.csv.gz")
        rows = []
        for panel, gl in PANEL.items():
            gl = [x for x in gl if x in T.index]
            print(f"\n=== {panel} -- detection rate, rows = condition|state")
            print(f"   {'group':34s}" + "".join(f"{x:>8s}" for x in gl))
            for gname in S:
                v = [T.at[x, f"{gname}__det"] for x in gl]
                print(f"   {gname:34s}" + "".join(f"{y:8.2f}" for y in v))
                rows += [{"panel": panel, "group": gname, "gene": x, "det": y} for x, y in zip(gl, v)]
        pd.DataFrame(rows).to_csv(Path(a.out) / "ood_drivers_by_population_panel.csv", index=False)
        print(f"\nwrote ood_drivers_by_population_*.csv -> {a.out}")
        return 0
    T.to_csv(Path(a.out) / "ood_drivers_all_genes.csv.gz")

    for lin in ("iLM", "pLM"):
        o, i = f"{lin}_outside", f"{lin}_inside"
        fc = np.log2(T[f"{o}__mean"] + 0.1) - np.log2(T[f"{i}__mean"] + 0.1)
        keep = (T[[f"{o}__det", f"{i}__det"]].max(axis=1) >= 0.10)
        f = fc[keep]
        for title, idx in (("HIGHER OUTSIDE the adult range", f.sort_values(ascending=False).head(a.top).index),
                           ("HIGHER INSIDE  the adult range", f.sort_values().head(a.top).index)):
            print(f"=== {lin}: top {a.top} {title}   (detection: outside / inside / adult alveolar / adult all)")
            for gname in idx:
                print(f"   {gname:12s} log2FC {fc[gname]:+6.2f}   "
                      f"{T.at[gname, o+'__det']:.2f} / {T.at[gname, i+'__det']:.2f} / "
                      f"{T.at[gname, 'adult_Alveolar__det']:.2f} / {T.at[gname, 'adult_all__det']:.2f}")
            print()

    cols = ["iLM_inside", "iLM_outside", "pLM_inside", "pLM_outside", "adult_Alveolar", "adult_all"]
    print("=== CURATED PANEL -- detection rate (fraction of cells)")
    print(f"   {'gene':9s}" + "".join(f"{c:>15s}" for c in cols))
    rows = []
    for panel, gl in PANEL.items():
        print(f" {panel}")
        for gname in gl:
            if gname not in T.index:
                print(f"   {gname:9s}   (absent)"); continue
            v = [T.at[gname, f"{c}__det"] for c in cols]
            print(f"   {gname:9s}" + "".join(f"{x:15.2f}" for x in v))
            rows.append({"panel": panel, "gene": gname, **dict(zip(cols, v))})
    pd.DataFrame(rows).to_csv(Path(a.out) / "ood_drivers_panel.csv", index=False)
    print(f"\nwrote ood_drivers_all_genes.csv.gz, ood_drivers_panel.csv -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
