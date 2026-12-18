#!/usr/bin/env python3
"""Panel B for the iLM / IPF reviewer figure: what the cells express.

Panel A places every cell on its closest adult population and says how close.
This panel shows the genes behind that, grouped by the question each answers:
is it lung mesenchyme, is it fetal, has it matured, did it switch on the
fibrotic programme, is the EPCAM-negative fraction clean. Here a dot plot is
the right tool: it supports calls the calibrated method already made, it does
not make them.

Every group is thinned to one depth first (trap 10): detection rates from a
40,000-UMI cell and a 2,500-UMI cell are not comparable.

Rows: two real reference populations from Tsukui (adult alveolar fibroblasts
from the healthy donors, fibrotic fibroblasts from the IPF donors), then every
population in the merged export, by population (not by call), so the rows
match panel A exactly.

Output, long format: group, gene, gene_group, n, detected (fraction of cells),
mean_log (mean log1p CP10K). Plus one pseudo-gene `_epithelial_like` per
group: fraction of cells detecting >=2 of six epithelial genes.

  python analysis/gene_panel.py --merged data/merged_ilm_ipf \
      --h5ad data/ref_tsukui.h5ad --out results/private/fidelity_ilm_ipf_alveolar/gene_panel.csv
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

PANEL = {
    # PDGFRA is absent from the merged gene space; COL3A1 and PDGFRB (the gene
    # GSE147066's mesenchyme was selected on) carry "mesenchymal" instead.
    "Lung mesenchyme":     ["COL1A2", "COL3A1", "PDGFRB", "TCF21", "FOXF1", "TBX4", "TBX5"],
    # Not "fetal": absent from cultured primary fetal pLM, partly present in
    # iPSC-derived epithelium (SOX11, HMGA2).
    "Early developmental": ["DLK1", "SOX11", "HMGA2"],
    # Split from "Adult maturation" once the balanced run called most iLM and
    # pLM Adventitial -- and the iAT2 epithelium too, so the call needs its
    # own genes before it can be quoted.
    "Alveolar fibroblast":    ["NPNT", "ITGA8", "CES1"],
    "Adventitial fibroblast": ["PI16", "SFRP2", "MFAP5", "SCARA5"],
    "Fibrotic programme":  ["CTHRC1", "ACTA2", "TAGLN", "POSTN"],
    "Epithelial":          ["EPCAM", "KRT19", "SFTPC"],
}
EPI6 = ["EPCAM", "CDH1", "KRT19", "NKX2-1", "SFTPC", "SFTPB"]


def summarise(X: sp.csr_matrix, genes: pd.Index, depth: int, seed: int) -> dict:
    """Thin to `depth`, then per panel gene: detection and mean log1p CP10K."""
    X = thin_to_depth(X, depth, seed).astype(np.float64)
    lib = np.asarray(X.sum(axis=1)).ravel()
    lib[lib == 0] = 1.0
    out = {}
    for grp, gs in PANEL.items():
        for g in gs:
            if g not in genes:
                continue
            v = np.asarray(X[:, genes.get_loc(g)].todense()).ravel()
            out[(grp, g)] = ((v > 0).mean(), np.log1p(v / lib * 1e4).mean())
    epi = [genes.get_loc(g) for g in EPI6 if g in genes]
    out[("QC", "_epithelial_like")] = (float(((X[:, epi] > 0).sum(axis=1).A.ravel() >= 2).mean()), np.nan)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--merged", required=True)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--type-col", default="subtype")
    ap.add_argument("--disease-col", default="disease")
    ap.add_argument("--depth", type=int, default=2500)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    import anndata as ad

    M, genes, meta = load_export(Path(a.merged))
    R = ad.read_h5ad(a.h5ad)
    shared = pd.Index(genes).intersection(pd.Index(R.var_names.astype(str)))
    want = [g for gs in PANEL.values() for g in gs] + EPI6
    missing = sorted(set(want) - set(shared))
    if missing:
        print(f"WARNING: not in both matrices, left out: {missing}")
    # keep every shared gene: thinning and CP10K need the whole library
    Rx = sp.csr_matrix(R.X)[:, pd.Index(R.var_names.astype(str)).get_indexer(shared)].tocsr()
    Mq = M.tocsr()[:, pd.Index(genes).get_indexer(shared)].tocsr()
    sub = R.obs[a.type_col].astype(str).to_numpy()
    dis = R.obs[a.disease_col].astype(str).to_numpy()

    groups = {
        "ref_adult_alveolar": Rx[(sub == "Alveolar") & (dis != "IPF")],
        "ref_adult_adventitial": Rx[(sub == "Adventitial") & (dis != "IPF")],
        "ref_ipf_fibrotic": Rx[(sub == "Fibrotic") & (dis == "IPF")],
    }
    pops = meta["population"].astype(str).to_numpy()
    for p in sorted(np.unique(pops)):
        groups[p] = Mq[pops == p]

    rows = []
    for name, X in groups.items():
        if X.shape[0] == 0:
            raise SystemExit(f"group {name!r} is empty -- check --type-col/--disease-col values")
        for (grp, g), (det, mean) in summarise(X, shared, a.depth, a.seed).items():
            rows.append({"group": name, "gene_group": grp, "gene": g, "n": X.shape[0],
                         "detected": det, "mean_log": mean})
    T = pd.DataFrame(rows)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    T.to_csv(a.out, index=False)
    pd.set_option("display.width", 200)
    print(T.pivot(index="gene", columns="group", values="detected").round(2).to_string())
    print(f"\nwrote {a.out} (depth {a.depth:,})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
