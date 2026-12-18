#!/usr/bin/env python3
"""Does a nearest-population call survive removing generic gene classes?

Why this exists
---------------
Against the combined fetal + adult lung mesenchyme reference
(data/ref_lung_mes.h5ad) every iPSC-derived population -- iLM and the B2 iAT2
*epithelium* alike -- landed on one small fetal population, "fetal Myofibro 1",
while real fetal pLM did not land fetal at all. Myofibro 1 is defined by
contractile genes (ACTA2, TAGLN, ACTG2, MYH11) that iLM alone and epithelium
do not express, so the call cannot come from what makes it a myofibroblast.

Hypothesis: cells far from every reference population fall back on generic
signal. The fetal and adult halves differ mostly in mitochondrial, ribosomal
and translation genes (study chemistry), and Myofibro 1 carries a little more
residual generic signal than other fetal populations.

The test: assign every cell its nearest reference population with the full
gene set, then again with generic gene classes removed BEFORE gene selection.
The classes are fixed a priori from gene names -- never learned from these
cells -- so removing them cannot be tuned to move iPSC cells toward primary.

Reading, decided before running
-------------------------------
* Control first: held-out reference donors must keep landing on their own
  stage (fetal -> fetal, adult -> adult) in every condition. If removal breaks
  that, the condition is uninterpretable.
* The "full" condition must reproduce the sink (epithelium mostly on the
  watched label). If it does not, this script is not seeing the phenomenon
  and the comparison says nothing.
* Two ways a sink can form, and they read differently:
  (a) SHARED GENERIC SIGNAL -- epithelium leaves the watched label once the
      classes are removed. Hypothesis supported.
  (b) NEAREST-OF-NOTHING -- a cell matching no program still has to vote for
      somebody, and goes to whichever population sits closest to baseline.
      Then the watched share barely moves but `outside` RISES as the generic
      genes that were faking closeness are removed. The vote is meaningless
      for those cells; only the distance is.
  Watched share unchanged AND outside unchanged: neither -- the hypothesis
  is wrong and something lineage-specific ties them to the label.
  (A synthetic cell carrying only generic genes shows (b): watched share
  100 -> 70%, outside 8 -> 32%.)
* pLM landing fetal once classes are removed would say the fetal/adult split
  was chemistry; pLM still adult says it was not.

This is a single donor split, not the pipeline's 8-fold calibration, and uses
its own reference subsample. Compare conditions with each other, not with the
pipeline's numbers.

  python analysis/gene_class_check.py --h5ad data/ref_lung_mes.h5ad \
      --merged data/merged_ilm_ipf --out results/private/gene_class_check
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pbmc_null_fidelity import load_export, thin_to_depth   # noqa: E402

# ------------------------------------------------------ a-priori classes --
# Tirosh et al. 2016 S and G2/M lists (the Seurat cc.genes set), old symbols
# plus the renamed ones (MLF1IP=CENPU, FAM64A=PIMREG, HN1=JPT1).
CELL_CYCLE = set("""
MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 MLF1IP
CENPU HELLS RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2
RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B
BRIP1 E2F8
HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF
TACC3 FAM64A PIMREG SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1
KIF20B HJURP CDCA3 HN1 JPT1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2
CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3
CBX5 CENPA
""".split())

# Culture / handling state: glycolysis, hypoxia (HIF targets), metallothioneins,
# and the dissociation immediate-early / heat-shock set (van den Brink 2017).
STRESS = set("""
GAPDH PGK1 ENO1 LDHA TPI1 PGAM1 ALDOA PKM GPI PFKP HK2 SLC2A1
BNIP3 VEGFA ADM ANGPTL4 NDRG1 P4HA1 AK4 CA9 EGLN3 ERO1A ERO1L
FOS FOSB JUN JUNB JUND ATF3 EGR1 IER2 IER3 ZFP36 DUSP1 NR4A1 SOCS3
HSPA1A HSPA1B HSPA8 DNAJB1 HSP90AA1 HSPH1
""".split())

_RIBO = re.compile(r"^RP[SL]P?\d")
_HIST = re.compile(r"^(HIST\d|H1-\d|H2AC\d|H2BC\d|H3C\d|H4C\d|H1F|H2AF|H2AZ|H3F3|H3-3)")
_MTL = re.compile(r"^MT1[A-Z]?$|^MT2A$")


def gene_class(g: str) -> str | None:
    if g.startswith("MT-"):
        return "mito"
    if _RIBO.match(g) and not g.startswith("RPS6K"):
        return "ribo"
    if _HIST.match(g):
        return "histone"
    if g in CELL_CYCLE:
        return "cell_cycle"
    if g in STRESS or _MTL.match(g):
        return "stress"
    return None


CONDITIONS = {
    "full":                 set(),
    "minus_mito_ribo":      {"mito", "ribo"},
    "minus_generic":        {"mito", "ribo", "histone", "cell_cycle"},
    "minus_generic_stress": {"mito", "ribo", "histone", "cell_cycle", "stress"},
}


# -------------------------------------------------------------- embedding --
def _log_cp10k(X: sp.csr_matrix) -> sp.csr_matrix:
    X = X.tocsr().astype(np.float64)
    tot = np.asarray(X.sum(axis=1)).ravel()
    tot[tot == 0] = 1.0
    L = sp.diags(1e4 / tot) @ X
    L.data = np.log1p(L.data)
    return L.tocsr()


def fit_hvgpca(X: sp.csr_matrix, keep: np.ndarray, n_hvg: int = 2000, n_pcs: int = 30):
    """Same recipe as cellfidelity.embeddings.HVGPCA, sparse-friendly.

    Normalisation uses every gene (library size is not changed by which genes
    we *select*); `keep` only restricts which genes may become HVGs.
    """
    from sklearn.decomposition import PCA
    L = _log_cp10k(X)
    mu = np.asarray(L.mean(axis=0)).ravel()
    var = np.asarray(L.multiply(L).mean(axis=0)).ravel() - mu ** 2
    var[~keep] = -np.inf
    hvg = np.sort(np.argsort(var)[::-1][:min(n_hvg, int(keep.sum()))])
    S = L[:, hvg].toarray()
    centre, scale = S.mean(axis=0), S.std(axis=0)
    scale[scale == 0] = 1.0
    pca = PCA(n_components=min(n_pcs, *S.shape), random_state=0).fit((S - centre) / scale)

    def project(Y: sp.csr_matrix) -> np.ndarray:
        return pca.transform((_log_cp10k(Y)[:, hvg].toarray() - centre) / scale)
    return project, hvg


def nearest(train_emb, train_labels, Q, k: int = 15):
    """Plurality label of the k nearest training cells, and mean distance."""
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=min(k, len(train_emb))).fit(train_emb)
    d, idx = nn.kneighbors(Q)
    lab = np.asarray(train_labels)[idx]
    call = np.array([pd.Series(r).value_counts().index[0] for r in lab])
    return call, d.mean(axis=1)


def run_condition(Xtr, ytr, groups: dict, keep, k=15, q=0.99, null_key="__null__"):
    """Fit on training cells; call every group; outside = beyond the q-quantile
    of held-out reference distances (groups[null_key])."""
    project, hvg = fit_hvgpca(Xtr, keep)
    E = project(Xtr)
    out = {}
    for g, Xg in groups.items():
        call, dist = nearest(E, ytr, project(Xg), k)
        out[g] = (call, dist)
    thr = np.quantile(out[null_key][1], q)
    return out, thr, len(hvg)


# ------------------------------------------------------------------ main --
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--merged", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--label-col", default="label")
    ap.add_argument("--donor-col", default="donor")
    ap.add_argument("--watch", default="fetal Myofibro 1")
    ap.add_argument("--depth", type=int, default=2500)
    ap.add_argument("--max-per-label-donor", type=int, default=100)
    ap.add_argument("--max-per-pop", type=int, default=1500)
    ap.add_argument("--heldout-frac", type=float, default=0.25)
    ap.add_argument("--k", type=int, default=15)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    import anndata as ad
    rng = np.random.default_rng(a.seed)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    R = ad.read_h5ad(a.h5ad)
    lab = R.obs[a.label_col].astype(str).to_numpy()
    don = R.obs[a.donor_col].astype(str).to_numpy()
    stage = np.array([s.split(" ", 1)[0] for s in lab])
    M, genes, meta = load_export(Path(a.merged))
    shared = pd.Index(genes).intersection(pd.Index(R.var_names.astype(str)))
    Rx = sp.csr_matrix(R.X)[:, pd.Index(R.var_names.astype(str)).get_indexer(shared)].tocsr()
    Mq = M.tocsr()[:, pd.Index(genes).get_indexer(shared)].tocsr()
    del R, M
    print(f"{len(shared):,} shared genes; stages {dict(pd.Series(stage).value_counts())}")

    cls = pd.Series([gene_class(g) for g in shared], index=shared)
    print("a-priori classes found:", cls.value_counts().to_dict())
    cls.dropna().rename("class").to_csv(out / "gene_classes_removed.csv")

    # reference subsample: cap per (label, donor) so no donor dominates a label
    keep_rows = []
    for _, idx in pd.Series(np.arange(len(lab))).groupby([lab, don]):
        idx = idx.to_numpy()
        keep_rows.append(rng.choice(idx, min(len(idx), a.max_per_label_donor), replace=False))
    keep_rows = np.sort(np.concatenate(keep_rows))
    Rx, lab, don, stage = Rx[keep_rows], lab[keep_rows], don[keep_rows], stage[keep_rows]

    # donor split within each stage, so both stages have held-out donors
    held = set()
    for s in np.unique(stage):
        ds = np.unique(don[stage == s])
        n = max(1, int(round(a.heldout_frac * len(ds))))
        held |= set(rng.choice(ds, n, replace=False))
    is_held = np.isin(don, list(held))
    print(f"held-out donors: {sorted(held)}")

    Rx = thin_to_depth(Rx, a.depth, a.seed)
    Xtr, ytr = Rx[~is_held], lab[~is_held]
    groups = {"__null__": Rx[is_held]}
    for s in np.unique(stage):
        groups[f"heldout_{s}"] = Rx[is_held & (stage == s)]

    pops = meta["population"].astype(str).to_numpy()
    for p in sorted(np.unique(pops)):
        idx = np.flatnonzero(pops == p)
        if len(idx) > a.max_per_pop:
            idx = np.sort(rng.choice(idx, a.max_per_pop, replace=False))
        groups[p] = thin_to_depth(Mq[idx], a.depth, a.seed)
    print(f"train {Xtr.shape[0]:,} ref cells; "
          + ", ".join(f"{g} {X.shape[0]}" for g, X in groups.items() if g != "__null__"))

    rows = []
    for cname, drop in CONDITIONS.items():
        keep = ~cls.isin(drop).to_numpy()
        res, thr, nh = run_condition(Xtr, ytr, groups, keep, k=a.k)
        print(f"\n== {cname}: removed {int((~keep).sum())} genes, {nh} HVGs ==")
        for g, (call, dist) in res.items():
            if g == "__null__":
                continue
            st = np.array([c.split(" ", 1)[0] for c in call])
            outside = dist > thr
            vc = pd.Series(call).value_counts(normalize=True)
            rows.append({
                "condition": cname, "group": g, "n": len(call),
                "outside": 100 * outside.mean(),
                "inside_fetal": 100 * ((~outside) & (st == "fetal")).mean(),
                "inside_adult": 100 * ((~outside) & (st == "adult")).mean(),
                "nearest_fetal_any": 100 * (st == "fetal").mean(),
                "watch": 100 * (call == a.watch).mean(),
                "top_label": vc.index[0], "top_pct": 100 * vc.iloc[0],
            })
    T = pd.DataFrame(rows)
    T.to_csv(out / "gene_class_check.csv", index=False)

    pd.set_option("display.width", 200)
    for cname in CONDITIONS:
        print(f"\n--- {cname} ---")
        print(T[T.condition == cname].drop(columns="condition").round(1).to_string(index=False))
    for col, title in (("watch", f"% nearest = '{a.watch}' (ignoring distance)"),
                       ("nearest_fetal_any", "% nearest population fetal (ignoring distance)"),
                       ("outside", "% outside held-out range")):
        print(f"\n{title}")
        print(T.pivot(index="group", columns="condition", values=col)[list(CONDITIONS)]
              .round(1).to_string())
    print(f"\nwrote {out}/gene_class_check.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
