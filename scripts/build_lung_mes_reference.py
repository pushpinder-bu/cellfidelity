#!/usr/bin/env python3
"""One lung mesenchyme reference spanning fetal week 5 to adult and IPF.

Against Tsukui alone (adult only), 40-68% of iLM and 30-84% of pLM fell
outside the adult range, and on genes the iLM there were plainly immature lung
mesenchyme (DLK1 in ~80%, adult maturation genes absent). An adult-only
reference cannot tell "not adult yet" from "not lung-like". Adding He et al.
2022 fetal lung mesenchyme (weeks 5-22) lets each cell find its nearest real
population anywhere on that axis. "Outside the range" is measured against the
WHOLE reference (composition.py: held-out cells' distance to all reference
cells), so a fetal-like cell can now come back inside -- which is the test.

The risk built into this: fetal vs adult is also He lab vs Tsukui lab, so a
"fetal" call could partly mean "looks like the He dataset". The run carries
the controls that decide it: pLM are real fetal cells from a third source and
should land fetal; GSE147066 are real adult cells from a fourth and should
land adult.

Labels are tagged by stage ("fetal <new_celltype>", "adult <subtype>"), with a
broad column beside them. Donors are prefixed by source so the null stays
leave-one-donor-out across all of them. Note the fetal atlas has one donor per
stage before week 15, so holding out an early donor removes its stage -- the
combined null is wider than either alone, and the controls will show by how
much.

  build_lung_mes_reference.py --adult data/ref_tsukui.h5ad \
     --fetal reference_data/fetal_lung_he2022/ref_fetal.h5ad --out data/ref_lung_mes.h5ad
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--adult", default="data/ref_tsukui.h5ad")
ap.add_argument("--fetal", default="reference_data/fetal_lung_he2022/ref_fetal.h5ad")
ap.add_argument("--fetal-keep", default="Fibroblast,Myofibro & SMC",
                help="broad_celltype values counted as mesenchyme")
ap.add_argument("--out", default="data/ref_lung_mes.h5ad")
ap.add_argument("--min-shared", type=int, default=10000)
a = ap.parse_args()
import anndata as ad

A = ad.read_h5ad(a.adult)
F = ad.read_h5ad(a.fetal)
keep = [s.strip() for s in a.fetal_keep.split(",")]
F = F[F.obs["broad_celltype"].astype(str).isin(keep)].copy()
print(f"adult: {A.n_obs:,} cells   fetal mesenchyme ({', '.join(keep)}): {F.n_obs:,} cells")

ga, gf = pd.Index(A.var_names.astype(str)), pd.Index(F.var_names.astype(str))
for nm, g in (("adult", ga), ("fetal", gf)):
    d = int(g.duplicated().sum())
    if d: print(f"  {nm}: {d} duplicated gene names -- dropping them")
ga_u, gf_u = ga[~ga.duplicated(keep=False)], gf[~gf.duplicated(keep=False)]
shared = ga_u.intersection(gf_u)
print(f"genes: adult {len(ga):,}, fetal {len(gf):,}, shared {len(shared):,}  "
      f"(fetal e.g. {list(gf[:4])})")
if len(shared) < a.min_shared:
    raise SystemExit(f"only {len(shared):,} shared genes -- the two are probably keyed differently")

def X_of(D, genes):
    idx = pd.Index(D.var_names.astype(str)).get_indexer(genes)
    X = sp.csr_matrix(D.X)[:, idx].tocsr()
    if not np.all(X.data == np.round(X.data)):
        raise SystemExit("non-integer counts")
    return X.astype(np.int32)

Xa, Xf = X_of(A, shared), X_of(F, shared)
oa = pd.DataFrame({
    # .to_numpy() throughout: a Series here would be ALIGNED to the frame's
    # index, and the fetal frame's index is prefixed -- the first version
    # silently produced empty fetal labels and donors that way.
    "label": ("adult " + A.obs["subtype"].astype(str)).to_numpy(),
    "label_broad": ("adult " + A.obs["subtype"].astype(str)).to_numpy(),
    "stage_group": "adult", "age_weeks": np.nan,
    "donor": ("adult:" + A.obs["donor"].astype(str)).to_numpy(),
    "disease": A.obs["disease"].astype(str).to_numpy(), "source": "Tsukui2020_GSE132771",
}, index=A.obs_names.astype(str))
of = pd.DataFrame({
    "label": ("fetal " + F.obs["new_celltype"].astype(str)).to_numpy(),
    "label_broad": ("fetal " + F.obs["broad_celltype"].astype(str)).to_numpy(),
    "stage_group": "fetal", "age_weeks": F.obs["stage"].astype(float).to_numpy(),
    "donor": ("fetal:" + F.obs["donor"].astype(str)).to_numpy(),
    "disease": "fetal", "source": "He2022",
}, index="fetal:" + F.obs_names.astype(str))
obs = pd.concat([oa, of])
bad = obs[["label", "label_broad", "donor", "disease"]].isna().sum()
if bad.any():
    raise SystemExit(f"missing metadata after assembly -- refusing to write:\n{bad[bad > 0]}")
n_by = obs.groupby("stage_group")["label"].nunique()
print("labels per stage group:", n_by.to_dict())
for c in ("label", "label_broad", "stage_group", "donor", "disease", "source"):
    obs[c] = obs[c].astype("category")
X = sp.vstack([Xa, Xf]).tocsr()
obs["nCount_raw"] = np.asarray(X.sum(axis=1)).ravel()

R = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(shared.astype(str))))
Path(a.out).parent.mkdir(parents=True, exist_ok=True)
R.write_h5ad(a.out, compression="gzip")
print(f"\nwrote {a.out}: {R.n_obs:,} cells x {R.n_vars:,} genes, integer counts")
print("\nmedian UMI:", obs.groupby("source", observed=True)["nCount_raw"].median().round(0).to_dict())
t = obs.groupby(["stage_group", "label"], observed=True).agg(
    cells=("donor", "size"),
    donors=("donor", "nunique"),
    donors_ge100=("donor", lambda d: int((d.value_counts() >= 100).sum())),
    weeks=("age_weeks", lambda w: "" if w.isna().all() else f"{w.min():g}-{w.max():g}"))
print(t.to_string())
