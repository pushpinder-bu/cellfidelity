#!/usr/bin/env python3
"""Stage 2: build the blood reference from CELLxGENE Census.

Stage 1 (survey_blood_reference.py) answered what is there. On the
2025-11-08 Census, healthy primary blood carries 13.8M cells over 38
collections, and the CD4 compartment is supported far better than anything in
lung: naive CD4 by 21 independent collections, pooled CD4 by 31, against the
5 and 7 that AT1 and AT2 get from the HLCA. The seven-study plateau this
project measured is comfortably cleared, so for once the null is not the
limiting factor.

What this writes:

  ref_blood.h5ad   raw integer counts, obs carrying
                   `cell_type`           fine-grained, the Cell Ontology term
                   `cell_type_grouped`   same, but every CD4 term collapsed to
                                         one label, for the pooled run
                   `study`               collection_id -- the unit the null
                                         holds out. NOT dataset_id: two
                                         datasets from one paper share a lab,
                                         a protocol and often donors.
                   `donor_id`, `assay`, `dataset_id`

Two caps, both deliberate:

  --per-study-cap   cells kept per (cell_type, study). The reference's own
                    composition changes the score (traps 3 and 4), so a
                    cohort study with a million cells must not drown twenty
                    smaller ones. 800 matches the lung runs.
  --min-units       a cell type is only carried if this many studies have
                    >=100 of it. Types below that cannot supply a null, and a
                    type in the reference that cannot supply a null is still
                    useful -- it gives the off-target call somewhere to land --
                    so the floor is low on purpose and the null-capable set is
                    recorded separately in `reference_summary.csv`.

The reference must span many cell types or an off-target call is impossible
by construction: restrict it to CD4 and every cell's nearest neighbour is a
CD4 cell.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

if sys.version_info[:2] < (3, 10):
    raise SystemExit("needs python 3.10-3.12; submit scripts/run_blood_reference.qsub")

import numpy as np
import pandas as pd

CD4_TERMS = [
    "CD4-positive, alpha-beta T cell",
    "CD4-positive, alpha-beta memory T cell",
    "central memory CD4-positive, alpha-beta T cell",
    "effector memory CD4-positive, alpha-beta T cell",
    "naive thymus-derived CD4-positive, alpha-beta T cell",
    "CD4-positive, alpha-beta cytotoxic T cell",
    "activated CD4-positive, alpha-beta T cell",
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/ref_blood")
    ap.add_argument("--census-version", default="2025-11-08",
                    help="pinned, not 'stable': a reference that moves under the "
                         "runs scored against it makes them incomparable (trap 11)")
    ap.add_argument("--tissue", default="blood")
    ap.add_argument("--per-study-cap", type=int, default=800)
    ap.add_argument("--min-cells-per-study", type=int, default=100)
    ap.add_argument("--min-units", type=int, default=3)
    ap.add_argument("--assay-contains", default="10x",
                    help="substring an assay must contain, '' to keep every assay. "
                         "Chemistry is a batch axis and mixing it widens the null.")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    import cellxgene_census
    import anndata as ad

    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    flt = (f"tissue_general == '{a.tissue}' and is_primary_data == True "
           f"and disease == 'normal'")
    print(f"census  {a.census_version}\nfilter  {flt}", flush=True)

    with cellxgene_census.open_soma(census_version=a.census_version) as census:
        obs = cellxgene_census.get_obs(
            census, "homo_sapiens", value_filter=flt,
            column_names=["soma_joinid", "cell_type", "dataset_id", "donor_id", "assay"])
        ds = census["census_info"]["datasets"].read().concat().to_pandas()
        cols = [c for c in ("dataset_id", "collection_id") if c in ds.columns]
        obs = obs.merge(ds[cols].drop_duplicates("dataset_id"), on="dataset_id", how="left")
        obs["study"] = obs.get("collection_id", obs["dataset_id"]).fillna(obs["dataset_id"])
        print(f"  {len(obs):,} cells, {obs.study.nunique()} studies")

        if a.assay_contains:
            before = len(obs)
            obs = obs[obs.assay.astype(str).str.contains(a.assay_contains, case=False)]
            print(f"  assay filter '{a.assay_contains}': {before:,} -> {len(obs):,} cells, "
                  f"{obs.assay.nunique()} assays, {obs.study.nunique()} studies")

        per = obs.groupby(["cell_type", "study"], observed=True).size().rename("n").reset_index()
        ok = per[per.n >= a.min_cells_per_study]
        units = ok.groupby("cell_type", observed=True)["study"].nunique()
        keep_types = sorted(units[units >= a.min_units].index)
        print(f"  {len(keep_types)} cell types carried "
              f"(>= {a.min_units} studies with >= {a.min_cells_per_study} cells)")
        if not keep_types:
            raise SystemExit("no cell type clears the floor -- loosen --min-units")

        sel = obs[obs.cell_type.isin(keep_types)].merge(
            ok[["cell_type", "study"]], on=["cell_type", "study"], how="inner")
        # Cap per (type, study) so one cohort cannot set the reference's shape.
        idx = (sel.groupby(["cell_type", "study"], observed=True)["soma_joinid"]
                  .apply(lambda s: s.sample(min(len(s), a.per_study_cap),
                                            random_state=a.seed).tolist()))
        joinids = sorted(int(x) for lst in idx for x in lst)
        print(f"  fetching counts for {len(joinids):,} cells ...", flush=True)

        adata = cellxgene_census.get_anndata(
            census, organism="homo_sapiens", X_name="raw",
            obs_coords=joinids,
            obs_column_names=["soma_joinid", "cell_type", "dataset_id", "donor_id", "assay"],
            var_column_names=["feature_id", "feature_name"])

    m = obs.set_index("soma_joinid")["study"]
    adata.obs["study"] = adata.obs["soma_joinid"].map(m).astype(str)
    adata.obs["cell_type"] = adata.obs["cell_type"].astype(str)
    adata.obs["cell_type_grouped"] = np.where(
        adata.obs["cell_type"].isin(CD4_TERMS), "CD4 T pooled", adata.obs["cell_type"])
    if adata.var_names.duplicated().any() and "feature_name" in adata.var:
        adata.var_names = adata.var["feature_id"].astype(str)
    elif "feature_name" in adata.var:
        adata.var_names = adata.var["feature_name"].astype(str)
    adata.var_names_make_unique()

    X = adata.X
    frac = float(np.mean(np.abs(X.data - np.rint(X.data)) < 1e-8)) if hasattr(X, "data") else 1.0
    if frac < 0.999:
        raise SystemExit(f"X is not integer counts ({frac:.3f} integral) -- refusing to write")

    summ = (adata.obs.groupby("cell_type", observed=True)
            .agg(cells=("study", "size"), studies=("study", "nunique"),
                 donors=("donor_id", "nunique"), assays=("assay", "nunique"))
            .sort_values("studies", ascending=False))
    summ["null_capable"] = summ.studies >= 5
    summ.to_csv(out.with_name(out.name + "_summary.csv"))

    adata.write_h5ad(out.with_suffix(".h5ad"), compression="gzip")
    print(f"\nwrote {out.with_suffix('.h5ad')}  "
          f"({adata.n_obs:,} cells x {adata.n_vars:,} genes)")
    print(f"wrote {out.with_name(out.name + '_summary.csv')}")
    print(f"\n{summ.head(40).to_string()}")
    print(f"\n{int(summ.null_capable.sum())} of {len(summ)} types can carry a null "
          f"(>= 5 studies). Pooled CD4: "
          f"{int((adata.obs.cell_type_grouped == 'CD4 T pooled').sum()):,} cells, "
          f"{adata.obs.loc[adata.obs.cell_type_grouped == 'CD4 T pooled', 'study'].nunique()} studies.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
