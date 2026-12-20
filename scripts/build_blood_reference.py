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

# Cell Ontology strings pooled into the "CD4 T pooled" target.
#
# The regulatory entries are here because of a measured failure, not a hunch.
# Tregs ARE CD4+, but their ontology strings contain no "CD4" substring, so
# the original list missed them and they competed with the target for the
# control's own cells: the held-out control recovered only 81% of its label,
# its single largest off-target destination was "naive regulatory T cell",
# and the resulting gate was so wide it admitted populations that were 99.6%
# out-of-distribution. Diagnosed 17 Dec 2026
# (claude/gate-degenerates-when-control-is-loose.md), fixed here 20 Dec.
CD4_TERMS = [
    "CD4-positive, alpha-beta T cell",
    "CD4-positive, alpha-beta memory T cell",
    "central memory CD4-positive, alpha-beta T cell",
    "effector memory CD4-positive, alpha-beta T cell",
    "naive thymus-derived CD4-positive, alpha-beta T cell",
    "CD4-positive, alpha-beta cytotoxic T cell",
    "activated CD4-positive, alpha-beta T cell",
    "regulatory T cell",
    "memory regulatory T cell",
    "naive regulatory T cell",
    "CD4-positive, CD25-positive, alpha-beta regulatory T cell",
]


def report_label_match(labels, terms):
    """Say which target terms matched nothing, and what was left behind.

    The failure this guards against is silent: a term that matches no cell
    costs nothing at build time and quietly removes a population from the
    target. Printing the unmatched terms, and any remaining label that looks
    like it belongs, would have caught the Treg problem on the first build.
    """
    import numpy as np
    present = set(map(str, np.unique(labels)))
    unmatched = [t for t in terms if t not in present]
    if unmatched:
        print(f"  WARNING: {len(unmatched)} target term(s) matched no cell "
              f"and did nothing: {unmatched}")
    left = sorted(l for l in present - set(terms)
                  if ("CD4" in l) or ("regulatory T" in l))
    if left:
        print("  labels NOT pooled into the target that look as though they "
              f"might belong -- check each one: {left}")
    print(f"  pooled {len(terms) - len(unmatched)} of {len(terms)} target terms")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/ref_blood")
    ap.add_argument("--census-version", default="2025-11-08",
                    help="pinned, not 'stable': a reference that moves under the "
                         "runs scored against it makes them incomparable (trap 11)")
    ap.add_argument("--tissue", default="blood")
    ap.add_argument("--per-study-cap", type=int, default=400,
                    help="cells per (cell_type, study). 400 x 21 studies is 8,400 "
                         "naive CD4 cells, against the 5,600 AT2 gets from the HLCA, "
                         "so the null is not short-changed by halving this.")
    ap.add_argument("--per-type-cap", type=int, default=2500,
                    help="total cells per cell type, subsampled evenly across that "
                         "type's studies so study spread survives the cut")
    ap.add_argument("--max-cells", type=int, default=200_000,
                    help="refuse to fetch more than this. The lung reference is "
                         "19,821 cells; a reference 16x larger slows every fold of "
                         "every run scored against it.")
    ap.add_argument("--min-cells-per-study", type=int, default=100)
    ap.add_argument("--min-units", type=int, default=3)
    ap.add_argument("--assay-contains", default="10x",
                    help="substring an assay must contain, '' to keep every assay. "
                         "Chemistry is a batch axis and mixing it widens the null.")
    ap.add_argument("--assay-exact", default="",
                    help="keep ONE chemistry, named exactly. 34 studies over 8 "
                         "chemistries maximises batch variance, and the HVGs then "
                         "encode study rather than biology, so anything from "
                         "outside those studies lands far away. Prints the "
                         "available names if the one given is not found.")
    ap.add_argument("--max-studies", type=int, default=0,
                    help="keep only the N studies carrying the most target cells "
                         "(0 = all). This project's own result is that reference "
                         "studies stop paying at about 7; past that they only add "
                         "batch. 34 was over-building.")
    ap.add_argument("--target-type", default="naive thymus-derived CD4-positive, alpha-beta T cell",
                    help="which type --max-studies ranks studies by")
    ap.add_argument("--exclude-types", nargs="*", default=["unknown"],
                    help="cell types to drop from the reference. 'unknown' is not a "
                         "biological category: a cell with no good match anywhere "
                         "would be assigned to it instead of being called OOD, and "
                         "the no-match fraction is one of this method's readouts.")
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

        if a.exclude_types:
            drop = {t.strip().lower() for t in a.exclude_types}
            before = len(obs)
            obs = obs[~obs.cell_type.astype(str).str.lower().isin(drop)]
            print(f"  excluded {sorted(drop)}: {before:,} -> {len(obs):,} cells")

        if a.assay_exact:
            have = sorted(obs.assay.astype(str).unique())
            if a.assay_exact not in have:
                raise SystemExit("--assay-exact %r not present. Available:\n  %s"
                                 % (a.assay_exact, "\n  ".join(have)))
            before = len(obs)
            obs = obs[obs.assay.astype(str) == a.assay_exact]
            print(f"  one chemistry {a.assay_exact!r}: {before:,} -> {len(obs):,} "
                  f"cells, {obs.study.nunique()} studies")

        if a.max_studies > 0:
            tgt = obs[obs.cell_type.astype(str) == a.target_type]
            rank = tgt.groupby("study", observed=True).size().sort_values(ascending=False)
            keep_studies = list(rank.head(a.max_studies).index)
            print(f"  keeping the {len(keep_studies)} studies richest in "
                  f"{a.target_type!r}: {rank.head(a.max_studies).tolist()} target cells each")
            obs = obs[obs.study.isin(keep_studies)]
            print(f"  -> {len(obs):,} cells, {obs.study.nunique()} studies, "
                  f"{obs.cell_type.nunique()} types")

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
        # Cap per (type, study) so one cohort cannot set the reference's shape,
        # then cap per type so the 56-type long tail cannot set its size. The
        # second cut is taken evenly across that type's studies, because study
        # spread is the thing the null is built from and the thing worth keeping.
        picked = (sel.groupby(["cell_type", "study"], observed=True)["soma_joinid"]
                     .apply(lambda s: s.sample(min(len(s), a.per_study_cap),
                                               random_state=a.seed).tolist())
                     .rename("ids").reset_index())
        rows = []
        for ct, g in picked.groupby("cell_type", observed=True):
            total = int(sum(len(x) for x in g["ids"]))
            if total <= a.per_type_cap:
                rows.append(g); continue
            share = max(1, a.per_type_cap // len(g))
            g = g.copy()
            g["ids"] = [list(rng.choice(x, size=min(len(x), share), replace=False))
                        for x in g["ids"]]
            rows.append(g)
        picked = pd.concat(rows, ignore_index=True)
        joinids = sorted({int(x) for lst in picked["ids"] for x in lst})

        by_type = (picked.assign(n=picked["ids"].map(len))
                         .groupby("cell_type", observed=True)["n"].sum()
                         .sort_values(ascending=False))
        print(f"  selection: {len(joinids):,} cells over {len(by_type)} types "
              f"(cap {a.per_study_cap}/study, {a.per_type_cap}/type)")
        print("  largest:", ", ".join(f"{k} {v:,}" for k, v in by_type.head(5).items()))
        if len(joinids) > a.max_cells:
            raise SystemExit(
                f"\nSTOPPING before the fetch: {len(joinids):,} cells exceeds "
                f"--max-cells {a.max_cells:,}. Lower --per-study-cap or --per-type-cap, "
                f"or raise --max-cells deliberately. The lung reference is 19,821 cells.")
        print(f"  fetching counts for {len(joinids):,} cells ...", flush=True)

        adata = cellxgene_census.get_anndata(
            census, organism="homo_sapiens", X_name="raw",
            obs_coords=joinids,
            obs_column_names=["soma_joinid", "cell_type", "dataset_id", "donor_id", "assay"],
            var_column_names=["feature_id", "feature_name"])

    m = obs.set_index("soma_joinid")["study"]
    adata.obs["study"] = adata.obs["soma_joinid"].map(m).astype(str)
    adata.obs["cell_type"] = adata.obs["cell_type"].astype(str)
    report_label_match(adata.obs["cell_type"].values, CD4_TERMS)
    adata.obs["cell_type_grouped"] = np.where(
        adata.obs["cell_type"].isin(CD4_TERMS), "CD4 T pooled", adata.obs["cell_type"])
    # Index genes by symbol, because the engineered exports come out of Seurat
    # with symbols and the pipeline intersects on them. Keep the Ensembl id as a
    # column. The index NAME must differ from every column name or anndata
    # refuses to write: make_index_unique suffixes the duplicates, so index and
    # `feature_name` then disagree and h5ad write dies on exactly that. Clearing
    # the index name is the fix, and the duplicates are reported rather than
    # hidden -- a suffixed symbol matches nothing downstream, which is correct
    # for an ambiguous gene but should not be a surprise.
    if "feature_name" in adata.var.columns:
        sym = adata.var["feature_name"].astype(str)
        n_dup = int(sym.duplicated().sum())
        adata.var_names = sym.to_numpy()
        adata.var_names_make_unique()
        if n_dup:
            print(f"  {n_dup} duplicated gene symbols were suffixed; they will not "
                  f"match the engineered export, which is the right outcome for an "
                  f"ambiguous symbol")
    adata.var.index.name = None
    adata.obs.index = adata.obs.index.astype(str)
    adata.obs.index.name = None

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
