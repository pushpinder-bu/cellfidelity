#!/usr/bin/env python3
"""Stage 1 of building a blood reference: count what is there, download nothing.

A fidelity score needs a reference that (a) spans many cell types, so an
off-target call is possible at all, and (b) supplies enough INDEPENDENT units
to build a null.  Both are properties of the catalogue, both are invisible
until queried, and getting them wrong has cost this project a run before
(`Early fibro`: 2 of 12 donors had >=100 cells, discovered after the merge).

So this script answers, before anything large is fetched:

  * how many independent studies carry >=MIN_CELLS of each blood cell type
  * how many donors, and how the cells are split across them
  * which assays and how mixed they are
  * the same, broken out for the CD4 subsets, so a pooled vs split target can
    be chosen on evidence rather than hope

It reads Census METADATA ONLY -- no expression matrices -- so it is minutes
and a few hundred MB, not hours and tens of GB.

    pip install --user cellxgene-census
    python3 survey_blood_reference.py --out blood_survey

IMPORTANT, and this is a real methodological choice rather than a detail:
the null's unit of independence defaults to COLLECTION, not dataset.  Two
datasets deposited from one paper share a lab, a protocol and often donors;
counting them as two studies would inflate the study count that this project's
own result says plateaus at about seven.  `--unit dataset` is available and
will give a larger, more flattering number.  It is the wrong one.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

if sys.version_info[:2] < (3, 10):
    raise SystemExit(
        f"needs python >= 3.10 (cellxgene-census does), found {sys.version.split()[0]} "
        f"at {sys.executable}.\nUse 3.10-3.12: tiledbsoma ships binary wheels only for "
        f"that window, and outside it pip compiles from source and needs GCC >= 11.\n"
        f"On a cluster, submit scripts/run_blood_survey.qsub, which picks the "
        f"interpreter and builds a venv outside $HOME.")

import numpy as np
import pandas as pd

# Census labels CD4 T cells under several Cell Ontology terms.  Listed
# explicitly rather than matched on the substring "CD4" because
# "CD4-positive, alpha-beta cytotoxic T cell" and "naive thymus-derived
# CD4-positive, alpha-beta T cell" are very different populations and the
# whole point of the split target is to keep them apart.
CD4_TERMS = {
    "CD4-positive, alpha-beta T cell": "CD4 T (unspecified)",
    "CD4-positive, alpha-beta memory T cell": "CD4 memory",
    "central memory CD4-positive, alpha-beta T cell": "CD4 central memory",
    "effector memory CD4-positive, alpha-beta T cell": "CD4 effector memory",
    "naive thymus-derived CD4-positive, alpha-beta T cell": "CD4 naive",
    "CD4-positive, alpha-beta cytotoxic T cell": "CD4 cytotoxic",
    "CD4-positive, CD25-positive, alpha-beta regulatory T cell": "Treg",
    "regulatory T cell": "Treg (generic)",
    "T follicular helper cell": "Tfh",
    "T-helper 1 cell": "Th1",
    "T-helper 17 cell": "Th17",
    "activated CD4-positive, alpha-beta T cell": "CD4 activated",
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="blood_survey")
    ap.add_argument("--min-cells", type=int, default=100,
                    help="cells a unit must carry to count toward the null (default 100, "
                         "the same floor the lung runs use)")
    ap.add_argument("--unit", choices=("collection", "dataset"), default="collection",
                    help="what counts as one independent study (default collection -- read "
                         "the module docstring before changing this)")
    ap.add_argument("--census-version", default="stable")
    ap.add_argument("--tissue", default="blood")
    ap.add_argument("--keep-disease", action="store_true",
                    help="keep non-normal donors (default: healthy only)")
    a = ap.parse_args()

    import cellxgene_census

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    flt = (f"tissue_general == '{a.tissue}' and is_primary_data == True")
    if not a.keep_disease:
        flt += " and disease == 'normal'"
    # is_primary_data is not optional: Census carries the same cell in several
    # collections, and without it one donor can look like four studies.

    print(f"opening Census '{a.census_version}' ...", flush=True)
    with cellxgene_census.open_soma(census_version=a.census_version) as census:
        print(f"querying obs: {flt}", flush=True)
        obs = cellxgene_census.get_obs(
            census, "homo_sapiens", value_filter=flt,
            column_names=["cell_type", "dataset_id", "donor_id", "assay",
                          "suspension_type", "sex", "disease"])
        ds = census["census_info"]["datasets"].read().concat().to_pandas()

    keep = [c for c in ("dataset_id", "collection_id", "collection_name",
                        "dataset_title") if c in ds.columns]
    obs = obs.merge(ds[keep].drop_duplicates("dataset_id"), on="dataset_id", how="left")
    if "collection_id" not in obs.columns:
        print("  NOTE: Census gave no collection_id; falling back to dataset as the unit")
        obs["collection_id"] = obs["dataset_id"]
    # A donor is only unique within its dataset.
    obs["donor_uid"] = obs["dataset_id"].astype(str) + "|" + obs["donor_id"].astype(str)
    unit = "collection_id" if a.unit == "collection" else "dataset_id"

    print(f"\n{len(obs):,} primary cells, {obs[unit].nunique()} {a.unit}s, "
          f"{obs['donor_uid'].nunique():,} donors, {obs['cell_type'].nunique()} cell types")

    def table(frame: pd.DataFrame) -> pd.DataFrame:
        per = frame.groupby(["cell_type", unit], observed=True).size().rename("n").reset_index()
        big = per[per.n >= a.min_cells]
        t = pd.DataFrame({
            "cells": frame.groupby("cell_type", observed=True).size(),
            "units_any": per.groupby("cell_type", observed=True)[unit].nunique(),
            f"units_ge{a.min_cells}": big.groupby("cell_type", observed=True)[unit].nunique(),
            "donors_any": frame.groupby("cell_type", observed=True)["donor_uid"].nunique(),
            "median_per_unit": big.groupby("cell_type", observed=True)["n"].median(),
            "assays": frame.groupby("cell_type", observed=True)["assay"].nunique(),
        }).fillna(0).astype({f"units_ge{a.min_cells}": int, "units_any": int,
                             "donors_any": int, "assays": int})
        return t.sort_values(f"units_ge{a.min_cells}", ascending=False)

    allt = table(obs)
    allt.to_csv(out / "celltypes_all.csv")
    print(f"\n=== every blood cell type, by {a.unit}s carrying >={a.min_cells} cells ===")
    print(allt.head(30).to_string())

    cd4 = obs[obs.cell_type.isin(CD4_TERMS)].copy()
    cd4["target"] = cd4.cell_type.map(CD4_TERMS)
    sub = cd4.groupby(["target", unit], observed=True).size().rename("n").reset_index()
    big = sub[sub.n >= a.min_cells]
    cd4t = pd.DataFrame({
        "cells": cd4.groupby("target", observed=True).size(),
        f"units_ge{a.min_cells}": big.groupby("target", observed=True)[unit].nunique(),
        "donors": cd4.groupby("target", observed=True)["donor_uid"].nunique(),
        "median_per_unit": big.groupby("target", observed=True)["n"].median(),
    }).fillna(0).sort_values(f"units_ge{a.min_cells}", ascending=False)
    cd4t.to_csv(out / "cd4_targets.csv")
    print("\n=== CD4 targets: can each one carry a null? ===")
    print(cd4t.to_string())
    print(f"\npooled CD4 (all terms above): {len(cd4):,} cells, "
          f"{big[unit].nunique() if len(big) else 0} {a.unit}s with >={a.min_cells}, "
          f"{cd4['donor_uid'].nunique():,} donors")

    obs.groupby([unit, "collection_name"] if "collection_name" in obs.columns else [unit]) \
       .size().rename("cells").reset_index().to_csv(out / "units.csv", index=False)
    obs.groupby("assay", observed=True).size().rename("cells").sort_values(ascending=False) \
       .to_csv(out / "assays.csv")
    print(f"\nwrote {out}/celltypes_all.csv, cd4_targets.csv, units.csv, assays.csv")

    plateau = 7
    n_ok = int(cd4t[f"units_ge{a.min_cells}"].max()) if len(cd4t) else 0
    print(f"\nVERDICT  best CD4 subset is carried by {n_ok} independent {a.unit}s "
          f"(>= {a.min_cells} cells).  This project's own result is that reference "
          f"studies stop paying at about {plateau}.")
    if n_ok < 5:
        print("  Below 5: a subset target cannot carry a null here. Pooled only.")
    elif n_ok < plateau:
        print(f"  Between 5 and {plateau}: usable, but say on the card that the null "
              "is wider than ideal.")
    else:
        print("  At or above the plateau: a subset target is viable. Split it.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
