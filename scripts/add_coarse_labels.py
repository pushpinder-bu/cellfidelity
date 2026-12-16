#!/usr/bin/env python3
"""Collapse the Cell Ontology hierarchy in a Census-built reference.

WHY. The first iCD4 run scored held-out NAIVE CD4 cells at 54% on-target,
against 96-99% in every lung run. The off-target labels say why:

    T cell                                              39% of off-target
    CD4-positive, alpha-beta T cell                      30%
    naive thymus-derived CD8-positive, alpha-beta T cell 15%

The first is the target's grandparent in the Cell Ontology and the second is
its direct PARENT. Sixty-nine per cent of the control's "off-target" calls
were the target's own ancestors. That is not biology, it is annotation depth:
34 independent studies each annotated at whatever CL level they chose, and a
flat plurality vote treats a term and its own parent as rivals.

The HLCA never did this because `ann_level_3` is one fixed level of a curated
hierarchy. A Census reference has no such level, so one has to be imposed.

WHAT THIS DOES. Adds `cell_type_coarse`, mapping every label to one family,
and drops labels that are strict ancestors spanning the target -- generic
`T cell` is a parent of both CD4 and CD8, so a cell matching it says nothing
about whether it is CD4, and leaving it in only lets it absorb cells. Same
argument as excluding `unknown` from the reference.

The direct parent `CD4-positive, alpha-beta T cell` is NOT dropped: it is
informative (it says CD4), so it maps INTO the CD4 family.

Regulatory T cells are folded into CD4 because they are CD4, so an iCD4 cell
landing on Treg counts as on-target. `double negative thymocyte` is kept as
its own family on purpose: iPSC-derived T cells transit DN and DP stages, so
it is a landing place that means something here.

    python3 scripts/add_coarse_labels.py --in data/ref_blood.h5ad \
        --out data/ref_blood_coarse.h5ad
"""
from __future__ import annotations

import argparse
import sys

if sys.version_info[:2] < (3, 8):
    raise SystemExit("needs python >= 3.8; activate the cellfidelity env")

import numpy as np
import pandas as pd

#: Ordered rules: the FIRST match wins, so put the specific before the general.
RULES = [
    ("cd8",                      "CD8 T"),
    ("cd4",                      "CD4 T pooled"),
    ("regulatory t",             "CD4 T pooled"),
    ("mucosal invariant",        "MAIT"),
    ("gamma-delta",              "gamma-delta T"),
    ("double negative thymocyte","DN thymocyte"),
    ("innate lymphoid",          "ILC"),
    ("natural killer",           "NK"),
    ("plasmablast",              "plasma"),
    ("plasma cell",              "plasma"),
    ("b cell",                   "B"),
    ("monocyte",                 "monocyte"),
    ("macrophage",               "macrophage"),
    ("dendritic",                "DC"),
    ("platelet",                 "platelet"),
    ("erythro",                  "erythroid"),
    ("precursor",                "progenitor"),
    ("progenitor",               "progenitor"),
]

#: Strict ancestors of the target that span more than one family. Keeping them
#: lets a label that cannot answer the question absorb cells that could have.
DROP_DEFAULT = ["T cell", "unknown", "lymphocyte", "leukocyte", "native cell"]


def coarse(label: str) -> str:
    low = str(label).strip().lower()
    for pat, fam in RULES:
        if pat in low:
            return fam
    return str(label)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--col", default="cell_type")
    ap.add_argument("--study-col", default="study")
    ap.add_argument("--drop", nargs="*", default=DROP_DEFAULT)
    ap.add_argument("--min-units", type=int, default=3)
    a = ap.parse_args()

    import anndata as ad
    adata = ad.read_h5ad(a.inp)
    print(f"read {a.inp}: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    lab = adata.obs[a.col].astype(str)
    drop = {d.strip().lower() for d in (a.drop or [])}
    keep = ~lab.str.strip().str.lower().isin(drop)
    dropped = sorted(lab[~keep].value_counts().items(), key=lambda kv: -kv[1])
    if dropped:
        print("\nDROPPED as uninformative ancestors (they span the target):")
        for k, v in dropped:
            print(f"   {k:30s} {v:,} cells")
    adata = adata[keep.to_numpy()].copy()

    adata.obs["cell_type_coarse"] = [coarse(x) for x in adata.obs[a.col].astype(str)]
    m = (adata.obs.groupby("cell_type_coarse", observed=True)
         .agg(cells=(a.study_col, "size"), studies=(a.study_col, "nunique"))
         .sort_values("studies", ascending=False))
    m["null_capable"] = m.studies >= 5
    print(f"\n{len(m)} coarse families from {adata.obs[a.col].nunique()} fine labels:")
    print(m.to_string())

    thin = m[m.studies < a.min_units]
    if len(thin):
        print(f"\nbelow --min-units {a.min_units}, kept anyway so off-target has "
              f"somewhere to land: {list(thin.index)}")

    print("\nmapping, so it can be audited:")
    pairs = (adata.obs[[a.col, "cell_type_coarse"]].astype(str)
             .drop_duplicates().sort_values(["cell_type_coarse", a.col]))
    for fam, g in pairs.groupby("cell_type_coarse"):
        src = list(g[a.col])
        print(f"   {fam}  <- {len(src)}: {src[0]}" +
              ("" if len(src) == 1 else f" ... (+{len(src)-1})"))

    adata.write_h5ad(a.out, compression="gzip")
    print(f"\nwrote {a.out}  ({adata.n_obs:,} cells)")
    cd4 = adata.obs.cell_type_coarse == "CD4 T pooled"
    print(f"CD4 T pooled: {int(cd4.sum()):,} cells, "
          f"{adata.obs.loc[cd4, a.study_col].nunique()} studies")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
