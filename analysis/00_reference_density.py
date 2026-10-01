"""Reference density characterisation -- run this BEFORE interpreting any score.

Why
---
The calibrated percentile is not scale-free in how many reference cells each
study contributes for the target cell type. Scoring engineered lines with no
true gap against the study-level null gave +0.51 at 30 cells per study per cell
type, +0.39 at 100 and -0.17 at 200. The sign flips. That is large enough to
invent or erase a fidelity gap, and nothing inside a single analysis reveals it.

So before any lineage is scored, two questions must be answered for it:

1. **Coverage** -- how many studies contribute an adequate population of this
   cell type? The binding number is studies, not total cells. A type with 50,000
   cells concentrated in two studies is worse than one with 8,000 spread over
   fourteen, because the null is built *across* studies.
2. **Bias** -- at the density this reference actually provides, how far from 0.5
   does a genuine held-out primary population score?

Usage
-----
    python analysis/00_reference_density.py --h5ad /path/to/hlca_core.h5ad
    python analysis/00_reference_density.py --h5ad ... --bias-ladder

On the BU SCC, point --h5ad at the HLCA core object. Step 1 needs only `obs`
and takes seconds; the bias ladder needs expression data and takes longer.

Note on obtaining HLCA: the CZI Census API host is blocked from some managed
networks. Downloading the .h5ad directly from the CELLxGENE collection page
avoids that entirely, and is what this script expects.
"""

from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd

# HLCA uses CL ontology labels. Match loosely -- annotation granularity differs
# between the core and full objects, and between HLCA versions.
TARGET_LINEAGES = {
    "AT2": ["type ii pneumocyte", "alveolar type 2", "at2", "pulmonary alveolar type 2"],
    "AT1": ["type i pneumocyte", "alveolar type 1", "at1", "pulmonary alveolar type 1"],
    "basal": ["basal cell", "respiratory basal", "basal resting", "suprabasal"],
    "endothelial": ["endothelial"],
    "ciliated": ["ciliated"],
}

DENSITY_LADDER = (25, 50, 100, 200, 400)


def match_lineage(cell_type_labels: pd.Index) -> dict:
    """Map each target lineage to the reference labels that belong to it."""
    lower = {str(c): str(c).lower() for c in cell_type_labels}
    out = {}
    for lineage, patterns in TARGET_LINEAGES.items():
        hits = [c for c, lc in lower.items() if any(p in lc for p in patterns)]
        out[lineage] = sorted(hits)
    return out


def coverage_report(obs: pd.DataFrame, cell_type_col: str, study_col: str) -> pd.DataFrame:
    """How many studies contribute >= N cells of each target lineage?"""
    mapping = match_lineage(pd.Index(obs[cell_type_col].unique()))
    rows = []
    for lineage, labels in mapping.items():
        if not labels:
            rows.append({"lineage": lineage, "matched_labels": 0, "total_cells": 0,
                         "n_studies_any": 0,
                         **{f"studies_ge_{n}": 0 for n in DENSITY_LADDER}})
            continue
        sub = obs[obs[cell_type_col].isin(labels)]
        per_study = sub.groupby(study_col, observed=True).size()
        per_study = per_study[per_study > 0]
        row = {
            "lineage": lineage,
            "matched_labels": len(labels),
            "total_cells": int(len(sub)),
            "n_studies_any": int(len(per_study)),
            "median_cells_per_study": int(per_study.median()) if len(per_study) else 0,
        }
        for n in DENSITY_LADDER:
            row[f"studies_ge_{n}"] = int((per_study >= n).sum())
        rows.append(row)
    return pd.DataFrame(rows).set_index("lineage")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", required=True, help="path to the HLCA object")
    ap.add_argument("--cell-type-col", default="cell_type")
    ap.add_argument("--study-col", default="dataset",
                    help="HLCA documents `dataset` as the batch/integration key")
    ap.add_argument("--bias-ladder", action="store_true",
                    help="also run the positive-control bias curve (slow, needs X)")
    args = ap.parse_args()

    try:
        import anndata as ad
    except ImportError:
        print("needs anndata:  pip install anndata", file=sys.stderr)
        return 1

    # backed mode: obs only, no expression matrix loaded
    adata = ad.read_h5ad(args.h5ad, backed="r")
    obs = adata.obs
    for col in (args.cell_type_col, args.study_col):
        if col not in obs.columns:
            print(f"column {col!r} not in obs. Available: {list(obs.columns)[:40]}",
                  file=sys.stderr)
            return 1

    print(f"{len(obs):,} cells, {obs[args.study_col].nunique()} studies, "
          f"{obs[args.cell_type_col].nunique()} annotated cell types\n")

    mapping = match_lineage(pd.Index(obs[args.cell_type_col].unique()))
    print("label matching -- CHECK THIS BEFORE TRUSTING ANYTHING BELOW:")
    for lineage, labels in mapping.items():
        print(f"  {lineage:<12} {labels if labels else 'NO MATCH'}")
    print()

    cov = coverage_report(obs, args.cell_type_col, args.study_col)
    print("coverage: number of studies contributing >= N cells of each lineage")
    print(cov.to_string())
    print()
    print("Read the studies_ge_* columns, not total_cells. A lineage with fewer")
    print("than ~5 studies above the density you need cannot support a")
    print("cross-study null, and its score should not be reported.")

    if args.bias_ladder:
        print("\nbias ladder not yet implemented -- see DESIGN.md trap 4 for the")
        print("procedure: subsample the reference to each density, score genuine")
        print("held-out primary cells, and record the deviation from 0.5.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
