"""List a reference's labels matching a pattern, by donor/study, and how its genes are named.

    python scripts/list_reference_labels.py --h5ad REF.h5ad \
        --cell-type-col new_celltype --study-col donor --match "tip|AT2|AT1|stalk"

Reads `obs` and `var` only. For choosing a target label before a run: a label
needs several donors with enough cells each, or there is nothing to build a
null from.
"""
from __future__ import annotations

import argparse
import sys

import pandas as pd


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--cell-type-col", required=True)
    ap.add_argument("--study-col", required=True)
    ap.add_argument("--match", default=".", help="regular expression, case-insensitive")
    ap.add_argument("--min-per-unit", type=int, default=100)
    args = ap.parse_args()

    import anndata as ad
    A = ad.read_h5ad(args.h5ad, backed="r")
    obs = A.obs
    for c in (args.cell_type_col, args.study_col):
        if c not in obs.columns:
            raise SystemExit(f"no obs column {c!r}; have {sorted(obs.columns)}")
    lab = obs[args.cell_type_col].astype(str)
    keep = lab.str.contains(args.match, case=False, regex=True)
    print(f"{A.n_obs:,} cells x {A.n_vars:,} genes; obs columns: {sorted(obs.columns)}")
    print(f"{lab.nunique()} labels in {args.cell_type_col!r}; {int(keep.sum()):,} cells match /{args.match}/\n")
    t = pd.crosstab(lab[keep], obs.loc[keep, args.study_col].astype(str))
    t["cells"] = t.sum(axis=1)
    t[f"units>={args.min_per_unit}"] = (t.drop(columns="cells") >= args.min_per_unit).sum(axis=1)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
    print(t.sort_values("cells", ascending=False).to_string())
    for extra in ("stage", "broad_celltype"):
        if extra in obs.columns:
            print(f"\n{extra} of the matching cells:")
            print(pd.crosstab(lab[keep], obs.loc[keep, extra].astype(str)).to_string())
    print(f"\nvar columns: {list(A.var.columns)}")
    print(f"var index, first 8: {list(A.var.index[:8])}")
    print(f"raw present: {A.raw is not None}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
