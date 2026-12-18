#!/usr/bin/env python3
"""How specific is each marker gene, in the reference itself?

Marker lists carry an implied claim: this gene marks that cell type. A
reference atlas can check it. For each gene this reports the population where
it is most expressed, by two rules that disagree often enough to matter:

  by_detected  the population detecting it in the most cells -- saturates, so
               a gene detected in ~100% of several populations is assigned on
               noise (DCN: 100.0% vs 99.9%).
  by_expression the population with the highest mean expression, z-scored
               across populations -- the specificity rule, and the one used.

`margin` is the gap to the runner-up in z units. A small margin means the gene
does not distinguish those two populations in this reference, whatever a
marker table says. Genes are not forced into a single group when the data do
not support one; the margin travels with the assignment.

Input: the long table from analysis/marker_dotplot_table.py run with
--ref-h5ad. Writes one row per gene.

  python analysis/marker_specificity.py --table results/private/panelB_markers.csv \
      --out results/private/marker_specificity.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-pct", type=float, default=10.0,
                    help="a gene must reach this detection %% in its peak population")
    ap.add_argument("--ambiguous-below", type=float, default=0.5,
                    help="margin in z units under which an assignment is called ambiguous")
    a = ap.parse_args()

    T = pd.read_csv(a.table)
    R = T[T.source == "reference"]
    if R.empty:
        raise SystemExit(f"{a.table} has no reference rows -- rerun the table with --ref-h5ad")
    pct = R.pivot_table(index="gene", columns="group", values="pct_exp")
    avg = R.pivot_table(index="gene", columns="group", values="avg_exp")
    lg = np.log1p(avg)
    z = lg.sub(lg.mean(axis=1), axis=0).div(lg.std(axis=1, ddof=1).replace(0, np.nan), axis=0)

    def runner_up(df):
        return df.apply(lambda r: r.sort_values(ascending=False).iloc[1], axis=1)

    out = pd.DataFrame({
        "by_expression": z.idxmax(axis=1),
        "margin_z": (z.max(axis=1) - runner_up(z)).round(2),
        "by_detected": pct.idxmax(axis=1),
        "peak_pct": pct.max(axis=1).round(1),
        "runner_up_pct": runner_up(pct).round(1),
    })
    out["rules_agree"] = out.by_expression == out.by_detected
    out["ambiguous"] = out.margin_z < a.ambiguous_below
    out["below_floor"] = out.peak_pct < a.min_pct
    out = out.sort_values(["by_expression", "margin_z"], ascending=[True, False])
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out)

    n = len(out)
    print(f"{n} genes against {pct.shape[1]} reference populations\n")
    print(f"  rules agree              {out.rules_agree.sum():3d} / {n}")
    print(f"  ambiguous (margin < {a.ambiguous_below})  {out.ambiguous.sum():3d} / {n}")
    print(f"  below {a.min_pct:.0f}% everywhere       {out.below_floor.sum():3d} / {n}\n")
    keep = out[~out.ambiguous & ~out.below_floor]
    print("Specific in this reference:")
    for pop, g in keep.groupby("by_expression"):
        print(f"  {pop:15s} " + ", ".join(f"{i} ({r.margin_z})" for i, r in g.iterrows()))
    print(f"\nwrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
