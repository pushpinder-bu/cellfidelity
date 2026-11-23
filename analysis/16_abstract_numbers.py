"""Recompute every number the abstract needs, from the files, with provenance.

Each line of output names the run directory it came from. Nothing here is
quoted from a note, a slide or an earlier message: the point is that a number
in the abstract can be traced to a CSV and a commit in one step.

Covers: the two ladder steps and culture's share (pooled and per donor, at
both depth treatments), fold-level unanimity, call stability, and the
on-target range.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ARMS = ("primary_fresh", "primary_cultured", "iAEC2")
ANCHOR = "primary (held out)"


def arm_of(pop: str) -> str | None:
    for a in ARMS:
        if a in pop:
            return a
    return None


def suffix(pop: str, arm: str) -> str:
    """What follows the arm name -- '_all', '_PL1', '_SPC2'."""
    return pop.split(arm, 1)[1].lstrip("_")


def steps(tab: pd.DataFrame, col: str) -> dict:
    """culture = cultured - fresh, engineering = iAEC2 - cultured.

    Per donor where the donor suffixes allow a pair; the iAEC2 arm is one line
    and cannot pair with a donor, so the engineering step is always taken
    against the mean of the cultured arm."""
    by = {}
    for _, r in tab.iterrows():
        a = arm_of(str(r["population"]))
        if a:
            by.setdefault(a, {})[suffix(str(r["population"]), a)] = float(r[col])
    if not all(a in by for a in ARMS):
        return {}
    fresh, cult, iaec2 = by["primary_fresh"], by["primary_cultured"], by["iAEC2"]
    shared = sorted(set(fresh) & set(cult))
    per_donor = {d: cult[d] - fresh[d] for d in shared}
    culture = float(np.mean(list(per_donor.values())))
    eng = float(np.mean(list(iaec2.values())) - np.mean(list(cult.values())))
    return dict(per_donor=per_donor, culture=culture, engineering=eng,
                share=culture / (culture + eng))


def main(root: Path) -> int:
    runs = sorted(d for d in root.iterdir()
                  if d.is_dir() and list(d.glob("composition_*_folds.csv")))

    print("=" * 78)
    print("LADDER: culture step, engineering step, culture's share")
    print("=" * 78)
    rows = []
    for d in runs:
        comp = next(d.glob("composition_*.csv"), None)
        comp = next((p for p in d.glob("composition_*.csv")
                     if not p.name.endswith(("_folds.csv", "_cells.csv"))), None)
        if comp is None:
            continue
        tab = pd.read_csv(comp)
        s = steps(tab, "n_spreads_on_target")
        if not s:
            continue
        depth = tab["downsampled_to"].iloc[0] if "downsampled_to" in tab else "?"
        pooled = list(s["per_donor"]) == ["all"]
        rows.append(dict(run=d.name, depth=depth,
                         grouping="pooled" if pooled else "per donor",
                         culture=s["culture"], engineering=s["engineering"],
                         share=s["share"],
                         donors={k: round(v, 3) for k, v in s["per_donor"].items()}))
    L = pd.DataFrame(rows)
    for _, r in L.iterrows():
        print(f"  {r['run']:22s} {str(r['depth']):>6} {r['grouping']:9s}  "
              f"culture {r['culture']:+.3f}  eng {r['engineering']:+.3f}  "
              f"share {r['share']:6.1%}   {r['donors']}")
    if len(L) > 1:
        print(f"\n  engineering step across all runs: "
              f"{L.engineering.min():+.3f} to {L.engineering.max():+.3f} "
              f"(spread {L.engineering.max() - L.engineering.min():.3f})")
        print(f"  culture step across all runs:     "
              f"{L.culture.min():+.3f} to {L.culture.max():+.3f} "
              f"(spread {L.culture.max() - L.culture.min():.3f})")
        print(f"  share across all runs:            "
              f"{L.share.min():.1%} to {L.share.max():.1%}")

    print("\n" + "=" * 78)
    print("FOLD-LEVEL UNANIMITY  (folds where the step is <= 0, i.e. 'against')")
    print("=" * 78)
    for d in runs:
        fp = next(d.glob("composition_*_folds.csv"))
        f = pd.read_csv(fp)
        wide = {}
        for _, r in f.iterrows():
            a = arm_of(str(r["population"]))
            if a:
                wide.setdefault((a, suffix(str(r["population"]), a)),
                                {})[int(r["fold"])] = float(r["n_spreads_on_target"])
        donors = sorted({k[1] for k in wide if k[0] == "primary_fresh"}
                        & {k[1] for k in wide if k[0] == "primary_cultured"})
        for dn in donors:
            a, b = wide[("primary_cultured", dn)], wide[("primary_fresh", dn)]
            folds = sorted(set(a) & set(b))
            diff = np.array([a[k] - b[k] for k in folds])
            print(f"  {d.name:22s} culture {dn:5s}  "
                  f"{diff.mean():+.3f} +/- {diff.std(ddof=1):.3f}  "
                  f"{int((diff <= 0).sum())}/{len(diff)} against")
        ikey = [k for k in wide if k[0] == "iAEC2"]
        if ikey and donors:
            iv = wide[ikey[0]]
            cmean = {k: np.mean([wide[("primary_cultured", dn)][k]
                                 for dn in donors]) for k in iv}
            folds = sorted(cmean)
            diff = np.array([iv[k] - cmean[k] for k in folds])
            print(f"  {d.name:22s} engineering    "
                  f"{diff.mean():+.3f} +/- {diff.std(ddof=1):.3f}  "
                  f"{int((diff <= 0).sum())}/{len(diff)} against")

    print("\n" + "=" * 78)
    print("CALL STABILITY  (consensus_frac >= 0.75; the held-out control is")
    print("excluded -- it is scored in too few folds to be stable honestly)")
    print("=" * 78)
    for d in runs:
        # per-cell tables are committed gzipped -- 2.6 MB each uncompressed
        cp = next(d.glob("composition_*_cells.csv"), None) or \
             next(d.glob("composition_*_cells.csv.gz"), None)
        if cp is None:
            print(f"\n  --- {d.name}: no per-cell table, skipping stability ---")
            continue
        c = pd.read_csv(cp)
        c = c[c["population"] != ANCHOR]
        g = (c.assign(stable=c["consensus_frac"] >= 0.75)
               .groupby("population")
               .agg(n=("stable", "size"), pct=("stable", "mean"),
                    folds=("n_folds", "median")))
        print(f"\n  --- {d.name} ---")
        for p, r in g.sort_values("pct", ascending=False).iterrows():
            print(f"    {p:34s} {r['pct']:6.1%}   n={int(r['n']):>5}  "
                  f"median folds scored {int(r['folds'])}")

    print("\n" + "=" * 78)
    print("ON-TARGET FRACTION, primary arms only")
    print("=" * 78)
    for d in runs:
        comp = next((p for p in d.glob("composition_*.csv")
                     if not p.name.endswith(("_folds.csv", "_cells.csv"))), None)
        tab = pd.read_csv(comp)
        prim = tab[tab["population"].str.contains("primary", case=False)]
        emb = tab["embedder"].iloc[0] if "embedder" in tab else "?"
        lo, hi = prim["frac_on_target"].min(), prim["frac_on_target"].max()
        print(f"  {d.name:22s} embedder={emb:7s} {lo:.1%} to {hi:.1%}   "
              + ", ".join(f"{r['population'].replace('GSE193716_','')}"
                          f" {r['frac_on_target']:.1%}"
                          for _, r in prim.iterrows()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(Path(sys.argv[1])))
