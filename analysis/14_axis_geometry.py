"""Is the direction test's column set actually separable?

`analysis/13` reports a cosine of a movement against each primary axis, but a
cosine is only informative if the axes themselves point in different
directions. Every axis here is a difference *from AT2*, so they all share a
"stop being AT2" component, and a movement that merely leaves AT2 scores
positively on all of them. That shared component is not evidence for any
particular destination.

So this script asks three things the headline depends on:

1. **Axis collinearity.** The full axis-by-axis cosine matrix. If
   cos(AT1, KRT5-/KRT17+) is high, a movement cannot distinguish them and a
   tie between those two columns in `13` means nothing.
2. **The specific component.** Strip the dominant shared direction (first
   right singular vector of the unit-normalised axis stack) out of every axis
   *and* every movement, then recompute. What survives is destination-specific.
3. **Donor support.** Leave-one-donor-out on each axis, so a column carried by
   one donor -- `KRT5-/KRT17+` has five -- declares itself.

It also fixes the hole `13` left: donor status is derived here and the ILD-only
axis set is built alongside the all-donor one, so the two can be compared
rather than assumed equivalent.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module
_d13 = import_module("13_direction_test")
load_centroids, cosine, build_axes, gene_spaces, resolve_status = (
    _d13.load_centroids, _d13.cosine, _d13.build_axes, _d13.gene_spaces,
    _d13.resolve_status)


def donor_status(names, control_prefixes=("THD", "VUHD")) -> dict:
    """Habermann donor ids carry the cohort: THD*/VUHD* healthy, TILD*/VUILD*
    ILD. Checked against groups_celltype_Status.csv -- KRT5-/KRT17+ has 472
    ILD cells and zero control cells, which only holds under this split."""
    return {n: ("Control" if any(str(n).startswith(p) for p in control_prefixes)
                else "ILD") for n in names}


def shared_direction(axes: dict[str, np.ndarray], mask: np.ndarray):
    """The common 'away from the origin' direction, as the leading uncentered
    singular vector of the unit-normalised axes. Returned with the fraction of
    squared length it accounts for."""
    A = np.vstack([axes[t][mask] / np.linalg.norm(axes[t][mask]) for t in axes])
    U, S, Vt = np.linalg.svd(A, full_matrices=False)
    return Vt[0], float(S[0] ** 2 / (S ** 2).sum())


def strip(v: np.ndarray, u: np.ndarray) -> np.ndarray:
    return v - (v @ u) * u


def axis_matrix(axes, mask) -> pd.DataFrame:
    ks = list(axes)
    M = np.array([[cosine(axes[a][mask], axes[b][mask]) for b in ks] for a in ks])
    return pd.DataFrame(M, index=ks, columns=ks)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primary", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--primary-slug", default="celltype_Sample_Name")
    ap.add_argument("--engineered-slug", default="orig_ident")
    ap.add_argument("--origin-primary", default="AT2")
    ap.add_argument("--origin-engineered", required=True)
    ap.add_argument("--donor-col", default="Sample_Name")
    ap.add_argument("--type-col", default="celltype")
    ap.add_argument("--control-prefixes", nargs="*", default=["THD", "VUHD"])
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    P, Pg = load_centroids(Path(args.primary), args.primary_slug)
    E, Eg = load_centroids(Path(args.engineered), args.engineered_slug)
    shared = P.index.intersection(E.index)
    P, E = P.loc[shared], E.loc[shared]
    print(f"shared genes: {len(shared):,}")

    # prefer a real Status column; fall back to the donor-id prefixes
    ild = resolve_status(Pg, args.donor_col, "ILD", args.control_prefixes)
    n_all = Pg[args.donor_col].nunique()
    print(f"donors: {n_all} total, {len(ild)} ILD, {n_all - len(ild)} control")

    cohorts = {"all_donors": Pg,
               "ILD_only": Pg[Pg[args.donor_col].isin(ild)]}

    moves = {c: E[c].to_numpy() - E[args.origin_engineered].to_numpy()
             for c in E.columns if c != args.origin_engineered}

    print("\n=== movement-to-movement cosines (all shared genes) ===")
    mk = list(moves)
    print(pd.DataFrame([[cosine(moves[a], moves[b]) for b in mk] for a in mk],
                       index=mk, columns=mk).round(3).to_string())

    rows, jack = [], []
    for cname, g in cohorts.items():
        keep = set(g["group"])
        Pc = P[[c for c in P.columns if c in keep]]
        axes, support, by_donor = build_axes(Pc, g, args.origin_primary,
                                             args.donor_col, args.type_col)
        print(f"\n################ {cname}: {len(axes)} axes ################")
        print("  donors per axis: " + ", ".join(
            f"{t}={support[t]}" for t in sorted(axes, key=lambda t: -support[t])))

        spaces = gene_spaces(axes)
        for sname, mask in spaces.items():
            u, frac = shared_direction(axes, mask)
            if sname == "all_shared":
                print(f"\n  shared 'away from {args.origin_primary}' direction "
                      f"carries {frac:.1%} of the axis set's squared length")
                print("\n  --- axis-by-axis cosine (raw) ---")
                print("  " + axis_matrix(axes, mask).round(2)
                      .to_string().replace("\n", "\n  "))
                ra = {t: strip(axes[t][mask], u) for t in axes}
                print("\n  --- axis-by-axis cosine (shared direction removed) ---")
                print("  " + pd.DataFrame(
                    [[cosine(ra[a], ra[b]) for b in ra] for a in ra],
                    index=list(ra), columns=list(ra)).round(2)
                    .to_string().replace("\n", "\n  "))

            for mname, m in moves.items():
                mm = m[mask]
                mr = strip(mm, u)
                for t, a in axes.items():
                    aa = a[mask]
                    rows.append(dict(
                        cohort=cname, gene_space=sname, movement=mname, axis=t,
                        cosine_raw=cosine(mm, aa),
                        cosine_specific=cosine(mr, strip(aa, u)),
                        n_donors=support[t]))

        # leave-one-donor-out, whole-transcriptome only
        for t in axes:
            dn = [d for d, v in by_donor.items()
                  if t in v and args.origin_primary in v]
            for drop in dn:
                a = np.mean([by_donor[d][t] - by_donor[d][args.origin_primary]
                             for d in dn if d != drop], axis=0)
                for mname, m in moves.items():
                    jack.append(dict(cohort=cname, movement=mname, axis=t,
                                     dropped=drop, cosine=cosine(m, a)))

    df = pd.DataFrame(rows); df.to_csv(out / "axis_geometry.csv", index=False)
    jk = pd.DataFrame(jack); jk.to_csv(out / "axis_jackknife.csv", index=False)

    for cname in cohorts:
        for sname in ("all_shared", "marker_union"):
            sub = df[(df.cohort == cname) & (df.gene_space == sname)]
            if sub.empty:
                continue
            print(f"\n=== {cname} / {sname}: specific cosine "
                  f"(shared direction removed) ===")
            print(sub.pivot(index="movement", columns="axis",
                            values="cosine_specific").round(3).to_string())

    print("\n=== leave-one-donor-out range, whole transcriptome ===")
    s = (jk.groupby(["cohort", "movement", "axis"])["cosine"]
           .agg(["min", "max", "mean", "count"]).round(3))
    print(s.to_string())
    print(f"\nwrote {out/'axis_geometry.csv'} and {out/'axis_jackknife.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
