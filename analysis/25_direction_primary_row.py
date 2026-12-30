"""How well does one real donor line up with the atlas arrow? The scale for `13`.

`analysis/13_direction_test.py` scores an engineered movement against an atlas
arrow (for example AT2 -> AT1, averaged over donors) and returns a cosine. A
cosine has no unit until the same score is computed for something known to be
right. This script computes it for the atlas itself:

* each donor is held out in turn;
* every arrow, the gene spaces and the shared "away from the origin"
  direction are rebuilt from the other donors, exactly as `13` builds them;
* the held-out donor's own origin -> target difference is scored against the
  target arrow (**the primary row**);
* that donor's differences to every other cell type it has are scored against
  the same target arrow (**real cells going to the wrong place**).

    python analysis/25_direction_primary_row.py \
        --primary results/private/direction_hlca/centroids_thin/hlca \
        --primary-slug ann_level_3_donor_id --type-col ann_level_3 --donor-col donor_id \
        --origin AT2 --target AT1 --wrong "^Basal" "ciliated" \
        --outdir results/private/direction_hlca/thin/primary_row

Writes `direction_primary_row.csv` (one row per donor, gene space and
destination) and `direction_primary_row_summary.csv`, and prints the verdict
of the rule given by `--min-median` and `--min-share`: the median primary-row
score must reach the first, and the primary row must beat each `--wrong`
destination in at least the second share of the donors that have it.

The held-out donor never contributes to the arrow it is scored against. One
donor's difference is noisier than a mean over donors, so this is a floor on
how well real cells line up, not a ceiling.

`--profile-of AT1` asks the question the other way round: what does one real
destination score on EVERY arrow? Each donor's own origin -> AT1 difference
is scored against each arrow built without that donor. Arrows overlap (a
cell that becomes AT1 also scores on the arrows of neighbouring states), and
this is how large that overlap is for real cells; it is the scale for a
radar of an engineered sample. `--arrow-exclude-prefixes` leaves named donors
out of every arrow (for example the control donors of a disease atlas) while
still scoring their cells. Writes `direction_primary_profile.csv` and
`direction_primary_profile_summary.csv`.
"""
from __future__ import annotations

import argparse
import re
import sys
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
_d13 = import_module("13_direction_test")


def primary_row(P: pd.DataFrame, Pg: pd.DataFrame, origin: str, target: str,
                donor_col: str, type_col: str) -> pd.DataFrame:
    """Leave-one-donor-out scores of every real origin -> X difference
    against the target arrow built without that donor."""
    g = Pg.set_index("group")
    g = g.loc[[c for c in P.columns if c in g.index]]
    donors = sorted(g[donor_col].astype(str).unique())
    rows = []
    for d in donors:
        mine = g[g[donor_col].astype(str) == d]
        types = dict(zip(mine[type_col].astype(str), mine.index))
        if origin not in types or target not in types:
            continue
        rest = P[[c for c in g.index if str(g.loc[c, donor_col]) != d]]
        axes, support, _ = _d13.build_axes(rest, Pg, origin, donor_col, type_col)
        if target not in axes or len(axes) < 2:
            continue
        o = P[types[origin]].to_numpy(dtype=np.float64)
        for sname, mask in _d13.gene_spaces(axes).items():
            u, _ = _d13.shared_direction(axes, mask)
            a_raw = axes[target][mask]; a_sp = _d13.strip(a_raw, u)
            for t, col in types.items():
                if t == origin:
                    continue
                v = P[col].to_numpy(dtype=np.float64) - o
                rows.append(dict(
                    donor=d, gene_space=sname, destination=t, is_target=(t == target),
                    cosine=_d13.cosine(v[mask], a_raw),
                    cosine_specific=_d13.cosine(_d13.strip(v[mask], u), a_sp),
                    n_donors_in_arrow=support[target]))
    return pd.DataFrame(rows)


def profile(P: pd.DataFrame, Pg: pd.DataFrame, origin: str, dest: str,
            donor_col: str, type_col: str, arrow_exclude=()) -> pd.DataFrame:
    """One real destination against every arrow.

    For each donor with `origin` and `dest`: its own origin -> dest
    difference, scored against each arrow built from the other donors.
    Donors whose id starts with one of `arrow_exclude` never enter an arrow;
    their own cells are still scored (against arrows they had no part in).
    An arrow that falls below three donors once the scored donor is removed
    is absent for that donor rather than imputed.
    """
    g = Pg.set_index("group")
    g = g.loc[[c for c in P.columns if c in g.index]]
    don = g[donor_col].astype(str)
    excl = tuple(arrow_exclude)
    in_arrows = [c for c in g.index if not (excl and don[c].startswith(excl))]
    rows = []
    for d in sorted(don.unique()):
        mine = g[don == d]
        types = dict(zip(mine[type_col].astype(str), mine.index))
        if origin not in types or dest not in types:
            continue
        rest = P[[c for c in in_arrows if don[c] != d]]
        axes, support, _ = _d13.build_axes(rest, Pg, origin, donor_col, type_col)
        if len(axes) < 2:
            continue
        v = (P[types[dest]] - P[types[origin]]).to_numpy(dtype=np.float64)
        for sname, mask in _d13.gene_spaces(axes).items():
            u, _ = _d13.shared_direction(axes, mask)
            vs = _d13.strip(v[mask], u)
            for a, ax in axes.items():
                rows.append(dict(
                    donor=d, in_arrows=not (excl and d.startswith(excl)), gene_space=sname,
                    arrow=a, is_own=(a == dest), cosine=_d13.cosine(v[mask], ax[mask]),
                    cosine_specific=_d13.cosine(vs, _d13.strip(ax[mask], u)),
                    n_donors_in_arrow=support[a]))
    return pd.DataFrame(rows)


def summarise(df: pd.DataFrame, col: str) -> pd.DataFrame:
    """Per gene space and destination: median and range, and how often the
    donor's own target difference scores higher than this destination."""
    out = []
    for (s, t), sub in df.groupby(["gene_space", "destination"]):
        tgt = df[(df.gene_space == s) & df.is_target].set_index("donor")[col]
        mine = sub.set_index("donor")[col]
        both = tgt.index.intersection(mine.index)
        out.append(dict(
            gene_space=s, destination=t, is_target=bool(sub.is_target.iloc[0]),
            n_donors=len(mine), median=mine.median(), min=mine.min(), max=mine.max(),
            target_higher_share=np.nan if sub.is_target.iloc[0] else float((tgt[both] > mine[both]).mean())))
    return pd.DataFrame(out).sort_values(["gene_space", "median"], ascending=[True, False])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primary", required=True)
    ap.add_argument("--primary-slug", default="ann_level_3_donor_id")
    ap.add_argument("--origin", default="AT2")
    ap.add_argument("--target", default="AT1")
    ap.add_argument("--donor-col", default="donor_id")
    ap.add_argument("--type-col", default="ann_level_3")
    ap.add_argument("--wrong", nargs="*", default=[], metavar="REGEX",
                    help="destinations the rule names, as regular expressions on the type label")
    ap.add_argument("--rank-on", default="cosine_specific", choices=["cosine_specific", "cosine"])
    ap.add_argument("--gene-space", default="all_shared")
    ap.add_argument("--min-median", type=float, default=0.5)
    ap.add_argument("--min-share", type=float, default=0.9)
    ap.add_argument("--profile-of", default=None, metavar="TYPE",
                    help="instead of the primary row: score real origin -> TYPE on every arrow")
    ap.add_argument("--arrow-exclude-prefixes", nargs="*", default=[],
                    help="with --profile-of: donors (by id prefix) kept out of every arrow")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    P, Pg = _d13.load_centroids(Path(args.primary), args.primary_slug)
    if args.profile_of:
        pf = profile(P, Pg, args.origin, args.profile_of, args.donor_col, args.type_col,
                     args.arrow_exclude_prefixes)
        if pf.empty:
            raise SystemExit(f"no donor has both {args.origin!r} and {args.profile_of!r}")
        out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
        pf.to_csv(out / "direction_primary_profile.csv", index=False)
        s = (pf.groupby(["gene_space", "in_arrows", "arrow"])[args.rank_on]
               .agg(n_donors="count", median="median", min="min", max="max").reset_index())
        s.to_csv(out / "direction_primary_profile_summary.csv", index=False)
        print(f"\n=== real {args.origin} -> {args.profile_of}, scored on every arrow "
              f"({args.gene_space}, {args.rank_on}); in_arrows = the donor's own cells could have "
              f"been in the arrows and were held out ===")
        print(s[s.gene_space == args.gene_space].drop(columns="gene_space")
               .sort_values(["in_arrows", "median"], ascending=[False, False]).round(3).to_string(index=False))
        return 0
    df = primary_row(P, Pg, args.origin, args.target, args.donor_col, args.type_col)
    if df.empty:
        raise SystemExit(f"no donor has both {args.origin!r} and {args.target!r} with an "
                         "arrow left to score against")
    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "direction_primary_row.csv", index=False)
    summ = summarise(df, args.rank_on)
    summ.to_csv(out / "direction_primary_row_summary.csv", index=False)

    s = summ[summ.gene_space == args.gene_space]
    print(f"\n=== primary row: real {args.origin} -> X, scored against the "
          f"{args.target} arrow built without that donor ({args.gene_space}, {args.rank_on}) ===")
    print(s.drop(columns="gene_space").round(3).to_string(index=False))

    tgt = s[s.is_target].iloc[0]
    ok = tgt["median"] >= args.min_median
    print(f"\nrule: median {args.target} score {tgt['median']:.3f} over {int(tgt['n_donors'])} donors "
          f"(needs >= {args.min_median}): {'PASS' if ok else 'FAIL'}")
    for pat in args.wrong:
        hit = s[~s.is_target & s.destination.map(lambda x: bool(re.search(pat, x, re.I)))]
        if hit.empty:
            print(f"rule: no destination matches {pat!r}: FAIL (labels: {sorted(s.destination)})"); ok = False; continue
        for _, r in hit.iterrows():
            good = r["target_higher_share"] >= args.min_share
            ok &= bool(good)
            print(f"rule: {args.target} beats {r['destination']!r} in {r['target_higher_share']:.0%} of "
                  f"{int(r['n_donors'])} donors (needs >= {args.min_share:.0%}): {'PASS' if good else 'FAIL'}")
    print(f"\nprimary row overall: {'PASS' if ok else 'FAIL'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
