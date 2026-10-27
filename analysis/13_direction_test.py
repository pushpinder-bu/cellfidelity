"""Does a perturbed engineered population move along a published primary axis?

The matched-perturbation search closed negative (STRATEGY.md §3): no public
dataset carries a primary and an engineered arm under one exposure. The
fallback is weaker and testable today -- the primary arm supplies a *direction*,
the engineered arm supplies the *movement*, and we ask whether they point the
same way.

Why this design dodges traps 11 and 12
--------------------------------------
Both are about baselines drifting with the scale they are measured against. A
movement is a difference *within one arm of one run*, and an axis is a
difference *within one donor* of the primary atlas, so the reference choice,
the gene set and the control floor cancel on both sides. Cosine is
scale-invariant, so depth differences between the two datasets cannot move it.

What makes it a test rather than a number
-----------------------------------------
A response vector has a positive cosine with plenty of things. Three guards:

* **Known-answer rows.** The in-house run carries iAT1 and iBC arms from the
  same line. Their movements must load on the AT1 and Basal axes. If the
  diagonal does not light up there, the TGF-beta row is uninterpretable and we
  stop.
* **A competitor column that matters.** Aberrant basaloid is *defined* as
  basal-like but KRT5-negative, and the run has a genuine KRT5+ induced basal
  arm. And `Transitional AT2` is in the columns because "TGF-beta pushes AT2
  into a transitional state" and "TGF-beta pushes AT2 toward KRT5-/KRT17+" are
  different claims that are easy to confuse.
* **Gene-set dependence, reported rather than chosen.** Seok et al. (*PNAS*
  2013) and Takao & Miyakawa (*PNAS* 2015) reached opposite conclusions from
  the same data by correlating different genes. So every cosine is computed in
  three gene spaces -- all shared, an unsupervised informative set, and a
  symmetric marker space -- and the spread between them is the result. A high
  marker-space cosine with a low whole-transcriptome cosine means a handful of
  genes moved, not a program.

Circularity, and what is excluded because of it
-----------------------------------------------
The in-house object's `subcluster_names` (`KRT5-/KRT17+`, `Pre KRT5-/KRT17+`)
and its `Hb_*` module scores were produced by annotating against Habermann.
Projecting those labels onto Habermann axes would measure the annotation.
**Movements are therefore defined by `orig.ident` alone** -- what went in the
dish -- which contains no Habermann input. The subcluster labels can corroborate
a result afterwards; they cannot be an input to it.

Usage
-----
    python analysis/13_direction_test.py \\
        --primary results/private/centroids_habermann \\
        --engineered results/private/centroids_inhouse \\
        --origin-primary AT2 --origin-engineered "iAT2s CK+DCI" \\
        --outdir results/private/direction
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def load_centroids(d: Path, slug: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    m = pd.read_csv(d / f"centroids_{slug}.csv.gz", index_col=0)
    g = pd.read_csv(d / f"groups_{slug}.csv")
    return m, g


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    return float(a @ b / (na * nb)) if na > 0 and nb > 0 else np.nan


def donor_status(names, control_prefixes) -> dict:
    """Habermann donor ids carry the cohort in the name: THD*/VUHD* healthy,
    TILD*/VUILD* ILD. Verified against groups_celltype_Status.csv, where
    KRT5-/KRT17+ has 472 ILD cells and zero control cells -- a split that only
    holds under this mapping."""
    return {n: ("Control" if any(str(n).startswith(p) for p in control_prefixes)
                else "ILD") for n in names}


def resolve_status(grp: pd.DataFrame, donor_col: str, want: str,
                   control_prefixes) -> set:
    """Donors in the requested cohort. Raises rather than returning everyone:
    an earlier version of this function fell through to a silent no-op and the
    axes were built across both cohorts while the log said nothing."""
    if "Status" in grp.columns:
        ok = set(grp.loc[grp["Status"] == want, donor_col])
        if ok:
            return ok
        raise SystemExit(f"no donor has Status == {want!r}")
    status = donor_status(grp[donor_col].unique(), control_prefixes)
    ok = {d for d, s in status.items() if s == want}
    if not ok:
        raise SystemExit(
            f"--restrict-status {want!r} could not be resolved: the group table "
            f"has no Status column and no donor id matched. Re-export with "
            f"--groups \"celltype+Status+{donor_col}\", or pass "
            f"--control-prefixes.")
    print(f"  status from donor-id prefixes {tuple(control_prefixes)}: "
          f"{len(ok)}/{len(status)} donors are {want}")
    return ok


def build_axes(cent: pd.DataFrame, grp: pd.DataFrame, origin: str,
               donor_col: str, type_col: str, min_donors: int = 3):
    """Per-donor paired differences, averaged. Donor effects cancel inside each
    pair, which is the same reason `replication.paired_within_fold` exists."""
    grp = grp.set_index("group")
    by_donor: dict[str, dict[str, np.ndarray]] = {}
    for g in cent.columns:
        if g not in grp.index:
            continue
        by_donor.setdefault(str(grp.loc[g, donor_col]), {})[str(grp.loc[g, type_col])] = \
            cent[g].to_numpy(dtype=np.float64)

    types = sorted({t for d in by_donor.values() for t in d} - {origin})
    axes, support = {}, {}
    for t in types:
        pairs = [d[t] - d[origin] for d in by_donor.values() if t in d and origin in d]
        if len(pairs) < min_donors:
            support[t] = len(pairs)
            continue
        axes[t] = np.mean(pairs, axis=0)
        support[t] = len(pairs)
    return axes, support, by_donor


def gene_spaces(axes: dict[str, np.ndarray], n_informative: int = 2000,
                n_marker: int = 50) -> dict[str, np.ndarray]:
    A = np.vstack(list(axes.values()))
    allg = np.ones(A.shape[1], dtype=bool)
    # unsupervised: genes that distinguish the destinations from each other
    v = A.var(axis=0)
    info = np.zeros_like(allg); info[np.argsort(v)[::-1][:n_informative]] = True
    # symmetric marker space: top-up genes of EVERY axis, so no column is
    # favoured by its own definition
    mk = np.zeros_like(allg)
    for a in axes.values():
        mk[np.argsort(a)[::-1][:n_marker]] = True
    return {"all_shared": allg, "informative": info, "marker_union": mk}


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
    ap.add_argument("--restrict-status", default=None,
                    help="e.g. ILD -- build axes within one donor group only, "
                         "so a disease-vs-control donor effect cannot ride "
                         "along inside the axis")
    ap.add_argument("--status-slug", default="celltype_Status")
    ap.add_argument("--control-prefixes", nargs="*", default=["THD", "VUHD"],
                    help="donor-id prefixes that mark the control cohort, used "
                         "only when the group table carries no Status column")
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--n-boot", type=int, default=500)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    P, Pg = load_centroids(Path(args.primary), args.primary_slug)
    E, Eg = load_centroids(Path(args.engineered), args.engineered_slug)

    if args.restrict_status:
        donors_ok = resolve_status(Pg, args.donor_col, args.restrict_status,
                                   args.control_prefixes)
        keep = set(Pg[Pg[args.donor_col].isin(donors_ok)]["group"])
        P = P[[c for c in P.columns if c in keep]]
        print(f"  restricted to {args.restrict_status}: {len(donors_ok)} donors, "
              f"{P.shape[1]} groups")

    shared = P.index.intersection(E.index)
    print(f"\ngenes: primary {P.shape[0]:,}  engineered {E.shape[0]:,}  "
          f"shared {len(shared):,}")
    if len(shared) < 5000:
        raise SystemExit("fewer than 5,000 shared genes; the two annotations "
                         "are too far apart for a direction test")
    P, E = P.loc[shared], E.loc[shared]

    axes, support, by_donor = build_axes(P, Pg, args.origin_primary,
                                         args.donor_col, args.type_col)
    print(f"\naxes from {args.origin_primary} (donors contributing each pair):")
    for t, n in sorted(support.items(), key=lambda kv: -kv[1]):
        print(f"  {t:34s} {n:3d} donors" + ("" if t in axes else "   DROPPED"))
    if not axes:
        raise SystemExit("no axis had enough paired donors")

    if args.origin_engineered not in E.columns:
        raise SystemExit(f"origin {args.origin_engineered!r} not among "
                         f"{list(E.columns)}")
    moves = {c: E[c].to_numpy() - E[args.origin_engineered].to_numpy()
             for c in E.columns if c != args.origin_engineered}
    print(f"\nmovements from {args.origin_engineered!r}: {list(moves)}")

    spaces = gene_spaces(axes)
    rows = []
    rng = np.random.default_rng(0)
    for sname, mask in spaces.items():
        for mname, m in moves.items():
            mm = m[mask]
            for tname, a in axes.items():
                aa = a[mask]
                c = cosine(mm, aa)
                perm = np.array([cosine(rng.permutation(mm), aa)
                                 for _ in range(args.n_perm)])
                rows.append(dict(gene_space=sname, movement=mname, axis=tname,
                                 cosine=c, n_genes=int(mask.sum()),
                                 perm_mean=perm.mean(), perm_sd=perm.std(),
                                 perm_p=float((np.abs(perm) >= abs(c)).mean()),
                                 n_donors=support[tname]))
    df = pd.DataFrame(rows)
    df.to_csv(out / "direction_cosines.csv", index=False)

    for sname in spaces:
        sub = df[df.gene_space == sname]
        piv = sub.pivot(index="movement", columns="axis", values="cosine")
        print(f"\n=== {sname} ({int(sub.n_genes.iloc[0]):,} genes) ===")
        print(piv.round(3).to_string())
        print("  best axis per movement: " + ", ".join(
            f"{m} -> {piv.loc[m].idxmax()} ({piv.loc[m].max():.3f})"
            for m in piv.index))

    print("\nNOT inferential: one line, one run, one differentiation per arm. "
          "The permutation p is a floor on 'this cosine is not zero', not "
          "evidence of biological replication.")
    print(f"\nwrote {out}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
