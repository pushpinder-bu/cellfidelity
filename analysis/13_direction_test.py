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
* **Donor jackknife.** Every axis is a mean over Habermann donors, so every
  cosine inherits whichever donors happened to be in that cohort. Each donor is
  dropped in turn and the whole table rebuilt -- axes, gene spaces and all --
  which answers the only question that matters for a comparison of two cosines:
  would a different handful of donors have ranked them the other way round?
  Trap 19: a difference has no scale until you measure how much two things that
  should not differ actually do.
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
        --restrict-status ILD \\
        --outdir results/private/direction

Writes, into --outdir:

    direction_cosines.csv       every (gene space, movement, axis) cosine with
                                its gene-permutation null
    direction_jackknife.csv.gz  the same table rebuilt once per dropped donor
    direction_stability.csv     per cell: full-fit cosine, leave-one-out range,
                                jackknife SE, folds the axis survived
    direction_gap.csv           per (gene space, movement): the top axis, the
                                runner-up, the gap between them and whether
                                that ranking survives dropping a donor
    direction_pairs.csv         the same for EVERY axis pair, because the pair
                                a claim is about is often not the top two

Runs in seconds on centroids -- a login node, not a queue.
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


def shared_direction(axes: dict, mask: np.ndarray):
    """The common 'away from the origin' direction, as the leading uncentered
    singular vector of the unit-normalised axes, with the fraction of squared
    length it carries. Lived in `analysis/14` until the jackknife needed it;
    `14` imports it from here now."""
    A = np.vstack([axes[t][mask] / np.linalg.norm(axes[t][mask]) for t in axes])
    _, S, Vt = np.linalg.svd(A, full_matrices=False)
    return Vt[0], float(S[0] ** 2 / (S ** 2).sum())


def strip(v: np.ndarray, u: np.ndarray) -> np.ndarray:
    return v - (v @ u) * u


def axis_donors(by_donor: dict, origin: str) -> dict:
    """Which donors actually supply each axis.

    This is what makes the jackknife mean anything. An axis built from three
    donors does not move when a fourth is dropped -- it is not a steadier
    number, the drop simply never touched it -- so folds that drop a
    non-contributing donor are not evidence of stability and must not be
    counted or averaged into a standard error.
    """
    out: dict[str, set] = {}
    for d, types in by_donor.items():
        if origin not in types:
            continue
        for t in types:
            if t != origin:
                out.setdefault(t, set()).add(str(d))
    return out


def axis_table(axes: dict, moves: dict, spaces: dict) -> pd.DataFrame:
    """Every (gene space, movement, axis) cosine, raw and specific.

    `cosine_specific` strips the shared "stop being AT2" direction from both
    sides (trap 15). It is the quantity this project quotes, so it is the one
    the jackknife and the ranking use; the raw cosine travels alongside it
    because the two can disagree about which axis wins.
    """
    rows = []
    for s, mask in spaces.items():
        u, frac = shared_direction(axes, mask)
        sp_axes = {tn: strip(ax[mask], u) for tn, ax in axes.items()}
        for mn, mv in moves.items():
            m, m_sp = mv[mask], strip(mv[mask], u)
            for tn, ax in axes.items():
                rows.append(dict(gene_space=s, movement=mn, axis=tn,
                                 cosine=cosine(m, ax[mask]),
                                 cosine_specific=cosine(m_sp, sp_axes[tn]),
                                 shared_frac=frac))
    return pd.DataFrame(rows)


def jackknife(P, Pg, moves, origin, donor_col, type_col, donors) -> pd.DataFrame:
    """Drop each donor and rebuild everything downstream of it.

    The gene spaces and the shared direction are rebuilt too. All three are
    derived from the axes, so holding any of them fixed would quietly feed the
    dropped donor back in and report a steadier number than the data supports.

    An axis that falls below `min_donors` in a fold is absent from that fold
    rather than imputed.
    """
    folds = []
    for d in donors:
        keep = set(Pg.loc[Pg[donor_col].astype(str) != str(d), "group"])
        Pd = P[[c for c in P.columns if c in keep]]
        axes_d, _, _ = build_axes(Pd, Pg, origin, donor_col, type_col)
        if len(axes_d) < 2:
            continue
        f = axis_table(axes_d, moves, gene_spaces(axes_d))
        f["dropped_donor"] = str(d)
        folds.append(f)
    return pd.concat(folds, ignore_index=True) if folds else pd.DataFrame()


def _informative(jk: pd.DataFrame, donors_by_axis: dict) -> pd.DataFrame:
    """Keep only folds that dropped a donor the axis was actually built from."""
    if jk.empty:
        return jk
    keep = [d in donors_by_axis.get(a, ()) for a, d in
            zip(jk["axis"], jk["dropped_donor"])]
    return jk[keep]


def summarise_jackknife(full: pd.DataFrame, jk: pd.DataFrame,
                        donors_by_axis: dict, col: str) -> pd.DataFrame:
    """Per cell: the full-fit value, the range over *informative* folds, and
    the jackknife standard error over those folds only."""
    k = ["gene_space", "movement", "axis"]
    inf = _informative(jk, donors_by_axis)
    out = full[k + [col]].rename(columns={col: "full"})
    out["n_donors"] = out["axis"].map(lambda a: len(donors_by_axis.get(a, ())))
    if inf.empty:
        out["n_informative"] = 0
        return out
    g = inf.groupby(k)[col]
    agg = pd.DataFrame({"jk_min": g.min(), "jk_max": g.max(),
                        "jk_mean": g.mean(), "n_informative": g.size(),
                        "jk_se": g.apply(lambda x: np.sqrt(
                            (len(x) - 1) / len(x)
                            * float(np.sum((x - x.mean()) ** 2)))
                            if len(x) > 1 else np.nan)}).reset_index()
    out = out.merge(agg, on=k, how="left")
    # an axis no fold could move has no informative folds, not an unknown
    # number of them -- and emphatically not a standard error of zero
    out["n_informative"] = out["n_informative"].fillna(0).astype(int)
    return out


def pair_table(full: pd.DataFrame, jk: pd.DataFrame, donors_by_axis: dict,
               col: str) -> pd.DataFrame:
    """Every axis pair, jackknifed, not just top-versus-runner-up.

    `summarise_gap` ranks globally, so it tests whichever pair happens to come
    first and second. That is often not the pair the claim is about: the iAT1
    row's global runner-up is Transitional AT2, while the sentence being
    defended compares AT1 with KRT5-/KRT17+ -- the two destinations TGF-beta
    ties on. Writing out all pairs means a claim can be checked against the
    folds without rerunning anything or pivoting by hand.
    """
    import itertools
    rows = []
    for (s, mn), sub in full.groupby(["gene_space", "movement"]):
        v = dict(zip(sub["axis"], sub[col]))
        f = jk[(jk.gene_space == s) & (jk.movement == mn)] if len(jk) else None
        piv = (f.pivot_table(index="dropped_donor", columns="axis", values=col)
               if f is not None and len(f) else None)
        for a, b in itertools.combinations(sorted(v), 2):
            r = dict(gene_space=s, movement=mn, axis_a=a, axis_b=b,
                     value_a=float(v[a]), value_b=float(v[b]),
                     gap_full=float(v[a] - v[b]),
                     n_donors_a=len(donors_by_axis.get(a, ())),
                     n_donors_b=len(donors_by_axis.get(b, ())),
                     n_informative=0)
            pool = donors_by_axis.get(a, set()) | donors_by_axis.get(b, set())
            if piv is not None and a in piv.columns and b in piv.columns:
                d = (piv[a] - piv[b]).reindex(sorted(pool)).dropna()
                if len(d):
                    r.update(n_informative=int(len(d)), gap_min=float(d.min()),
                             gap_max=float(d.max()),
                             frac_a_ahead=float((d > 0).mean()),
                             gap_crosses_zero=bool(d.min() <= 0 <= d.max()))
            rows.append(r)
    return pd.DataFrame(rows)


def summarise_gap(full: pd.DataFrame, jk: pd.DataFrame, donors_by_axis: dict,
                  col: str) -> pd.DataFrame:
    """The statistic the claim actually rests on.

    "A real AT2->AT1 differentiation separates the two destinations 4 to 1;
    TGF-beta does not separate them at all" is a claim about a *gap* between
    two cosines, not about either one. So the gap is jackknifed in its own
    right, over the donors supplying *either* of the two axes, holding the
    pair fixed at whichever the full fit ranked first and second.

    `winner_stability` counts how often the top axis keeps its identity, over
    those same folds. A gap between two axes that no dropped donor touches is
    reported with `n_informative = 0` and no range, not as a stable one.
    """
    rows = []
    for (s, mn), sub in full.groupby(["gene_space", "movement"]):
        o = sub.sort_values(col, ascending=False)
        if len(o) < 2:
            continue
        top, run = o.iloc[0]["axis"], o.iloc[1]["axis"]
        r = dict(gene_space=s, movement=mn, top_axis=top, runner_up=run,
                 top=float(o.iloc[0][col]), runner_up_value=float(o.iloc[1][col]),
                 gap_full=float(o.iloc[0][col] - o.iloc[1][col]),
                 n_donors_top=len(donors_by_axis.get(top, ())),
                 n_donors_runner_up=len(donors_by_axis.get(run, ())))
        pool = donors_by_axis.get(top, set()) | donors_by_axis.get(run, set())
        r["n_informative"] = 0
        if len(jk):
            f = jk[(jk.gene_space == s) & (jk.movement == mn)
                   & (jk.dropped_donor.isin(pool))]
            if len(f):
                w = f.loc[f.groupby("dropped_donor")[col].idxmax()]
                r["winner_stability"] = float((w["axis"] == top).mean())
                r["n_informative"] = int(w.shape[0])
                piv = f.pivot_table(index="dropped_donor", columns="axis",
                                    values=col)
                if top in piv.columns and run in piv.columns:
                    d = (piv[top] - piv[run]).dropna()
                    if len(d):
                        r.update(gap_min=float(d.min()), gap_max=float(d.max()),
                                 gap_crosses_zero=bool(d.min() <= 0 <= d.max()))
        rows.append(r)
    return pd.DataFrame(rows)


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
    ap.add_argument("--n-boot", type=int, default=None,
                    help=argparse.SUPPRESS)  # never implemented; see below
    ap.add_argument("--rank-on", default="cosine_specific",
                    choices=["cosine_specific", "cosine"],
                    help="which cosine the ranking and the jackknife use. "
                         "The default strips the shared 'away from AT2' "
                         "direction (trap 15); 'cosine' is the raw one, which "
                         "ranks largely on having left the origin at all.")
    ap.add_argument("--no-jackknife", action="store_true",
                    help="skip the leave-one-donor-out rebuild of the table")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    if args.n_boot is not None:
        raise SystemExit(
            "--n-boot was accepted by every earlier version of this script and "
            "never did anything -- no bootstrap was ever run, and the saved "
            "command lines that pass it produced point estimates. The donor "
            "jackknife replaces it and runs by default; pass --no-jackknife to "
            "skip it. Re-run without --n-boot.")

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
    base = axis_table(axes, moves, spaces)
    donors_by_axis = axis_donors(by_donor, args.origin_primary)

    rng = np.random.default_rng(0)
    perm_rows = []
    for sname, mask in spaces.items():
        u, _ = shared_direction(axes, mask)
        for mname, m in moves.items():
            mm = strip(m[mask], u)
            for tname, a in axes.items():
                aa = strip(a[mask], u)
                c = cosine(mm, aa)
                perm = np.array([cosine(rng.permutation(mm), aa)
                                 for _ in range(args.n_perm)])
                perm_rows.append(dict(
                    gene_space=sname, movement=mname, axis=tname,
                    n_genes=int(mask.sum()), perm_mean=perm.mean(),
                    perm_sd=perm.std(),
                    perm_p=float((np.abs(perm) >= abs(c)).mean()),
                    n_donors=support[tname]))
    df = base.merge(pd.DataFrame(perm_rows),
                    on=["gene_space", "movement", "axis"], how="left")
    df.to_csv(out / "direction_cosines.csv", index=False)

    col = args.rank_on
    print(f"\nranking and jackknifing on {col!r}" +
          ("  (shared 'away from AT2' direction removed -- trap 15)"
           if col == "cosine_specific" else
           "  (RAW cosine: mostly 'did it leave AT2' -- see trap 15)"))
    print("  donors per axis: " + ", ".join(
        f"{t}={len(donors_by_axis.get(t, ()))}"
        for t in sorted(axes, key=lambda t: -len(donors_by_axis.get(t, ())))))

    jk = stab = gap = pd.DataFrame()
    if not args.no_jackknife:
        donors = sorted(by_donor)
        print(f"\njackknife: rebuilding the table {len(donors)} times, one "
              f"dropped donor each. Only the folds that drop a donor the axis "
              f"was built from count.")
        jk = jackknife(P, Pg, moves, args.origin_primary, args.donor_col,
                       args.type_col, donors)
        if jk.empty:
            print("  no fold produced an axis; jackknife skipped")
        else:
            jk.to_csv(out / "direction_jackknife.csv.gz", index=False)
            stab = summarise_jackknife(base, jk, donors_by_axis, col)
            stab.to_csv(out / "direction_stability.csv", index=False)
            gap = summarise_gap(base, jk, donors_by_axis, col)
            gap.to_csv(out / "direction_gap.csv", index=False)
            pair_table(base, jk, donors_by_axis, col).to_csv(
                out / "direction_pairs.csv", index=False)

    for sname in spaces:
        sub = df[df.gene_space == sname]
        piv = sub.pivot(index="movement", columns="axis", values=col)
        print(f"\n=== {sname} ({int(sub.n_genes.iloc[0]):,} genes, "
              f"{col}) ===")
        print(piv.round(3).to_string())
        print("  best axis per movement: " + ", ".join(
            f"{m} -> {piv.loc[m].idxmax()} ({piv.loc[m].max():.3f})"
            for m in piv.index))

    if not gap.empty:
        print("\n=== does the ranking survive dropping a donor? ===")
        for _, r in gap.sort_values(["gene_space", "movement"]).iterrows():
            n = int(r["n_informative"])
            if n < 2:
                print(f"  [{r.gene_space:>13}] {r.movement:<22} "
                      f"{r.top_axis} over {r.runner_up}: gap "
                      f"{r.gap_full:+.3f} -- NOT TESTABLE, {n} informative "
                      f"fold(s) ({r.n_donors_top} and {r.n_donors_runner_up} "
                      f"donors behind the two axes)")
                continue
            flag = "" if r.get("winner_stability", 0) == 1.0 else "   WINNER MOVES"
            if r.get("gap_crosses_zero"):
                flag += "   GAP CROSSES ZERO"
            print(f"  [{r.gene_space:>13}] {r.movement:<22} "
                  f"{r.top_axis} over {r.runner_up}: gap {r.gap_full:+.3f} "
                  f"(jk {r.get('gap_min', float('nan')):+.3f} to "
                  f"{r.get('gap_max', float('nan')):+.3f}) over {n} folds, "
                  f"top axis held in "
                  f"{r.get('winner_stability', float('nan')):.0%}{flag}")
        thin = gap[gap["n_informative"] < 3]
        if len(thin):
            print(f"\n{len(thin)} of {len(gap)} comparisons rest on fewer "
                  f"than three informative folds. A jackknife standard error "
                  f"near zero there means the dropped donors were not in the "
                  f"axis, NOT that the axis is stable.")
        print("\nA gap whose jackknife range crosses zero is not a ranking, "
              "however far apart the two point estimates look.")
        print("The full-fit value can sit outside the leave-one-out range: "
              "each fold is a mean over one donor fewer, so the folds are "
              "shifted as a set. Read jk_min..jk_max as how much the number "
              "moves, not as an interval around it.")

    print("\nNOT inferential: one line, one run, one differentiation per arm. "
          "The permutation p is a floor on 'this cosine is not zero', not "
          "evidence of biological replication.")
    print(f"\nwrote {out}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
