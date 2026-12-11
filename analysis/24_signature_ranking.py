"""Can a library of measured perturbation signatures name the perturbation
behind a direction? A known-answer test, then (only if it passes) a ranking.

    python analysis/24_signature_ranking.py \\
        --primary results/private/centroids_habermann --restrict-status ILD \\
        --engineered results/private/centroids_inhouse --origin-engineered "iAT2s CK+DCI" \\
        --signatures data/signatures/cytosig/signature.centroid \\
        --known-axis "KRT5-/KRT17+=TGFB1,TGFB3" \\
        --known-movement "iAT2s TGFB+DCI=TGFB1,TGFB3" \\
        --missing "iAT1s L+DCI=AT1" --outdir results/private/signature_cytosig

The library
-----------
`--signatures` is a genes x signals table of measured responses. The one this
was written against is CytoSig's (Jiang et al., Nat Methods 2021): 43 cytokines
and growth factors, each a consensus log fold change across many treatment
experiments in many cell types. It is not redistributed here (GPL-3); fetch it
from the authors' repository:

    https://raw.githubusercontent.com/data2intelligence/CytoSig/master/CytoSig/signature.centroid

A cytokine library can name a ligand. It cannot name a transcription factor or
a small molecule, so it can test "TGF-beta" and cannot test "YAP activation".

Scoring
-------
Two scores per signal, over the genes the library and the direction share,
everything standardised:

  marginal   Pearson correlation of the direction with that signal's signature
  joint      the signal's coefficient when the direction is regressed on all
             signatures at once with a ridge penalty (alpha 10,000, CytoSig's
             own default). This is CytoSig's method, reimplemented; it is not
             the CytoSig package.

Many signatures share a generic response (proliferation, stress), so the
marginal score rewards any signal that looks like "a stimulated cell". The
joint score asks what a signal explains that the others do not. **The joint
score is the one the test is judged on.** The marginal travels beside it.

Ranks are reported, not p-values. Genes in one co-expression network are not
independent observations (trap 19, first corollary), so a gene-permutation
p-value here would be far too small and is not computed.

THE TEST, fixed before any result was seen (11 Dec 2026)
---------------------------------------------------------
A known answer PASSES if one of the named signals is in the **top three by
joint score, with positive sign**, and, for a primary axis, stays there in
every leave-one-donor-out fold that removes a donor the axis is built from.

  --known-movement   a dish movement whose perturbation is known because it was
                     applied. This is the positive control for the library and
                     the scoring IN THESE CELLS. If it fails, stop: nothing the
                     library says about these cells is worth reading.
  --known-axis       a primary axis whose driver is established in the
                     literature. Uses public data only.

Top three of 43 is the top 7%. With two named signals the chance of a pass
under a random ordering is about 14%, so one pass is weak evidence and two are
needed before `--missing` is read at all. The script prints the ranking for the
missing direction either way and labels it NOT VALIDATED unless every known
answer passed.

A second kind of library: transcription-factor regulons (added 11 Dec 2026)
---------------------------------------------------------------------------
`--regulons` takes a long table of signed TF -> target edges instead of a
matrix of measured responses. Written against CollecTRI (Mueller-Dott et al.,
NAR 2023; `CollecTRI_regulons.csv`, Zenodo 10.5281/zenodo.8192729, CC BY 4.0;
1,186 TFs, edges +1 or -1). Each TF becomes one column over ALL the direction's
genes -- +1 or -1 at its targets, 0 elsewhere -- and is scored exactly as above.
TFs with fewer than `--min-targets` targets among the shared genes are dropped.

This is a different kind of evidence from a measured response. A regulon is a
list of genes a TF has been reported to regulate, pooled over many cell types
and decades of papers; it says nothing about how strongly, or in which cells.
Regulons also differ enormously in size (a handful of targets to over a
thousand), and a small one is a noisy instrument.

THE TEST for regulons, fixed before any result was seen (11 Dec 2026): pass
`--top 10`. A known answer passes if one of the named TFs is in the **top ten
of all TFs tested by joint score, positive**, in the full fit and in every
informative donor fold. The named sets, from the literature and from what was
put in the dish, not from this data:

    AT2 -> AT1 axis, and the LATS-inhibitor dish movement
        TEAD1, TEAD2, TEAD4, YAP1, WWTR1   (nuclear YAP/TAZ acts through TEADs;
                                            Burgess et al., Cell Stem Cell 2024)
    AT2 -> KRT5-/KRT17+ axis, and the TGF-beta dish movement
        SMAD2, SMAD3, SMAD4

With about 800 TFs tested, five named TFs have roughly a 6% chance of putting
one in the top ten under a random ordering, and three have under 4%.

Stated in advance, because it is the likeliest way this fails: CollecTRI's TEAD
and YAP regulons are small (6 to 25 targets). If the YAP test fails and the
SMAD test passes, the honest conclusion is that this library cannot see YAP,
not that YAP is not there.

A third library: measured pathway responses that include YAP (added 11 Dec 2026)
-------------------------------------------------------------------------------
The regulon test did not pass (results/signature_collectri_habermann), and the
reason given in advance held: a nine-gene list is not an instrument for YAP.
SPEED2 (Rydenfelt et al., NAR 2020) is the same kind of object as CytoSig --
consensus MEASURED responses -- for 16 pathways, and one of them is built from
18 YAP/TAZ perturbation experiments. `scripts/speed2_to_matrix.py` writes it as
a `--signatures` table. Its "Hippo" column is signed so that positive means
YAP/TAZ activity high; see that script.

THE TEST for SPEED2, fixed before any direction was scored against it: pass
`--top 1`. With 16 pathways the named one must be **first by joint score,
positive**, in the full fit and every informative donor fold (chance 1 in 16).

    AT2 -> AT1 axis, and the LATS-inhibitor dish movement     Hippo
    AT2 -> KRT5-/KRT17+ axis, and the TGF-beta dish movement  TGFb

Stated in advance: in the regulon run YAP1 scored third for the KRT5-/KRT17+
axis as well as fifteenth for AT1. If Hippo comes first for BOTH axes, TGFb
fails its test there, and the conclusion is that YAP activity does not tell
AT1 from the aberrant state -- which would itself be worth knowing. No
threshold gets adjusted to rescue either.

What a pass would and would not mean
------------------------------------
It would mean the library can recover a ligand from its transcriptional
footprint in this system. It would not mean a top-ranked ligand for the missing
direction will work: a signature measured in other cell types is being assumed
to transfer, and "points the same way as" is not "causes". The output is a list
of experiments worth considering, ordered, nothing more.
"""
from __future__ import annotations

import argparse
import sys
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
_d13 = import_module("13_direction_test")
load_centroids, build_axes, gene_spaces = _d13.load_centroids, _d13.build_axes, _d13.gene_spaces
shared_direction, strip = _d13.shared_direction, _d13.strip
resolve_status, axis_donors = _d13.resolve_status, _d13.axis_donors

ALPHA = 10_000.0


def as_table(df, **kw) -> str:
    try:
        return df.to_markdown(**kw)
    except ImportError:
        return df.to_string(index=bool(kw.get("index", True)))


def z(v):
    v = np.asarray(v, float)
    s = v.std(axis=0)
    return (v - v.mean(axis=0)) / np.where(s > 0, s, 1.0)


def score(direction: np.ndarray, genes: np.ndarray, S: pd.DataFrame) -> pd.DataFrame:
    """Rank every signal against one direction."""
    idx = pd.Index(genes).get_indexer(S.index)
    ok = idx >= 0
    X = z(S.to_numpy(float)[ok]); y = z(direction[idx[ok]])
    n, k = X.shape
    marg = X.T @ y / n
    beta = np.linalg.solve(X.T @ X + ALPHA * np.eye(k), X.T @ y)
    out = pd.DataFrame({"signal": S.columns, "joint": beta, "marginal": marg, "n_genes": n})
    out["rank_joint"] = (-out["joint"]).rank(method="min").astype(int)
    out["rank_marginal"] = (-out["marginal"]).rank(method="min").astype(int)
    return out.sort_values("rank_joint").reset_index(drop=True)


def parse(items):
    out = {}
    for it in items or []:
        k, v = it.split("=", 1)
        out[k.strip()] = [x.strip() for x in v.split(",") if x.strip()]
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primary", required=True)
    ap.add_argument("--engineered", default=None)
    ap.add_argument("--signatures", default=None, help="genes x signals table of measured responses")
    ap.add_argument("--regulons", default=None, help="long CSV of signed TF->target edges: source,target,weight")
    ap.add_argument("--min-targets", type=int, default=5)
    ap.add_argument("--top", type=int, default=3, help="a known answer passes inside this rank; "
                    "3 for the 43-signal cytokine library, 10 for regulons (see the docstring)")
    ap.add_argument("--primary-slug", default="celltype_Sample_Name")
    ap.add_argument("--engineered-slug", default="orig_ident")
    ap.add_argument("--origin-primary", default="AT2")
    ap.add_argument("--origin-engineered", default=None)
    ap.add_argument("--donor-col", default="Sample_Name")
    ap.add_argument("--type-col", default="celltype")
    ap.add_argument("--restrict-status", default=None)
    ap.add_argument("--control-prefixes", nargs="*", default=["THD", "VUHD"])
    ap.add_argument("--known-axis", action="append", help='"AXIS=SIGNAL[,SIGNAL]"; repeatable')
    ap.add_argument("--known-movement", action="append", help='"GROUP=SIGNAL[,SIGNAL]"; repeatable')
    ap.add_argument("--missing", default=None, help='"GROUP=AXIS": also rank the part of AXIS that GROUP lacks')
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    if bool(args.signatures) == bool(args.regulons):
        raise SystemExit("give exactly one of --signatures or --regulons")
    TOP = args.top
    lib_name = Path(args.signatures or args.regulons).name
    known_axis, known_move = parse(args.known_axis), parse(args.known_movement)
    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)

    P, Pg = load_centroids(Path(args.primary), args.primary_slug)
    if args.restrict_status:
        ok = resolve_status(Pg, args.donor_col, args.restrict_status, args.control_prefixes)
        P = P[[c for c in P.columns if c in set(Pg[Pg[args.donor_col].isin(ok)]["group"])]]
    E = None
    if args.engineered:
        E, _ = load_centroids(Path(args.engineered), args.engineered_slug)
        if args.origin_engineered not in E.columns:
            raise SystemExit(f"--origin-engineered {args.origin_engineered!r} not among {list(E.columns)}")
        shared = P.index.intersection(E.index); P, E = P.loc[shared], E.loc[shared]
    elif known_move or args.missing:
        raise SystemExit("--known-movement and --missing need --engineered")
    genes = np.asarray(P.index).astype(str)
    if args.signatures:
        S = pd.read_csv(args.signatures, sep="\t", index_col=0)
        S = S[~S.index.duplicated()].dropna(how="any")
    else:
        R = pd.read_csv(args.regulons, usecols=["source", "target", "weight"])
        R = R[R["target"].isin(set(genes))].drop_duplicates(["source", "target"])
        n_t = R.groupby("source").size()
        keep = n_t[n_t >= args.min_targets].index
        dropped = sorted(set(n_t.index) - set(keep))
        R = R[R["source"].isin(keep)]
        S = (R.pivot(index="target", columns="source", values="weight")
             .reindex(index=genes).fillna(0.0))            # every gene is a row: non-targets are the background
        pd.DataFrame({"tf": n_t.index, "targets_among_shared_genes": n_t.values,
                      "tested": n_t.index.isin(keep)}).to_csv(out / "regulon_sizes.csv", index=False)
        print(f"regulons: {len(keep)} TFs with >= {args.min_targets} targets among the direction's genes; "
              f"{len(dropped)} dropped as too small")
    for kind, d in (("--known-axis", known_axis), ("--known-movement", known_move)):
        for k, sig in list(d.items()):
            absent = [x for x in sig if x not in S.columns]
            if absent:
                print(f"  NOTE: {kind} {k!r}: {absent} not in the library as tested"
                      + (" (regulon too small or absent)" if args.regulons else ""))
            d[k] = [x for x in sig if x in S.columns]
            if not d[k]:
                raise SystemExit(f"{kind} {k!r}: none of the named signals is in this library. "
                                 "The test cannot be run, which is itself the answer about coverage.")
    print(f"library: {S.shape[1]} signals x {S.shape[0]:,} genes; "
          f"{len(pd.Index(genes).intersection(S.index)):,} shared with the direction's {len(genes):,}")

    def specific(axes):
        mask = gene_spaces(axes)["all_shared"]
        u, _ = shared_direction(axes, mask)
        return u, {t: strip(a, u) for t, a in axes.items()}

    axes, support, by_donor = build_axes(P, Pg, args.origin_primary, args.donor_col, args.type_col)
    u, ax_sp = specific(axes)
    donors_by_axis = axis_donors(by_donor, args.origin_primary)
    moves = ({c: E[c].to_numpy(float) - E[args.origin_engineered].to_numpy(float)
              for c in E.columns if c != args.origin_engineered} if E is not None else {})
    for k in known_axis:
        if k not in axes:
            raise SystemExit(f"--known-axis {k!r} is not a built axis; have {sorted(axes)}")
    for k in known_move:
        if k not in moves:
            raise SystemExit(f"--known-movement {k!r} is not an engineered group; have {sorted(moves)}")

    # ---- every direction, ranked --------------------------------------------
    tables = {}
    for t, v in ax_sp.items():
        tables[("primary axis", t)] = score(v, genes, S)
    for m, v in moves.items():
        tables[("dish movement", m)] = score(v, genes, S)          # the response as applied
    if args.missing:
        grp, axis = [x.strip() for x in args.missing.split("=", 1)]
        a = ax_sp[axis] / np.linalg.norm(ax_sp[axis]); m = strip(moves[grp], u); m = m / np.linalg.norm(m)
        tables[("missing", f"{axis} without {grp}")] = score(a - (a @ m) * m, genes, S)
    allr = pd.concat([t.assign(kind=k[0], direction=k[1]) for k, t in tables.items()], ignore_index=True)
    allr.to_csv(out / "signature_ranks.csv", index=False)

    # ---- the known answers ---------------------------------------------------
    V = []
    for axis, sig in known_axis.items():
        t = tables[("primary axis", axis)].set_index("signal")
        best = min(sig, key=lambda s: t.loc[s, "rank_joint"])
        folds = []
        for d in sorted(donors_by_axis.get(axis, ())):
            keep = set(Pg.loc[Pg[args.donor_col].astype(str) != d, "group"])
            axes_d, _, _ = build_axes(P[[c for c in P.columns if c in keep]], Pg, args.origin_primary,
                                      args.donor_col, args.type_col)
            if axis not in axes_d:
                continue
            _, sp_d = specific(axes_d)
            td = score(sp_d[axis], genes, S).set_index("signal")
            folds.append(min(int(td.loc[s, "rank_joint"]) for s in sig if td.loc[s, "joint"] > 0)
                         if any(td.loc[s, "joint"] > 0 for s in sig) else S.shape[1])
        full_ok = t.loc[best, "rank_joint"] <= TOP and t.loc[best, "joint"] > 0
        V.append(dict(kind="primary axis", direction=axis, expected=" or ".join(sig), best=best,
                      rank_joint=int(t.loc[best, "rank_joint"]), rank_marginal=int(t.loc[best, "rank_marginal"]),
                      sign="+" if t.loc[best, "joint"] > 0 else "-",
                      fold_ranks=" ".join(map(str, folds)) if folds else "no informative folds",
                      verdict="PASS" if full_ok and folds and max(folds) <= TOP else
                              ("PASS (full fit only: axis cannot be jackknifed)" if full_ok and not folds else "FAIL")))
    for grp, sig in known_move.items():
        t = tables[("dish movement", grp)].set_index("signal")
        best = min(sig, key=lambda s: t.loc[s, "rank_joint"])
        okk = t.loc[best, "rank_joint"] <= TOP and t.loc[best, "joint"] > 0
        V.append(dict(kind="dish movement", direction=grp, expected=" or ".join(sig), best=best,
                      rank_joint=int(t.loc[best, "rank_joint"]), rank_marginal=int(t.loc[best, "rank_marginal"]),
                      sign="+" if t.loc[best, "joint"] > 0 else "-", fold_ranks="n/a (one run)",
                      verdict="PASS" if okk else "FAIL"))
    V = pd.DataFrame(V)
    V.to_csv(out / "known_answers.csv", index=False)
    n_pass = int(V["verdict"].str.startswith("PASS").sum()) if len(V) else 0
    validated = len(V) >= 2 and n_pass == len(V)

    # ---- report --------------------------------------------------------------
    n_sig = S.shape[1]
    L = [f"# Signature ranking against {lib_name}\n",
         f"_{n_sig} signals; joint score = ridge coefficient (alpha {ALPHA:,.0f}), marginal = Pearson r; "
         f"a known answer passes in the top {TOP} by joint score with positive sign._\n",
         "## The known answers\n",
         as_table(V, index=False) if len(V) else "_none given_",
         f"\n**{n_pass} of {len(V)} passed.** "
         + ("Every known answer was recovered." if validated else
            "The library has NOT earned a reading of anything it was not told the answer to.")]
    show = ["signal", "joint", "marginal", "rank_joint", "rank_marginal"]
    def block(key, title, note=""):
        t = tables[key]
        return [f"\n### {title}\n", note,
                "Top eight by joint score:\n", as_table(t[show].head(8), index=False, floatfmt=".3f"),
                "\nBottom four:\n", as_table(t[show].tail(4), index=False, floatfmt=".3f")]
    L.append("\n## Rankings behind the test\n")
    for k in known_move:
        L += block(("dish movement", k), f"dish movement: {k}")
    for k in known_axis:
        L += block(("primary axis", k), f"primary axis: {args.origin_primary} -> {k}")
    if args.missing:
        key = [k for k in tables if k[0] == "missing"][0]
        L.append("\n## The missing direction\n")
        L += block(key, key[1],
                   ("" if validated else "**NOT VALIDATED: read as an untested ordering, not as candidates.**\n\n")
                   + "_Positive = a ligand whose measured response points along what the differentiation lacks. "
                     "Negative = one whose response points away from it. Neither is evidence that adding or "
                     "removing it would work._\n")
    # How far the top signal leads the runner-up, for every direction. Where the
    # answer is known and recovered this lead is large; that is the scale against
    # which any other "top hit" has to be read (trap 19).
    lead = pd.DataFrame([dict(kind=k[0], direction=k[1], top=t["signal"].iloc[0], joint=t["joint"].iloc[0],
                              lead_over_second=t["joint"].iloc[0] - t["joint"].iloc[1],
                              known_answer=("yes" if (k[1] in known_axis or k[1] in known_move) else ""),
                              next_two=", ".join(t["signal"].iloc[1:3]))
                         for k, t in tables.items()]).sort_values("lead_over_second", ascending=False)
    lead.to_csv(out / "signature_lead.csv", index=False)
    L.append("\n## How far the top signal leads, in every direction\n")
    L.append("_A direction whose driver is in the library should show one signal clear of the rest. "
             "Compare any other row with the rows marked as known answers before reading its top hit._\n")
    L.append(as_table(lead, index=False, floatfmt=".3f"))
    kn = lead[lead["known_answer"] == "yes"]["lead_over_second"]
    if args.missing and len(kn):
        ml = float(lead[lead["kind"] == "missing"]["lead_over_second"].iloc[0])
        L.append(f"\n**The missing direction's top signal leads by {ml:.3f}; the recovered known answers led by "
                 f"{kn.min():.3f} to {kn.max():.3f}.** "
                 + ("Nothing in this library stands out for it." if ml < 0.5 * kn.min() else
                    "That is in the range of a recovered answer."))
    (out / "signature_ranking.md").write_text("\n".join(L) + "\n")
    print(as_table(V[["kind", "direction", "expected", "best", "rank_joint", "rank_marginal", "sign",
                      "fold_ranks", "verdict"]], index=False) if len(V) else "no known answers given")
    print(f"\n{n_pass} of {len(V)} known answers passed. wrote {out}/signature_ranking.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
