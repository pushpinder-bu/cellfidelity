"""What does a differentiation NOT do, relative to the primary axis it is aiming at?

`analysis/13` answers "which primary destination does this movement point
toward". This asks the next question, for one movement and the destination it
is supposed to reach: of the primary axis, which part does the dish movement
contain, and which part is left over?

    a   primary axis, e.g. AT2 -> AT1, mean of within-donor differences
    m   dish movement, e.g. iAT2 -> iAT1, a within-run difference
    u   the shared "stop being the origin" direction (trap 15), removed from both

With a and m unit vectors after removing u, and c = a . m:

    captured  = c**2                 share of the axis the movement contains
    missing   = a - c*m              the axis with the movement's part taken out
    off_axis  = m - c*a              what the movement does that the axis does not

Why a remainder and not a subtraction of expression values
-----------------------------------------------------------
"Primary AT1 minus iAT1" compares two datasets on two scales, which is traps 11
and 12. Here both sides are differences taken inside one dataset, as in
`analysis/13`, and the two are compared only as directions. The cost is that
`missing` is a direction, not an amount: a gene near the top is one the primary
axis changes strongly and the dish changes little OR in the wrong sense, in
relative terms. It does not say by how many counts the dish falls short.

Three readings that are easy to get wrong, now columns
----------------------------------------------------
* **Short is not flat.** Both vectors are unit length, and the dish movement
  spreads its length over far more genes than the primary axis does. So a gene
  the dish raises strongly still lands in `missing` if the primary axis puts
  proportionally more weight on it. `dish_response` separates "moved
  the right way, proportionally short" from "flat" and "opposite", using the
  dish's own log units, which ARE comparable within the dish.
* **A movement can only lower what the starting population expresses.** If the
  engineered origin barely expresses a gene the primary axis lowers, that part
  of `missing` is about the starting point, not the protocol.
  `origin_expressed` marks it.
* **Ribosomal, mitochondrial and nuclear-retained transcripts** load heavily on
  a primary AT2 -> AT1 axis for reasons that are at least partly about cell
  size and dissociation. `likely_technical` marks them, the report leaves them
  out of the displayed lists, and the headline is recomputed without them so
  the reader can see how much rests on them.

What it cannot tell apart
-------------------------
* **Not induced** from **not detectable**. A gene absent from every engineered
  centroid cannot move. `detected_engineered` marks those; read the missing
  list with that column, not without it.
* **Protocol** from **line** from **run**. One line, one differentiation, one
  capture. Everything here is a property of that one experiment.
* **Biology** from **donor cohort**. The axis is a mean over a handful of
  donors (five, for AT1 in the ILD cohort). The jackknife drops each donor that
  supplies the axis, rebuilds axis, gene space and shared direction, and reports
  how often a gene keeps its place. A gene that is in the top list in the full
  fit and in two folds of five is not a finding (trap 20).

Usage
-----
    python analysis/22_missing_direction.py \\
        --primary results/private/centroids_habermann \\
        --engineered results/private/centroids_inhouse \\
        --origin-engineered "iAT2s CK+DCI" --movement "iAT1s L+DCI" \\
        --axis AT1 --restrict-status ILD --outdir results/private/missing_AT1

numpy and pandas only. Seconds on centroids.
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
shared_direction, strip, cosine = _d13.shared_direction, _d13.strip, _d13.cosine
resolve_status, axis_donors = _d13.resolve_status, _d13.axis_donors

# Hand-picked, for orientation only: the genes a lung biologist would look for
# first. Nothing is computed FROM these lists; they are looked UP in the result.
PANEL_UP = ["AGER", "CAV1", "CAV2", "CLIC5", "RTKN2", "HOPX", "PDPN", "AQP5", "EMP2",
            "SEMA3B", "SPOCK2", "GPRC5A", "KRT7", "VEGFA", "COL4A3", "SCNN1G", "CLDN18",
            "ANKRD29", "GGTLC1", "ST6GALNAC5", "MYRF", "IGFBP7", "ARHGEF26", "SCEL"]
PANEL_DOWN = ["SFTPC", "SFTPB", "SFTPA1", "SFTPA2", "SFTPD", "NAPSA", "LAMP3", "ABCA3",
              "PGC", "SLC34A2", "ETV5", "LPCAT1"]


def as_table(df, **kw) -> str:
    try:
        return df.to_markdown(**kw)
    except ImportError:
        return df.to_string(index=bool(kw.get("index", True)))


def technical(genes) -> np.ndarray:
    g = pd.Series(genes).str.upper()
    return (g.str.match(r"^RP[SL]\d") | g.str.startswith("MT-") | g.isin(["MALAT1", "NEAT1"])).to_numpy()


def unit(v):
    n = np.linalg.norm(v)
    if n == 0:
        raise SystemExit("a zero vector: the movement or the axis is empty in this gene space")
    return v / n


def decompose(axes: dict, moves: dict, axis: str, movement: str, mask: np.ndarray):
    u, shared_frac = shared_direction(axes, mask)
    a = unit(strip(axes[axis][mask], u))
    m = unit(strip(moves[movement][mask], u))
    c = float(a @ m)
    return dict(a=a, m=m, c=c, u=u, shared_frac=shared_frac,
                missing=a - c * m, off_axis=m - c * a,
                raw_cosine=cosine(moves[movement][mask], axes[axis][mask]))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primary", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--primary-slug", default="celltype_Sample_Name")
    ap.add_argument("--engineered-slug", default="orig_ident")
    ap.add_argument("--origin-primary", default="AT2")
    ap.add_argument("--origin-engineered", required=True)
    ap.add_argument("--movement", required=True, help="engineered group that was aiming at --axis")
    ap.add_argument("--axis", required=True, help="primary destination it was aiming at")
    ap.add_argument("--donor-col", default="Sample_Name")
    ap.add_argument("--type-col", default="celltype")
    ap.add_argument("--restrict-status", default=None)
    ap.add_argument("--control-prefixes", nargs="*", default=["THD", "VUHD"])
    ap.add_argument("--top", type=int, default=100, help="size of the lists whose stability is tested")
    ap.add_argument("--detect-floor", type=float, default=0.05,
                    help="a gene whose largest engineered centroid is below this is 'not detected'")
    ap.add_argument("--move-floor", type=float, default=0.25,
                    help="a dish change smaller than this, in log units, is 'flat'; the same "
                         "value decides whether the engineered origin 'expresses' a gene")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    P, Pg = load_centroids(Path(args.primary), args.primary_slug)
    E, _ = load_centroids(Path(args.engineered), args.engineered_slug)
    if args.restrict_status:
        ok = resolve_status(Pg, args.donor_col, args.restrict_status, args.control_prefixes)
        keep = set(Pg[Pg[args.donor_col].isin(ok)]["group"])
        P = P[[c for c in P.columns if c in keep]]
    for name, have in ((args.origin_engineered, E.columns), (args.movement, E.columns)):
        if name not in have:
            raise SystemExit(f"{name!r} is not an engineered group; have {list(have)}")
    shared = P.index.intersection(E.index)
    P, E = P.loc[shared], E.loc[shared]
    genes = np.asarray(shared).astype(str)

    axes, support, by_donor = build_axes(P, Pg, args.origin_primary, args.donor_col, args.type_col)
    if args.axis not in axes:
        raise SystemExit(f"axis {args.axis!r} was not built (donors per axis: {support})")
    moves = {c: E[c].to_numpy(float) - E[args.origin_engineered].to_numpy(float)
             for c in E.columns if c != args.origin_engineered}
    donors = sorted(axis_donors(by_donor, args.origin_primary)[args.axis])
    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)       # before the work (trap 18)

    mask = gene_spaces(axes)["all_shared"]
    full = decompose(axes, moves, args.axis, args.movement, mask)
    print(f"{args.movement}  against  {args.origin_primary} -> {args.axis}   "
          f"({len(genes):,} shared genes, axis from {len(donors)} donors)")
    print(f"  cosine, shared direction removed   {full['c']:.3f}   (raw {full['raw_cosine']:.3f})")
    print(f"  share of the axis the movement contains   {full['c'] ** 2:.1%}")

    # ---- jackknife over the donors that actually supply this axis ----------
    N = args.top
    def tops(d):
        return dict(missing_up=set(np.argsort(-d["missing"])[:N]), missing_down=set(np.argsort(d["missing"])[:N]),
                    off_up=set(np.argsort(-d["off_axis"])[:N]), off_down=set(np.argsort(d["off_axis"])[:N]))
    T = tops(full)
    counts = {k: np.zeros(len(genes), int) for k in T}
    fold_rows, n_folds = [], 0
    for d in donors:
        keep = set(Pg.loc[Pg[args.donor_col].astype(str) != d, "group"])
        axes_d, _, _ = build_axes(P[[c for c in P.columns if c in keep]], Pg, args.origin_primary,
                                  args.donor_col, args.type_col)
        if args.axis not in axes_d:
            fold_rows.append(dict(dropped_donor=d, cosine_specific=np.nan, captured=np.nan,
                                  note="axis falls below 3 donors without this one"))
            continue
        fd = decompose(axes_d, moves, args.axis, args.movement, gene_spaces(axes_d)["all_shared"])
        n_folds += 1
        for k, s in tops(fd).items():
            counts[k][list(s)] += 1
        fold_rows.append(dict(dropped_donor=d, cosine_specific=fd["c"], captured=fd["c"] ** 2,
                              missing_vs_full=cosine(fd["missing"], full["missing"]), note=""))
    folds = pd.DataFrame(fold_rows)

    # ---- the scale: how much of the axis does ONE REAL DONOR contain? -------
    # Trap 19. 19% means nothing until it sits beside what a real primary
    # AT2 -> AT1 difference scores against the same axis built without it. A
    # single donor's difference is noisy (tens of cells), so this is the scale
    # for "one sample against the axis", which is what the dish arm also is.
    tech = technical(genes)

    def held_out(extra=None):
        """Each donor's own difference against the axis built without it."""
        res = {}
        for d in donors:
            own = by_donor[d]
            keep = set(Pg.loc[Pg[args.donor_col].astype(str) != d, "group"])
            axes_d, _, _ = build_axes(P[[c for c in P.columns if c in keep]], Pg, args.origin_primary,
                                      args.donor_col, args.type_col)
            if args.axis not in axes_d or args.axis not in own or args.origin_primary not in own:
                continue
            mk = gene_spaces(axes_d)["all_shared"]
            if extra is not None:
                mk = mk & extra
            u_d, _ = shared_direction(axes_d, mk)
            res[d] = cosine(strip((own[args.axis] - own[args.origin_primary])[mk], u_d),
                            strip(axes_d[args.axis][mk], u_d))
        return res

    ceil = held_out()
    folds["held_out_donor_cosine"] = folds["dropped_donor"].map(ceil)
    folds["held_out_donor_captured"] = folds["held_out_donor_cosine"] ** 2
    folds.to_csv(out / "missing_folds.csv", index=False)
    hc = folds["held_out_donor_captured"].dropna()
    if len(hc):
        print(f"  for scale, one held-out primary donor contains   {hc.min():.1%} to {hc.max():.1%}"
              f"   (median {hc.median():.1%}, {len(hc)} donors)")

    # ---- how much of the headline rests on technical genes? -----------------
    nt = decompose(axes, moves, args.axis, args.movement, mask & ~tech)
    hc_nt = pd.Series(held_out(~tech)) ** 2
    print(f"  without {int(tech.sum())} ribosomal / mitochondrial / nuclear-retained genes:   "
          f"dish {nt['c'] ** 2:.1%}, held-out donor {hc_nt.min():.1%} to {hc_nt.max():.1%}")

    # ---- per-gene table -----------------------------------------------------
    eng_max = E.max(axis=1).to_numpy(float)
    G = pd.DataFrame({
        "gene": genes,
        "primary_delta": axes[args.axis], "dish_delta": moves[args.movement],
        "axis_loading": full["a"], "movement_loading": full["m"],
        "missing": full["missing"], "off_axis": full["off_axis"],
        "detected_engineered": eng_max >= args.detect_floor,
        "likely_technical": tech,
        "engineered_origin": E[args.origin_engineered].to_numpy(float),
        "engineered_arm": E[args.movement].to_numpy(float),
    })
    same = np.sign(G["dish_delta"]) == np.sign(G["primary_delta"])
    G["dish_response"] = np.where(G["dish_delta"].abs() < args.move_floor, "flat",
                                  np.where(same, "right way, short", "opposite"))
    G["origin_expressed"] = G["engineered_origin"] >= args.move_floor
    G["rank_missing_up"] = (-G["missing"]).rank(method="first").astype(int)
    G["rank_missing_down"] = G["missing"].rank(method="first").astype(int)
    for k in counts:
        G[f"folds_in_top_{k}"] = counts[k]
    G.sort_values("missing", ascending=False).to_csv(out / "missing_genes.csv.gz", index=False)

    def stable(kind, col, asc):
        g = G.sort_values(col, ascending=asc).head(N)
        return g, int((g[f"folds_in_top_{kind}"] == n_folds).sum())
    lists = {k: stable(k, c, a) for k, c, a in (("missing_up", "missing", False), ("missing_down", "missing", True),
                                                 ("off_up", "off_axis", False), ("off_down", "off_axis", True))}

    # ---- does anything else in hand point along what is missing? ------------
    u = full["u"]
    rows = []
    for name, vec in (("missing", full["missing"]), ("off_axis", full["off_axis"])):
        for t, ax in axes.items():
            rows.append(dict(component=name, against="primary axis", target=t,
                             cosine=cosine(vec, strip(ax[mask], u)), n_donors=support[t]))
        for mv, v in moves.items():
            rows.append(dict(component=name, against="dish movement", target=mv,
                             cosine=cosine(vec, strip(v[mask], u)), n_donors=np.nan))
    A = pd.DataFrame(rows)
    A.to_csv(out / "missing_alignment.csv", index=False)

    # ---- report -------------------------------------------------------------
    cap = folds["captured"].dropna()
    L = [f"# What `{args.movement}` does not do, against {args.origin_primary} -> {args.axis}\n",
         f"_{len(genes):,} shared genes; axis from {len(donors)} donors"
         + (f" ({args.restrict_status})" if args.restrict_status else "")
         + f"; shared direction carries {full['shared_frac']:.0%} of the axis set and is removed._\n",
         f"- cosine, shared direction removed: **{full['c']:.3f}** (raw {full['raw_cosine']:.3f})",
         f"- share of the axis the movement contains: **{full['c'] ** 2:.1%}**"
         + (f", {cap.min():.1%} to {cap.max():.1%} across {n_folds} leave-one-donor-out folds" if n_folds else ""),
         f"- the missing direction itself is stable: its cosine with the full-fit version is "
         f"{folds['missing_vs_full'].min():.3f} or higher in every fold" if n_folds else "",
         (f"- **for scale:** one real donor's own {args.origin_primary} -> {args.axis} difference, against the "
          f"axis built from the other donors, contains **{hc.min():.1%} to {hc.max():.1%}** "
          f"(median {hc.median():.1%}, {len(hc)} donors). That, not 100%, is what a faithful single "
          "sample looks like here.") if len(hc) else "",
         "\n**This is a direction, not an amount, and it is one line in one differentiation.** "
         "`captured` is the squared cosine of two unit vectors; it is not 'percent AT1'.\n",
         f"- without the {int(tech.sum())} ribosomal, mitochondrial and nuclear-retained genes: dish "
         f"**{nt['c'] ** 2:.1%}**, held-out donor {hc_nt.min():.1%} to {hc_nt.max():.1%} "
         f"(median {hc_nt.median():.1%})",
         f"\n## How many of the top {N} keep their place in all {n_folds} folds\n"]
    L.append(as_table(pd.DataFrame([
        dict(list=k, meaning=m, stable_in_every_fold=lists[k][1],
             likely_technical=int(lists[k][0]["likely_technical"].sum()),
             not_detected_in_dish=int((~lists[k][0]["detected_engineered"]).sum()))
        for k, m in (("missing_up", "primary raises it, the dish does not (relatively)"),
                     ("missing_down", "primary lowers it, the dish does not"),
                     ("off_up", "the dish raises it, the primary axis does not"),
                     ("off_down", "the dish lowers it, the primary axis does not"))]), index=False))

    show = ["gene", "primary_delta", "dish_delta", "engineered_origin", "engineered_arm"]
    note = ("_Stable in every fold, technical genes left out. Deltas are in each dataset's own "
            "log-normalised units and are NOT comparable across the two columns._\n")
    def block(title, g, extra_note=""):
        return [f"\n### {title} ({len(g)})\n", extra_note, as_table(g[show].head(20), index=False, floatfmt=".3f")
                if len(g) else "_none_"]
    def stable_rows(k):
        g = lists[k][0]
        return g[(g[f"folds_in_top_{k}"] == n_folds) & ~g["likely_technical"]]

    up = stable_rows("missing_up")
    L += ["\n## Missing, up: the primary axis raises these\n", note]
    L += block("flat or opposite in the dish: not induced", up[up["dish_response"] != "right way, short"])
    L += block("induced, but proportionally short", up[up["dish_response"] == "right way, short"],
               "_The dish does raise these. They are here because the primary axis is concentrated on "
               "them and the dish movement is spread over many more genes._\n")
    dn = stable_rows("missing_down")
    L += ["\n## Missing, down: the primary axis lowers these\n", note]
    L += block("barely expressed at the engineered starting point: nothing to lower",
               dn[~dn["origin_expressed"]],
               "_This part is about where the differentiation STARTS, not what the protocol does._\n")
    L += block("expressed at the start and not lowered", dn[dn["origin_expressed"]])
    L += ["\n## Off-axis: what the dish does that the primary axis does not\n", note]
    L += block("raised in the dish", stable_rows("off_up"))
    L += block("lowered in the dish", stable_rows("off_down"))

    show2 = show + ["dish_response", "rank_missing_up", "rank_missing_down"]
    L += ["\n## The genes a lung biologist would look for first\n",
          "_Hand-picked; looked up in the result, not used to compute it._\n"]
    for name, panel in (("expected up in AT1", PANEL_UP), ("expected down from AT2", PANEL_DOWN)):
        g = G[G["gene"].isin(panel)].sort_values("dish_delta", ascending=(name.startswith("expected down")))
        L += [f"\n**{name}**\n", as_table(g[show2], index=False, floatfmt=".3f")]
        L += [f"\n_{(g['dish_response'] == 'right way, short').sum()} of {len(g)} move the right way by at "
              f"least {args.move_floor} log units; {(g['dish_response'] == 'flat').sum()} are flat; "
              f"{(g['dish_response'] == 'opposite').sum()} go the other way._"]

    W = A.pivot(index=["against", "target"], columns="component", values="cosine").reset_index()
    W = W.merge(A.drop_duplicates(["against", "target"])[["against", "target", "n_donors"]], on=["against", "target"])
    W = W[~((W["against"] == "dish movement") & (W["target"] == args.movement))
          & ~((W["against"] == "primary axis") & (W["target"] == args.axis))]
    L += ["\n## Does anything else in hand point along what is missing?\n",
          "_Cosine of each component with the other primary axes and the other dish movements, "
          "shared direction removed. A positive `missing` against a dish movement means that "
          "perturbation moves cells partly along what this one lacks. Axes built from three donors "
          "cannot be jackknifed; treat those rows as suggestive._\n",
          as_table(W.sort_values(["against", "missing"], ascending=[True, False])
                   [["against", "target", "n_donors", "missing", "off_axis"]], index=False, floatfmt=".3f")]
    (out / "missing_direction.md").write_text("\n".join(x for x in L if x != "") + "\n")
    print(f"  top-{N} lists stable in all {n_folds} folds: "
          + ", ".join(f"{k} {v[1]}" for k, v in lists.items()))
    print(f"\nwrote {out}/missing_direction.md and three tables")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
