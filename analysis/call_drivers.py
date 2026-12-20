#!/usr/bin/env python3
"""Which genes is an atlas assignment actually based on?

A reviewer's natural question about a figure that says "these cells are
closest to adventitial fibroblasts" is: show me the genes. The call itself is
a vote among the 15 nearest primary neighbours in a HVG+PCA space, so no gene
list is literally the mechanism. What a gene list CAN do is test whether the
call is supported by the biology it names, and that is what this does, from
two sides:

  REFERENCE SIDE  For each atlas population, the genes that define it WITHIN
                  the reference -- mean expression per population, z-scored
                  across populations. This is what the call means.

  QUERY SIDE      For each query population, the genes elevated in the cells
                  carrying a given call against cells of the SAME query
                  population carrying other calls. Same capture, same
                  handling, so no batch term. Descriptive only -- see the
                  compositional caveat below.

  AGREEMENT       Per CELL, a marker score for every atlas population (mean
                  expression of that population's own top markers), z-scored
                  ACROSS POPULATIONS WITHIN THE CELL. Then: of the cells
                  called T, what fraction score highest on T's own markers?
                  One number per (query population, call). This is the thing
                  to quote.

WHY THE AGREEMENT IS A WITHIN-CELL CONTRAST. The obvious version -- are T's
markers higher in cells called T than in other cells of the same population --
is wrong, and a synthetic test caught it. Expression is compositional: a cell
with a dominant programme spends its library on those genes, which depresses
every other gene after CPM normalisation. So cells with NO strong programme
look "elevated" in every other population's markers by arithmetic alone, and
a sink call scores almost as well as a real one (0.60 against 0.85 on a test
built so the answer was known). Scoring each cell against every population and
comparing WITHIN the cell removes the cell's overall scale, and the sink then
separates properly.

Why the agreement number matters here. In the iLM/IPF run the iAT2 epithelium
control -- pure epithelium, scored against a mesenchymal atlas -- is called
"Adventitial" for 48.6% of its cells. A population that is not mesenchyme at
all cannot be adventitial, so that call is acting as a sink for cultured
cells. If the agreement number for Adventitial is low, the honest reading is
that the label names where the cells landed, not what they are.

A low agreement score does NOT mean the figure is wrong. The no-match
category and the Fibrotic calls can be well supported while Adventitial is
not; this reports each call separately for exactly that reason.

Usage:
    python analysis/call_drivers.py \\
        --cells   results/private/fidelity_ilm_ipf_alveolar_bal/composition_ilm_ipf_alveolar_bal_cells.csv \\
        --merged  data/merged_ilm_ipf \\
        --ref-h5ad data/ref_tsukui.h5ad --type-col subtype \\
        --depth 2845 \\
        --tag ilm_ipf --outdir results/private/call_drivers_ilm_ipf
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.io import (downsample_to_common_depth,          # noqa: E402
                             load_engineered, stable_seed)

ANCHOR = "primary (held out)"


def lognorm(M, target=1e4):
    """log1p(CPM-like) on a sparse matrix, without densifying."""
    M = sp.csr_matrix(M, dtype=np.float32)
    tot = np.asarray(M.sum(axis=1)).ravel()
    tot[tot == 0] = 1.0
    M = sp.diags((target / tot).astype(np.float32)) @ M
    M.data = np.log1p(M.data)
    return M.tocsr()



def _standardise(S: pd.DataFrame) -> pd.DataFrame:
    """Marker scores comparable BOTH across cells and across populations.

    Two scales have to come out, and the first version removed only one.

    Per CELL: a cell with more counts, or with one dominant programme, shifts
    every score together. Subtracting the cell's mean across populations
    removes that.

    Per POPULATION: marker sets differ in how highly expressed and how
    variable they are. A small, distinctive population (airway smooth muscle:
    ACTA2, MYH11) has a high-magnitude, high-variance marker set, so its score
    wins the argmax for almost every cell regardless of what the cell is.
    Measured on the Tsukui reference with per-population scaling left in, the
    reference could recover its OWN labels for only 0.9% of adventitial and
    1.7% of fibroblast cells, while ASM scored 98.3% -- the ranking of
    population sizes, not of biology. Standardising each population's score
    across cells removes it.
    """
    S = S.sub(S.mean(axis=1), axis=0)
    return S.sub(S.mean(axis=0), axis=1).div(S.std(axis=0).replace(0, np.nan), axis=1)


def group_mean(M, mask):
    if mask.sum() == 0:
        return np.full(M.shape[1], np.nan, dtype=np.float32)
    return np.asarray(M[mask].mean(axis=0)).ravel()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cells", required=True, help="composition_*_cells.csv")
    ap.add_argument("--merged", required=True, help="merged export the run scored")
    ap.add_argument("--ref-h5ad", required=True)
    ap.add_argument("--type-col", required=True)
    ap.add_argument("--depth", type=int, default=None,
                    help="thin both sides to this UMI/cell. Read it off the "
                         "run's own report; leaving it unset uses the smaller "
                         "median and will NOT match the run.")
    ap.add_argument("--top", type=int, default=25, help="reference markers per population")
    ap.add_argument("--min-cells", type=int, default=50,
                    help="skip a (population, call) with fewer cells than this")
    ap.add_argument("--min-delta", type=float, default=0.10,
                    help="log1p-CPM difference above which a marker counts as elevated")
    ap.add_argument("--min-shared-genes", type=int, default=2000,
                    help="refuse below this many shared genes -- a tiny overlap "
                         "means the wrong reference, not a hard problem")
    ap.add_argument("--tag", default="calls")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    import anndata as ad
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)

    # ---- calls -------------------------------------------------------------
    C = pd.read_csv(args.cells)
    for c in ("cell_id", "population", "consensus", "modal_off_target_label"):
        if c not in C.columns:
            raise SystemExit(f"{args.cells} has no {c!r} column")
    C = C[C["population"] != ANCHOR].copy()
    C["call"] = np.where(C["consensus"] == "ood", "NO MATCH",
                         np.where(C["consensus"] == "on_target", "__TARGET__",
                                  C["modal_off_target_label"].astype(str)))

    # ---- query counts ------------------------------------------------------
    Q, qgenes, qmeta = load_engineered(Path(args.merged))
    qids = np.asarray(qmeta.index).astype(str)
    # The run writes cell_id as "<export>:<barcode>"; the merged export may or
    # may not carry the prefix. Try both, and REFUSE a partial join -- a
    # silently half-matched join would compare the wrong cells and look fine.
    idx = pd.Index(qids)
    hit = idx.isin(C["cell_id"])
    if hit.sum() < 0.99 * len(C):
        alt = pd.Index([f"{p}:{b}" for p, b in
                        zip(qmeta.get("dataset", pd.Series([""] * len(qmeta))), qids)])
        if alt.isin(C["cell_id"]).sum() > hit.sum():
            idx, hit = alt, alt.isin(C["cell_id"])
    if hit.sum() < 0.99 * len(C):
        raise SystemExit(
            f"cell_id join failed: {hit.sum():,} of {len(C):,} call rows matched "
            f"the merged export's barcodes.\n  call ids look like: "
            f"{C['cell_id'].iloc[0]!r}\n  export ids look like: {qids[0]!r}\n"
            f"  These must be the SAME merged export the run scored.")
    pos = pd.Series(np.arange(len(idx)), index=idx)
    C = C[C["cell_id"].isin(pos.index)].copy()
    C["row"] = pos.loc[C["cell_id"]].to_numpy()
    print(f"query: {Q.shape[0]:,} cells, {len(qgenes):,} genes; "
          f"{len(C):,} call rows joined")

    # ---- reference ---------------------------------------------------------
    A = ad.read_h5ad(args.ref_h5ad)
    if args.type_col not in A.obs.columns:
        raise SystemExit(f"{args.ref_h5ad} has no {args.type_col!r}; "
                         f"have {sorted(A.obs.columns)}")
    rlab = A.obs[args.type_col].astype(str).to_numpy()
    rgenes = np.asarray(A.var_names).astype(str)
    R = sp.csr_matrix(A.X)
    print(f"reference: {R.shape[0]:,} cells, {len(rgenes):,} genes, "
          f"{len(np.unique(rlab))} populations")

    shared = np.intersect1d(rgenes, np.asarray(qgenes).astype(str))
    if len(shared) < args.min_shared_genes:
        raise SystemExit(f"only {len(shared):,} shared genes, below "
                         f"--min-shared-genes {args.min_shared_genes:,}; "
                         f"is this the reference the run used?")
    R = R[:, pd.Index(rgenes).get_indexer(shared)]
    Q = sp.csr_matrix(Q)[:, pd.Index(np.asarray(qgenes).astype(str)).get_indexer(shared)]
    print(f"shared gene space: {len(shared):,}")

    thinned, used = downsample_to_common_depth(
        {"reference": np.asarray(R.todense(), dtype=np.float64),
         "query": np.asarray(Q.todense(), dtype=np.float64)},
        target=None if args.depth is None else float(args.depth))
    R = lognorm(sp.csr_matrix(thinned["reference"]))
    Q = lognorm(sp.csr_matrix(thinned["query"]))
    del thinned
    print(f"thinned to {used:,.0f} UMI/cell")

    # ---- reference side: per-population specificity ------------------------
    pops = sorted(set(rlab))
    ref_mean = pd.DataFrame({p: group_mean(R, rlab == p) for p in pops},
                            index=shared)
    mu, sd = ref_mean.mean(axis=1), ref_mean.std(axis=1).replace(0, np.nan)
    ref_z = ref_mean.sub(mu, axis=0).div(sd, axis=0)
    ref_z.to_csv(outdir / f"reference_specificity_{args.tag}.csv")

    markers = {p: ref_z[p].sort_values(ascending=False).head(args.top).index.tolist()
               for p in pops}

    # ---- query side --------------------------------------------------------
    # Per-cell marker score for every atlas population, z-scored across
    # populations WITHIN each cell so the cell's overall scale cancels.
    gpos = {g: i for i, g in enumerate(shared)}
    sc = {}
    for p_ in pops:
        cols = [gpos[m] for m in markers[p_] if m in gpos]
        sc[p_] = np.asarray(Q[:, cols].mean(axis=1)).ravel() if cols else np.zeros(Q.shape[0])
    Zc = _standardise(pd.DataFrame(sc))
    Zc.to_csv(outdir / f"per_cell_population_z_{args.tag}.csv.gz", index=False,
              compression="gzip")

    # CEILING. The same metric on the reference's own cells: of the cells
    # that genuinely ARE population p, what fraction score highest on p's own
    # markers? Without this the query numbers are uninterpretable -- nine
    # mesenchymal populations share most of their biology, so "best of nine"
    # is a hard test and nobody knows what good looks like until it is
    # measured on cells whose label is true by construction.
    scr = {}
    for p_ in pops:
        cols = [gpos[m] for m in markers[p_] if m in gpos]
        scr[p_] = np.asarray(R[:, cols].mean(axis=1)).ravel() if cols else np.zeros(R.shape[0])
    Zr = _standardise(pd.DataFrame(scr))
    best_r = Zr.columns[np.asarray(Zr).argmax(axis=1)]
    ceiling = []
    for p_ in pops:
        m_ = rlab == p_
        ceiling.append({"population": p_, "n_cells": int(m_.sum()),
                        "frac_best_is_self": round(float((best_r[m_] == p_).mean()), 3),
                        "mean_z_for_self": round(float(Zr.loc[m_, p_].mean()), 3),
                        "confused_with": (Zr.loc[m_].drop(columns=[p_]).mean().idxmax()
                                          if len(pops) > 1 else "")})
    CEIL = pd.DataFrame(ceiling)
    CEIL.to_csv(outdir / f"reference_ceiling_{args.tag}.csv", index=False)
    print("\n=== CEILING: the same metric on the reference's own cells ===")
    print(CEIL.to_string(index=False))
    print("  Read every query number against the ceiling for that call, not "
          "against 1.0.")
    med = float(CEIL["frac_best_is_self"].median())
    if med < 0.50:
        print(f"\n  *** STOP. Median ceiling is {med:.3f}. The reference cannot "
              "recover its own\n  *** labels, so nothing below is about the "
              "query cells -- it is about this\n  *** metric. Do not quote any "
              "of it. Fix the metric until the ceiling is high,\n  *** then "
              "look at the query numbers.\n")

    rows, support, drivers = [], [], []
    for P, g in C.groupby("population"):
        for T, gg in g.groupby("call"):
            if len(gg) < args.min_cells or T in ("NO MATCH", "__TARGET__"):
                continue
            if T not in markers:
                continue
            in_call = np.zeros(Q.shape[0], bool); in_call[gg["row"].to_numpy()] = True
            other = np.zeros(Q.shape[0], bool)
            other[g.loc[g["call"] != T, "row"].to_numpy()] = True
            if other.sum() < args.min_cells:
                continue
            m_in, m_out = group_mean(Q, in_call), group_mean(Q, other)
            delta = pd.Series(m_in - m_out, index=shared)

            mk = [m for m in markers[T] if m in delta.index]
            up = [m for m in mk if delta[m] > args.min_delta]
            sub = Zc[in_call]                       # cells x populations, within-cell z
            best = sub.columns[np.asarray(sub).argmax(axis=1)]
            support.append({"population": P, "call": T, "n_in_call": int(in_call.sum()),
                            "n_other": int(other.sum()),
                            # the headline: do these cells actually look most
                            # like the population the call names?
                            "frac_best_is_call": round(float((best == T).mean()), 3),
                            "mean_z_for_call": round(float(sub[T].mean()), 3),
                            "runner_up": (sub.drop(columns=[T]).mean().idxmax()
                                          if sub.shape[1] > 1 else ""),
                            "mean_z_runner_up": round(float(
                                sub.drop(columns=[T]).mean().max()), 3)
                            if sub.shape[1] > 1 else float("nan"),
                            # kept for description, NOT for the headline
                            "n_markers_checked": len(mk),
                            "n_markers_elevated_vs_other_calls": len(up)})
            for m in mk:
                i = gpos[m]
                rows.append({"population": P, "call": T, "gene": m,
                             "ref_z": round(float(ref_z.loc[m, T]), 3),
                             "mean_in_call": round(float(m_in[i]), 4),
                             "mean_other": round(float(m_out[i]), 4),
                             "delta": round(float(delta[m]), 4),
                             "elevated": bool(delta[m] > args.min_delta)})
            top_up = delta.sort_values(ascending=False).head(args.top)
            for gname, d in top_up.items():
                drivers.append({"population": P, "call": T, "gene": gname,
                                "delta": round(float(d), 4),
                                "ref_z_for_this_call": round(float(ref_z.loc[gname, T]), 3),
                                "ref_best_population": ref_z.loc[gname].idxmax()})

    S = pd.DataFrame(support)
    S = S.merge(CEIL[["population", "frac_best_is_self"]]
                .rename(columns={"population": "call",
                                 "frac_best_is_self": "ceiling_for_this_call"}),
                on="call", how="left")
    S["frac_of_ceiling"] = (S["frac_best_is_call"]
                            / S["ceiling_for_this_call"].replace(0, np.nan)).round(3)
    S = S.sort_values(["population", "call"])
    pd.DataFrame(rows).to_csv(outdir / f"call_markers_{args.tag}.csv", index=False)
    pd.DataFrame(drivers).to_csv(outdir / f"call_query_drivers_{args.tag}.csv", index=False)
    S.to_csv(outdir / f"call_support_{args.tag}.csv", index=False)

    print("\n=== is each call supported by the markers of the population it names? ===")
    print(S.to_string(index=False))
    print(f"\n  frac_best_is_call = of the cells carrying this call, the "
          f"fraction whose highest-scoring\n  atlas population (on each "
          f"population's own top {args.top} markers, z-scored across\n"
          "  populations within the cell) IS the population the call names.\n"
          "  Low means the label records where the cells landed, not what "
          "they are.\n"
          "  n_markers_elevated_vs_other_calls is descriptive only: it is "
          "inflated for cells\n  with no dominant programme, which is why it "
          "is not the headline.")
    print(f"\nwrote {outdir}/call_support_{args.tag}.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
