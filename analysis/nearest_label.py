"""Which reference labels do a population's nearest reference cells carry?

    python analysis/nearest_label.py --h5ad REF.h5ad \
        --cell-type-col new_celltype --broad-col broad_celltype --study-col donor \
        --focus "tip|stalk|AT2|AT1" --ref-id-col gene_ids \
        --engineered data/merged_panel_ann --downsample 3000 \
        --tag fetal --outdir results/private/nearest_label_fetal

THIS IS NOT A FIDELITY SCORE. It is label transfer: descriptive, uncalibrated,
with no null and no gate. It exists for references that cannot carry the
calibrated analysis. The He 2022 fetal lung atlas is the case in point: 382
AT2 cells, 211 of them from one donor, and no distal label with more than two
donors above 100 cells, so there is nothing to build a leave-one-donor-out
null from. What such a reference can still say is which of its labels a
query cell's neighbours carry.

What keeps it honest
--------------------
* **The reference is tested on itself first.** Every donor is held out in
  turn and its cells are labelled from the other donors. A label the
  reference cannot recover in its own held-out donors cannot be read in a
  query either, and the report says so per label, above the query table.
* **Equal label sizes.** Each label contributes at most --per-donor cells per
  donor and --per-label cells in all. A vote over neighbours is biased toward
  whichever label has more cells in the reference; this project measured
  that bias at 8:1 with unequal caps.
* **One depth.** Reference and query cells are thinned to one depth with the
  same per-name seeds as the main pipeline.
* **The representation is learned on the reference only**, as everywhere else.
* **Distance is reported beside the vote.** A cell always has nearest
  neighbours, however far away they are. `dist_ratio` is the population's
  median neighbour distance over that of the reference's own held-out cells;
  far above 1, the labels describe the least-bad match, not a match.

Labels: cells whose --cell-type-col matches --focus keep that fine label;
all others take their --broad-col label, so the table has a handful of fine
labels of interest and a coarse description of everything else.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellfidelity.embeddings import HVGPCA  # noqa: E402
from cellfidelity.io import as_table, downsample_to_common_depth, load_engineered, stable_seed  # noqa: E402

MIN_RECALL = 0.6


def sample_reference(obs: pd.DataFrame, label: np.ndarray, donor: np.ndarray,
                     per_donor: int, per_label: int, min_cells: int, seed: int) -> np.ndarray:
    """Row positions: at most per_donor per (label, donor), then per_label per label."""
    keep = []
    for lab in sorted(set(label)):
        rows = []
        for d in sorted(set(donor[label == lab])):
            idx = np.flatnonzero((label == lab) & (donor == d))
            rng = np.random.default_rng([seed, stable_seed(f"{lab}|{d}")])
            rows.append(rng.choice(idx, min(per_donor, len(idx)), replace=False))
        rows = np.concatenate(rows)
        if len(rows) > per_label:
            rng = np.random.default_rng([seed, stable_seed(f"{lab}|cap")])
            rows = rng.choice(rows, per_label, replace=False)
        if len(rows) < min_cells:
            print(f"  dropping label {lab!r}: only {len(rows)} cells")
            continue
        keep.append(rows)
    return np.sort(np.concatenate(keep))


def vote(emb_ref, lab_ref, labels, emb_q, k):
    """Per query cell: share of its k nearest reference cells carrying each label,
    and the mean distance to them."""
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=min(k, len(emb_ref))).fit(emb_ref)
    dist, idx = nn.kneighbors(emb_q)
    code = pd.Categorical(lab_ref, categories=labels).codes
    V = np.zeros((len(emb_q), len(labels)))
    for j in range(idx.shape[1]):
        np.add.at(V, (np.arange(len(emb_q)), code[idx[:, j]]), 1.0)
    return V / idx.shape[1], dist.mean(axis=1)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--cell-type-col", required=True)
    ap.add_argument("--study-col", required=True)
    ap.add_argument("--broad-col", default=None)
    ap.add_argument("--focus", default=None, help="regex; matching fine labels are kept as they are")
    ap.add_argument("--ref-id-col", default=None, help="var column of Ensembl ids, to match genes by id")
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--population-col", default="population")
    ap.add_argument("--per-donor", type=int, default=200)
    ap.add_argument("--per-label", type=int, default=600)
    ap.add_argument("--min-label-cells", type=int, default=80)
    ap.add_argument("--n-eval", type=int, default=800)
    ap.add_argument("--downsample", type=float, default=3000.0)
    ap.add_argument("--k", type=int, default=25)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    ap.add_argument("--pca-components", type=int, default=50)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="nearest_label")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    import anndata as ad
    import scipy.sparse as sp

    # ---- reference ---------------------------------------------------------
    A = ad.read_h5ad(args.h5ad, backed="r")
    obs = A.obs
    for c in filter(None, (args.cell_type_col, args.study_col, args.broad_col)):
        if c not in obs.columns:
            raise SystemExit(f"no obs column {c!r}; have {sorted(obs.columns)}")
    fine = obs[args.cell_type_col].astype(str).to_numpy()
    donor = obs[args.study_col].astype(str).to_numpy()
    if args.broad_col:
        label = obs[args.broad_col].astype(str).to_numpy().copy()
        if args.focus:
            m = pd.Series(fine).str.contains(args.focus, case=False, regex=True).to_numpy()
            label[m] = fine[m]
    else:
        label = fine.copy()
    ok = ~pd.Series(label).str.lower().isin(["nan", "none", ""]).to_numpy()
    label[~ok] = "__drop__"
    rows = sample_reference(obs, label, donor, args.per_donor, args.per_label,
                            args.min_label_cells, args.seed)
    rows = rows[label[rows] != "__drop__"]
    ref_lab, ref_don = label[rows], donor[rows]
    sub = A[rows].to_memory()
    X = sub.X
    if not np.allclose(X.data[:20000] if sp.issparse(X) else np.asarray(X).ravel()[:20000],
                       np.round(X.data[:20000] if sp.issparse(X) else np.asarray(X).ravel()[:20000])):
        if sub.raw is None:
            raise SystemExit("the reference's X is not whole numbers and it has no raw: "
                             "it cannot be depth-matched")
        X = sub.raw.X
    X = sp.csr_matrix(X)
    var = A.var
    labels = sorted(set(ref_lab))
    print(f"reference: {len(rows):,} cells, {len(labels)} labels, {len(set(ref_don))} donors")
    print(pd.crosstab(pd.Series(ref_lab, name="label"), pd.Series(ref_don, name="donor"))
          .assign(cells=lambda t: t.sum(axis=1)).to_string())

    # ---- genes -------------------------------------------------------------
    eng = Path(args.engineered)
    M, genes, meta = load_engineered(eng)
    uni = eng / "gene_universe.tsv"
    if args.ref_id_col and uni.exists():
        if args.ref_id_col not in var.columns:
            raise SystemExit(f"no var column {args.ref_id_col!r}; have {list(var.columns)}")
        u = pd.read_csv(uni, sep="\t")
        if list(u["symbol"].astype(str)) != list(map(str, genes)):
            raise SystemExit(f"{uni} does not line up with features.tsv")
        eng_key, ref_key, how = u["id"].astype(str).to_numpy(), var[args.ref_id_col].astype(str).to_numpy(), "Ensembl id"
    else:
        eng_key = np.asarray(genes, dtype=str)
        ref_key = (var["feature_name"].astype(str).to_numpy() if "feature_name" in var.columns
                   else var.index.astype(str).to_numpy())
        how = "symbol"
    e = pd.Series(np.arange(len(eng_key)), index=eng_key); e = e[~e.index.duplicated(keep=False)]
    r = pd.Series(np.arange(len(ref_key)), index=ref_key); r = r[~r.index.duplicated(keep=False)]
    shared = e.index.intersection(r.index)
    ei, ri = e[shared].to_numpy(), r[shared].to_numpy()
    cap_e = float(M[:, ei].sum() / max(M.sum(), 1)); cap_r = float(X[:, ri].sum() / max(X.sum(), 1))
    print(f"\ngenes matched by {how}: reference {len(ref_key):,}, engineered {len(eng_key):,}, shared {len(shared):,}")
    print(f"  counts on shared genes: reference {cap_r:.1%}, engineered {cap_e:.1%}")
    if len(shared) < 8000:
        raise SystemExit("fewer than 8,000 shared genes")
    R = np.asarray(X[:, ri].todense(), dtype=np.float64)

    # ---- query populations --------------------------------------------------
    pop = meta[args.population_col].astype(str).to_numpy()
    M = sp.csr_matrix(M)
    packs, ids = {}, {}
    cell_ids = (meta["cell_id"].astype(str).to_numpy() if "cell_id" in meta.columns
                else np.asarray(meta.index).astype(str))
    for p in pd.unique(pop):
        idx = np.flatnonzero(pop == p)
        if len(idx) < 50:
            print(f"  skipping {p}: only {len(idx)} cells")
            continue
        rng = np.random.default_rng([args.seed, stable_seed(p)])
        idx = np.sort(rng.choice(idx, min(args.n_eval, len(idx)), replace=False))
        packs[p] = np.asarray(M[idx][:, ei].todense(), dtype=np.float64)
        ids[p] = cell_ids[idx]
    del M
    meds = {"reference": float(np.median(R.sum(axis=1))), **{p: float(np.median(v.sum(axis=1))) for p, v in packs.items()}}
    depth = min(args.downsample, *meds.values())
    low = min(meds, key=meds.get)
    print(f"\ndepth: asked {args.downsample:,.0f}; lowest median is {meds[low]:,.0f} ({low}); using {depth:,.0f}")
    R = downsample_to_common_depth({"reference": R}, target=depth, random_state=args.seed)[0]["reference"]
    for p in list(packs):
        packs[p] = downsample_to_common_depth({p: packs[p]}, target=depth, random_state=args.seed)[0][p]

    mk = lambda: HVGPCA(n_components=args.pca_components, n_top_genes=args.n_top_genes)  # noqa: E731

    # ---- 1. can the reference recover its own labels in held-out donors? ----
    pred, dist_ho = np.full(len(rows), "", dtype=object), np.full(len(rows), np.nan)
    for d in sorted(set(ref_don)):
        ho = ref_don == d
        tr = ~ho
        if ho.sum() < 10 or len(set(ref_lab[tr])) < 2:
            continue
        E = mk().fit(R[tr])
        V, dd = vote(E.transform(R[tr]), ref_lab[tr], labels, E.transform(R[ho]), args.k)
        pred[ho] = np.asarray(labels)[V.argmax(axis=1)]
        dist_ho[ho] = dd
    done = pred != ""
    conf = pd.crosstab(pd.Series(ref_lab[done], name="true label"), pd.Series(pred[done], name="called"))
    check = pd.DataFrame({"n_held_out": conf.sum(axis=1)})
    check["recall"] = [conf.loc[l, l] / conf.loc[l].sum() if l in conf.columns else 0.0 for l in conf.index]
    check["precision"] = [conf.loc[l, l] / conf[l].sum() if l in conf.columns and conf[l].sum() else np.nan
                          for l in conf.index]
    check["most_often_called"] = [conf.loc[l].idxmax() for l in conf.index]
    check["readable"] = check["recall"] >= MIN_RECALL
    d_ref = float(np.nanmedian(dist_ho))
    print("\nreference check, donors held out one at a time:")
    print(check.round(3).to_string())
    unread = list(check.index[~check["readable"]]) + [l for l in labels if l not in check.index]

    # ---- 2. the query -------------------------------------------------------
    E = mk().fit(R)
    emb_ref = E.transform(R)
    out, per_cell = [], []
    for p, Q in packs.items():
        V, dd = vote(emb_ref, ref_lab, labels, E.transform(Q), args.k)
        # One row per scored cell, so a vote can be split afterwards by anything
        # known about the cell. Needed at once: the fetal stage call tracked the
        # share of cycling cells across cultures (Spearman -0.76), and only a
        # within-culture split can say whether it reads stage or cell cycle.
        pc = pd.DataFrame(np.round(V, 4), columns=[f"vote:{l}" for l in labels])
        pc.insert(0, "dist_ratio", np.round(dd / d_ref, 4))
        pc.insert(0, "called", np.asarray(labels)[V.argmax(axis=1)])
        pc.insert(0, "population", p)
        pc.insert(0, "cell_id", ids[p])
        per_cell.append(pc)
        hard = pd.Series(np.asarray(labels)[V.argmax(axis=1)]).value_counts(normalize=True)
        row = {"population": p, "n_cells": len(Q), "dist_ratio": float(np.median(dd) / d_ref),
               "top_label": labels[int(V.mean(axis=0).argmax())]}
        row.update({f"vote:{l}": float(V[:, j].mean()) for j, l in enumerate(labels)})
        row.update({f"called:{l}": float(hard.get(l, 0.0)) for l in labels})
        out.append(row)
    T = pd.DataFrame(out).set_index("population")

    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    T.to_csv(outdir / f"nearest_label_{args.tag}.csv")
    pd.concat(per_cell, ignore_index=True).to_csv(
        outdir / f"nearest_label_{args.tag}_cells.csv.gz", index=False)
    check.to_csv(outdir / f"nearest_label_{args.tag}_reference_check.csv")
    conf.to_csv(outdir / f"nearest_label_{args.tag}_reference_confusion.csv")
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                                text=True, cwd=Path(__file__).resolve().parents[1]).stdout.strip()
    except Exception:
        commit = "unknown"
    focus = [l for l in labels if args.focus and re.search(args.focus, l, re.I)] or labels
    cols = [f"vote:{l}" for l in focus]
    S = (100 * T[cols]).round(1); S.columns = focus
    S["everything else"] = (100 * (1 - T[cols].sum(axis=1))).round(1)
    S["dist_ratio"] = T["dist_ratio"].round(2)
    md = [f"# Nearest reference labels — {args.tag}", "",
          "**Label transfer, not a fidelity score: no null, no gate, no calibration.**", "",
          f"_Reference {args.h5ad} ({len(rows):,} cells, {len(labels)} labels, at most {args.per_donor} per donor and "
          f"{args.per_label} per label); query {args.engineered}; genes matched by {how} ({len(shared):,}); "
          f"depth {depth:,.0f}; k = {args.k}; commit {commit or 'unknown'}_", ""]
    if unread:
        md += ["## STOP before reading the table", "",
               f"The reference does not recover these labels in its own held-out donors (recall below {MIN_RECALL:.0%}): "
               f"**{', '.join(map(str, unread))}**. A query vote for one of them, or the absence of one, cannot be interpreted.", ""]
    md += ["## Reference check (each donor held out in turn)", "", as_table(check.round(3)), "",
           "## Query: mean share of the nearest reference cells carrying each label (%)", "",
           "`dist_ratio`: median neighbour distance relative to the reference's own held-out cells. "
           "Well above 1 means the labels describe the least-bad match.", "", as_table(S), ""]
    (outdir / f"nearest_label_{args.tag}.md").write_text("\n".join(md))
    print("\nquery, mean neighbour share per label (%):")
    print(S.to_string())
    if unread:
        print(f"\nSTOP: not readable in the reference's own held-out donors: {unread}")
    print(f"\nwrote {outdir}/nearest_label_{args.tag}.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
