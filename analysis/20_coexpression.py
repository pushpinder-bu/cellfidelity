"""Preserved co-expression in lung: does an engineered AT2 cell keep its partners?

The second axis of the profile. `analysis/06` asks where a cell sits; this asks
whether its genes still travel together. Correlation structure is a property of
the query alone -- no shared embedding, no integration, no reference-density
term -- so it sidesteps the traps that a distance inherits, and `tests/
test_coexpression.py` shows a per-gene efficiency shift of three to four fold
moves it by less than 0.05.

Prior art is explicit (`REFERENCES.md`): Werner & Gillis, *PLoS Biol* 2024
published the measurement and the leave-one-dataset-out null for **neural**
organoids. Lung is open, and so is the confound they report and do not remove.

Four things this run does that the published version does not
--------------------------------------------------------------
1. **Locates the knee before trusting any score.** Preservation saturates with
   cell count; below the knee a network is mostly sampling noise and preserves
   less whatever the biology. The sweep is run on *this* reference rather than
   assumed from synthetic data, because where the knee sits depends on how
   strong the real structure is.
2. **Equalises cell count and sequencing depth** across every population, and
   refuses to proceed if that would push everything under the knee.
3. **Fixes the gene universe on the reference**, once, before anything is
   scored. A gene set that moves with the query is trap 11 in another costume.
4. **Reports per gene set, not as one number.** Seok 2013 and Takao 2015 drew
   opposite conclusions from one dataset by correlating different genes
   (`STRATEGY.md`); a single preservation score is exactly that manipulable.

Reading the output
------------------
`auroc` is the mean over genes of "do this gene's reference partners rank
highly in the query". 0.5 is no relationship, not half right. `percentile` is
its position in the leave-one-study-out null -- 0.5 means indistinguishable
from a genuine primary study the reference has never seen, which is the same
reading as everywhere else in this repository.

Usage
-----
    python analysis/20_coexpression.py \\
        --h5ad /path/hlca_core_healthy.h5ad \\
        --engineered data/merged_iat2 \\
        --outdir results/coexpression_AT2
"""
from __future__ import annotations

import argparse
import itertools
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.coexpression import (coexpression_network,  # noqa: E402
                                       equalise, preserved_auroc)
from cellfidelity.io import (LINEAGE_PATTERNS, downsample_to_common_depth,  # noqa: E402
                             harmonise, load_engineered, load_reference,
                             stable_seed)

# The same panels analysis/12 scores, so the two readouts can be set beside
# each other gene set by gene set rather than only in aggregate.
PANELS = {
    "AT2_identity": ["SFTPC", "SFTPB", "SFTPA1", "NAPSA", "LAMP3", "ABCA3", "PGC"],
    "proliferating": ["MKI67", "TOP2A", "CCNB1", "UBE2C", "CDK1", "CENPF", "PCNA"],
    "glycolysis_hypoxia": ["VEGFA", "SLC2A1", "LDHA", "PGK1", "BNIP3"],
    "EMT_mesenchymal": ["VIM", "COL1A1", "FN1", "ACTA2", "SPARC"],
    "stress_ISR": ["DDIT3", "ATF3", "ATF4", "HSPA5", "XBP1", "TRIB3"],
}


def dense(M) -> np.ndarray:
    return np.asarray(M.todense() if hasattr(M, "todense") else M,
                      dtype=np.float64)


def hvg_universe(X: np.ndarray, genes: np.ndarray, n: int,
                 must_keep: set[str]) -> np.ndarray:
    """Top-variance genes of the *reference*, plus every panel gene present.

    Fixed once, on the reference, and reused for every population. A universe
    recomputed per population would make each query's score depend on its own
    gene selection -- the same mistake trap 11 records for the reference.
    """
    lx = np.log1p(X / np.maximum(X.sum(axis=1, keepdims=True), 1) * 1e4)
    v = lx.var(axis=0)
    keep = set(np.argsort(v)[::-1][:n].tolist())
    keep |= {i for i, g in enumerate(genes) if g in must_keep}
    return np.array(sorted(keep))


def consensus(nets: list[np.ndarray]) -> np.ndarray:
    """Mean network across studies. A gene dead in every study is all-NaN and
    stays NaN -- `preserved_auroc` skips it rather than scoring it as
    'correctly predicted to be unrelated to everything'."""
    stack = np.stack(nets)
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Mean of empty slice")
        return np.nanmean(stack, axis=0)


def saturation_sweep(X: np.ndarray, ladder, ref_net, rng, n_rep=3):
    """Preservation against cell count, measured on this reference."""
    rows = []
    for n in ladder:
        if n > len(X):
            continue
        for r in range(n_rep):
            sub = X[rng.choice(len(X), n, replace=False)]
            rows.append({"n_cells": n, "rep": r,
                         "auroc": preserved_auroc(coexpression_network(sub),
                                                  ref_net)})
    return pd.DataFrame(rows)


def find_knee(sweep: pd.DataFrame, tol: float = 0.01):
    """Smallest cell count within `tol` of the plateau, and whether there *is*
    a plateau.

    If the curve is still climbing at the largest ladder point there is no
    knee, and reporting one would invent a reassurance the data does not
    support -- every score in that run sits in the noisy regime and the
    comparison is partly a comparison of cell counts.
    """
    med = sweep.groupby("n_cells")["auroc"].median()
    if len(med) < 2:
        return int(med.index.max()), False
    saturated = bool((med.iloc[-1] - med.iloc[-2]) < tol)
    ok = med[med >= med.iloc[-1] - tol]
    return (int(ok.index.min()) if len(ok) else int(med.index.max())), saturated


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--lineage", default="AT2", choices=sorted(LINEAGE_PATTERNS))
    ap.add_argument("--cell-type-col", default="ann_level_3")
    ap.add_argument("--study-col", default="study")
    ap.add_argument("--population-col", default="population")
    ap.add_argument("--ref-gene-col", default=None)
    ap.add_argument("--max-per-study", type=int, default=4000)
    ap.add_argument("--min-per-study", type=int, default=100)
    ap.add_argument("--min-overlap", type=int, default=5000)
    ap.add_argument("--n-genes", type=int, default=1500)
    ap.add_argument("--k-partners", type=int, default=10)
    ap.add_argument("--downsample", default="auto")
    ap.add_argument("--ladder", nargs="*", default=[],
                    help="populations in order, e.g. fresh cultured iAEC2. "
                         "Each consecutive pair is a step, and each step is "
                         "referenced to how much two genuine primary sources "
                         "differ from each other on the same statistic. "
                         "Without that reference a step has no scale: two "
                         "arbitrary primary lung studies disagree on about "
                         "64% of genes, so a step at 56% is less than the "
                         "background and a step at 65% is the background.")
    ap.add_argument("--primary-arms", nargs="*", default=[],
                    help="populations in the engineered export that are "
                         "genuinely primary. They join the null as sources "
                         "rather than being scored as queries -- without at "
                         "least one, the null is built entirely from studies "
                         "that share a processing pipeline and the percentile "
                         "measures atlas membership as much as primary-ness.")
    ap.add_argument("--split-primary-by", default=None, metavar="COL",
                    help="split each --primary-arms population on this "
                         "metadata column (e.g. donor), so one external "
                         "primary dataset contributes several null sources "
                         "instead of one. The lower tail of the null is "
                         "otherwise a single point.")
    ap.add_argument("--min-source-cells", type=int, default=400,
                    help="a split that leaves a source below this is not "
                         "taken; a null point from too few cells is noise")
    ap.add_argument("--drop-below", type=int, default=None,
                    help="drop populations with fewer cells than this before "
                         "equalising, instead of dragging every population "
                         "down to the smallest one")
    ap.add_argument("--min-cells", type=int, default=None,
                    help="floor for equalise(); defaults to the measured knee")
    ap.add_argument("--random-state", type=int, default=0)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.random_state)

    ref_M, ref_var, ref_study = load_reference(
        a.h5ad, a.cell_type_col, a.study_col, a.max_per_study,
        a.min_per_study, LINEAGE_PATTERNS[a.lineage])
    eng_M, eng_genes, meta = load_engineered(Path(a.engineered))
    ref_M, eng_M, shared = harmonise(ref_M, ref_var, eng_M, eng_genes,
                                     a.ref_gene_col, a.min_overlap)
    print(f"\nshared genes: {len(shared):,}")

    popcol = meta[a.population_col].astype(str)
    pops, primary_expanded = {}, set()
    for p in pd.unique(popcol):
        m = (popcol == p).values
        if p in a.primary_arms and a.split_primary_by:
            if a.split_primary_by not in meta.columns:
                raise SystemExit(f"--split-primary-by {a.split_primary_by!r} "
                                 f"is not a column of the export. Present: "
                                 f"{sorted(meta.columns)}")
            sub = meta.loc[m, a.split_primary_by].astype(str)
            parts = {f"{p}|{v}": dense(eng_M[m][(sub == v).values])
                     for v in pd.unique(sub)}
            small = {k: len(v) for k, v in parts.items()
                     if len(v) < a.min_source_cells}
            if small:
                print(f"  not splitting {p}: {small} would be below "
                      f"--min-source-cells {a.min_source_cells}")
                pops[p] = dense(eng_M[m]); primary_expanded.add(p)
            else:
                print(f"  {p} splits into {len(parts)} null source(s): "
                      + ", ".join(f"{k.split('|')[1]}={len(v)}"
                                  for k, v in parts.items()))
                pops.update(parts); primary_expanded |= set(parts)
        else:
            pops[p] = dense(eng_M[m])
            if p in a.primary_arms:
                primary_expanded.add(p)
    studies = {s: dense(ref_M[ref_study == s]) for s in pd.unique(ref_study)}
    print(f"primary studies: {len(studies)}  "
          f"({', '.join(f'{k}={len(v)}' for k, v in studies.items())})")
    print(f"engineered populations: "
          f"{', '.join(f'{k}={len(v)}' for k, v in pops.items())}")

    if a.drop_below:
        # Queries only. Designated primary sources have their own floor
        # (--min-source-cells); dropping them here would delete the null's
        # external tail immediately after building it, which is how the first
        # dry run of this path failed.
        small = {k: len(v) for k, v in pops.items()
                 if len(v) < a.drop_below and k not in primary_expanded}
        for k in small:
            pops.pop(k)
        if small:
            print(f"dropped below {a.drop_below} cells: {small}")
        if not set(pops) - primary_expanded:
            raise SystemExit("--drop-below removed every query population")

    # --- depth first, on everything, before any correlation ----------------
    thinned, depth = downsample_to_common_depth(
        {**{f"ref::{k}": v for k, v in studies.items()}, **pops},
        target=None if a.downsample == "auto" else int(a.downsample),
        random_state=a.random_state)
    studies = {k[5:]: v for k, v in thinned.items() if k.startswith("ref::")}
    pops = {k: v for k, v in thinned.items() if not k.startswith("ref::")}
    depth = int(depth)
    print(f"thinned to a common {depth:,} UMI/cell")

    # --- one gene universe, fixed on the reference -------------------------
    panel_genes = {g for p in PANELS.values() for g in p}
    ref_all = np.vstack(list(studies.values()))
    uni = hvg_universe(ref_all, shared, a.n_genes, panel_genes)
    genes = shared[uni]
    studies = {k: v[:, uni] for k, v in studies.items()}
    pops = {k: v[:, uni] for k, v in pops.items()}
    found = {n: [i for i, g in enumerate(genes) if g in set(p)]
             for n, p in PANELS.items()}
    print(f"gene universe: {len(genes):,}  "
          + "  ".join(f"{n}={len(v)}/{len(PANELS[n])}" for n, v in found.items()))

    # --- who defines "a primary dataset" -----------------------------------
    named = {p for p in a.primary_arms}
    missing = named - {q.split("|")[0] for q in pops} - named.intersection(pops)
    if missing:
        raise SystemExit(f"--primary-arms names {sorted(missing)}, which is "
                         f"not among {sorted(pops)}")
    sources = {f"atlas::{k}": v for k, v in studies.items()}
    for nm in sorted(primary_expanded):
        if nm in pops:
            sources[f"extern::{nm}"] = pops.pop(nm)
    n_ext = len(sources) - len(studies)
    print(f"null sources: {len(studies)} atlas studies"
          + (f" + {n_ext} external primary source(s): "
             f"{', '.join(k[8:] for k in sources if k.startswith('extern::'))}"
             if n_ext else
             "  !! no external primary source -- the null cannot separate "
             "'unlike a primary dataset' from 'unlike an atlas study'"))

    # --- where is the knee, on this reference ------------------------------
    full = consensus([coexpression_network(v) for v in studies.values()])
    ladder = [100, 250, 500, 1000, 2000, 4000]
    sweep = saturation_sweep(ref_all[:, uni], ladder, full, rng)
    sweep.to_csv(out / "saturation_sweep.csv", index=False)
    knee, saturated = find_knee(sweep)
    print("\nsaturation of preservation against cell count (this reference):")
    print(sweep.groupby("n_cells")["auroc"].agg(["median", "min", "max"])
          .round(3).to_string())
    if saturated:
        print(f"  knee at ~{knee} cells; the curve is flat above it")
    else:
        print(f"  !! the curve is STILL CLIMBING at {int(sweep.n_cells.max())} "
              f"cells -- there is no plateau in this ladder, so no population "
              f"here is comfortably out of the noisy regime. Treat every "
              f"score below as partly a comparison of cell counts.")

    # The knee is a diagnostic, not automatically a floor. Refusing to run is
    # right when someone asked for a floor and the data cannot meet it; it is
    # wrong as a default, because the honest output is the comparison *plus*
    # the warning, not no output at all.
    floor = a.min_cells
    everything, n_common = equalise({**sources, **pops},
                                    random_state=a.random_state,
                                    seed_by_name=stable_seed, min_cells=floor)
    sources = {k: v for k, v in everything.items() if "::" in k}
    pops = {k: v for k, v in everything.items() if "::" not in k}
    above = bool(saturated and n_common >= knee)
    print(f"every population equalised to {n_common} cells — "
          + ("above the knee" if above else
             "**not established to be above the knee**; see the warning above"))

    # --- networks, two leave-one-source-out nulls, and the scores ----------
    nets = {k: coexpression_network(v) for k, v in sources.items()}
    atlas_keys = [k for k in nets if k.startswith("atlas::")]
    all_keys = list(nets)
    ref_net = consensus(list(nets.values()))

    def loo(keys, s, idx):
        """Score source `s` against the consensus of the others. Leaving it out
        is not optional: a source scored against a consensus it helped build is
        scoring itself."""
        return preserved_auroc(nets[s], consensus([nets[k] for k in keys
                                                   if k != s]),
                               idx, a.k_partners)

    def pct(v, null):
        if not len(null) or np.isnan(v):
            return float("nan")
        return float(((null < v).sum() + 0.5 * (null == v).sum()) / len(null))

    rows, per_gene_tab = [], {}
    for name, idx in [("all_genes", None)] + [(n, np.array(v))
                                              for n, v in found.items() if v]:
        null_atlas = np.array([loo(atlas_keys, s, idx) for s in atlas_keys])
        null_all = np.array([loo(all_keys, s, idx) for s in all_keys])
        base = dict(gene_set=name, n_genes=len(genes) if idx is None else len(idx),
                    null_atlas_min=float(np.nanmin(null_atlas)),
                    null_atlas_max=float(np.nanmax(null_atlas)),
                    null_atlas_median=float(np.nanmedian(null_atlas)),
                    null_all_min=float(np.nanmin(null_all)),
                    null_all_max=float(np.nanmax(null_all)),
                    n_null_atlas=len(null_atlas), n_null_all=len(null_all),
                    n_cells=n_common, depth=depth, knee=knee,
                    knee_reached=saturated, above_knee=above)

        # every null source as its own row, so the control is visible. For an
        # external primary arm the percentile against the ATLAS-only null is
        # the diagnostic this rebuild exists for: a genuine primary dataset
        # from outside the atlas should land inside it.
        for sname in all_keys:
            kind, short = sname.split("::", 1)
            if name == "all_genes":
                pv, pw = preserved_auroc(
                    nets[sname],
                    consensus([nets[k] for k in all_keys if k != sname]),
                    idx, a.k_partners, per_gene=True)
                per_gene_tab[short] = pd.Series(pv, index=genes[pw])
            v = loo(all_keys, sname, idx)
            rows.append(dict(base, population=short,
                             role=f"{kind}_source", auroc=v,
                             auroc_sd_across_genes=float("nan"),
                             percentile_atlas=(pct(v, null_atlas)
                                               if kind == "extern" else float("nan")),
                             percentile_all=float("nan")))

        for p, X in pops.items():
            per, which = preserved_auroc(coexpression_network(X), ref_net, idx,
                                         a.k_partners, per_gene=True)
            if name == "all_genes":
                per_gene_tab[p] = pd.Series(per, index=genes[which])
            auroc = float(np.mean(per)) if len(per) else float("nan")
            rows.append(dict(base, population=p, role="query", auroc=auroc,
                             auroc_sd_across_genes=float(np.std(per, ddof=1))
                             if len(per) > 1 else float("nan"),
                             percentile_atlas=pct(auroc, null_atlas),
                             percentile_all=pct(auroc, null_all)))
    df = pd.DataFrame(rows)
    df.to_csv(out / "coexpression_preservation.csv", index=False)
    # Per-gene AUROCs, so a difference between two populations can be tested
    # gene by gene rather than as a difference of means over a correlated set.
    PG = pd.DataFrame(per_gene_tab)
    PG.to_csv(out / "per_gene_auroc.csv.gz")

    # --- what does a step have to beat? -------------------------------------
    # The mean AUROC of two populations can differ while almost no gene agrees
    # that they do, and 1,500 genes sharing one co-expression network are not
    # 1,500 independent observations -- a sign test over them returns p ~ 1e-7
    # for a step that is inside the noise. The only honest reference is how
    # much two genuine primary sources differ from each other on exactly this
    # statistic, which costs nothing because those sources are already here.
    def step_stats(x, y):
        d = (PG[x] - PG[y]).dropna()
        if not len(d):
            return None
        f = float((d > 0).mean())
        # Concentration on |d|, not on the signed difference: a pair of
        # sources has no direction, so the signed total can sit near zero and
        # make the ratio meaningless. The question is how few genes carry the
        # disagreement, whichever way each one points.
        mag = np.sort(np.abs(d.values))[::-1]
        k = max(1, int(0.1 * len(d)))
        tot = float(mag.sum())
        return dict(n_genes=len(d), sign_fraction=f, deviation=abs(f - 0.5),
                    mean_diff=float(d.mean()), median_diff=float(d.median()),
                    top10_share=float(mag[:k].sum() / tot) if tot > 0 else float("nan"))

    src_short = [k.split("::", 1)[1] for k in all_keys]
    null_rows = [dict(step_stats(i, j), pair=f"{i} vs {j}")
                 for i, j in itertools.combinations(src_short, 2)
                 if step_stats(i, j) is not None]
    null_dev = np.array([r["deviation"] for r in null_rows])
    pd.DataFrame(null_rows).to_csv(out / "source_pair_null.csv", index=False)
    print(f"\n=== how much do two genuine primary sources differ? "
          f"({len(null_rows)} pairs) ===")
    print(f"  sign fraction away from 50%: median {np.median(null_dev)*100:.1f} "
          f"points, range {null_dev.min()*100:.1f}-{null_dev.max()*100:.1f}")
    print(f"  concentration: top 10% of genes carry a median "
          f"{np.median([r['top10_share'] for r in null_rows]):.0%} of the "
          f"difference")

    if a.ladder:
        bad = [q for q in a.ladder if q not in PG.columns]
        if bad:
            raise SystemExit(f"--ladder names {bad}; available: "
                             f"{sorted(PG.columns)}")
        print(f"\n=== ladder, each step against that reference ===")
        lad = []
        for x, y in zip(a.ladder, a.ladder[1:]):
            st = step_stats(x, y)
            pctl = float((null_dev < st["deviation"]).mean())
            st.update(step=f"{x} -> {y}", percentile_vs_source_pairs=pctl)
            lad.append(st)
            verdict = ("INSIDE the between-source spread -- not separable "
                       "from two primary datasets differing"
                       if pctl < 0.9 else "beyond it")
            print(f"  {x} -> {y}")
            print(f"    mean drop {st['mean_diff']:+.4f}   median per gene "
                  f"{st['median_diff']:+.4f}")
            print(f"    {st['sign_fraction']:.1%} of genes agree "
                  f"({st['deviation']*100:.1f} points from 50, against a "
                  f"between-source median of {np.median(null_dev)*100:.1f})")
            print(f"    top 10% of genes carry {st['top10_share']:.0%} of it")
            print(f"    -> {verdict}  (percentile {pctl:.2f})")
        pd.DataFrame(lad).to_csv(out / "ladder_steps.csv", index=False)

    for gs in df.gene_set.unique():
        sub = df[df.gene_set == gs]
        print(f"\n=== {gs} ({int(sub.n_genes.iloc[0])} genes) ===")
        print(f"  atlas-only null : {sub.null_atlas_min.iloc[0]:.3f}"
              f"-{sub.null_atlas_max.iloc[0]:.3f}  (n={int(sub.n_null_atlas.iloc[0])})")
        print(f"  all-source null : {sub.null_all_min.iloc[0]:.3f}"
              f"-{sub.null_all_max.iloc[0]:.3f}  (n={int(sub.n_null_all.iloc[0])})")
        for _, r in sub[sub.role == "extern_source"].iterrows():
            lo, hi = sub.null_atlas_min.iloc[0], sub.null_atlas_max.iloc[0]
            if r.auroc < lo:
                # The failure that matters: a genuine primary dataset from
                # outside the atlas cannot clear the atlas's own floor, so the
                # atlas-only null is scoring provenance, not biology, and every
                # pct_atlas below it is uninterpretable.
                verdict = ("**BELOW** the atlas-only null  <- that null is "
                           "measuring pipeline, not primary-ness; read "
                           "pct_all, not pct_atlas")
            elif r.auroc > hi:
                verdict = ("above the atlas-only null — better preserved than "
                           "every atlas study, which is not a failure")
            else:
                verdict = "inside the atlas-only null"
            print(f"  CONTROL {r['population']}: {r.auroc:.4f} — {verdict}")
        q = sub[sub.role == "query"]
        if len(q):
            print(q[["population", "auroc", "auroc_sd_across_genes",
                     "percentile_atlas", "percentile_all"]]
                  .rename(columns={"auroc_sd_across_genes": "sd",
                                   "percentile_atlas": "pct_atlas",
                                   "percentile_all": "pct_all"})
                  .sort_values("auroc", ascending=False).round(3)
                  .to_string(index=False))

    print(f"\nwrote {out/'coexpression_preservation.csv'}, "
          f"{out/'saturation_sweep.csv'} and {out/'per_gene_auroc.csv.gz'}")
    print(f"\nNOT inferential: one line per engineered arm. The null is over "
          f"{len(nets)} primary studies, so a percentile has granularity "
          f"1/{len(nets)} = {1/len(nets):.3f} and cannot be read more finely "
          f"than that. It says 'unlike a primary study', not 'unlike an "
          f"engineered one'.")
    print("`sd_genes` is the spread of per-gene AUROCs. On a five-gene panel "
          "it is usually larger than the differences between populations — "
          "read those rows as a direction, never as a measurement.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
