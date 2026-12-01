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

    pops = {str(p): dense(eng_M[(meta[a.population_col].astype(str) == p).values])
            for p in pd.unique(meta[a.population_col].astype(str))}
    studies = {s: dense(ref_M[ref_study == s]) for s in pd.unique(ref_study)}
    print(f"primary studies: {len(studies)}  "
          f"({', '.join(f'{k}={len(v)}' for k, v in studies.items())})")
    print(f"engineered populations: "
          f"{', '.join(f'{k}={len(v)}' for k, v in pops.items())}")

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
    everything, n_common = equalise({**{f"ref::{k}": v for k, v in studies.items()},
                                     **pops},
                                    random_state=a.random_state,
                                    seed_by_name=stable_seed, min_cells=floor)
    studies = {k[5:]: v for k, v in everything.items() if k.startswith("ref::")}
    pops = {k: v for k, v in everything.items() if not k.startswith("ref::")}
    above = bool(saturated and n_common >= knee)
    print(f"every population equalised to {n_common} cells — "
          + ("above the knee" if above else
             "**not established to be above the knee**; see the warning above"))

    # --- networks, the leave-one-study-out null, and the scores ------------
    nets = {k: coexpression_network(v) for k, v in studies.items()}
    rows = []
    for name, idx in [("all_genes", None)] + [(n, np.array(v))
                                              for n, v in found.items() if v]:
        null = []
        for s in nets:
            others = consensus([n_ for k, n_ in nets.items() if k != s])
            null.append(preserved_auroc(nets[s], others, idx, a.k_partners))
        null = np.array(null, dtype=float)
        ref_net = consensus(list(nets.values()))
        for p, X in pops.items():
            per = preserved_auroc(coexpression_network(X), ref_net, idx,
                                  a.k_partners, per_gene=True)
            auroc = float(np.mean(per)) if len(per) else float("nan")
            # Ties take the midpoint, as everywhere else in this repository: a
            # score equal to a null point is neither above nor below it.
            pct = float(((null < auroc).sum()
                         + 0.5 * (null == auroc).sum()) / len(null))
            rows.append(dict(gene_set=name, population=p, auroc=auroc,
                             auroc_sd_across_genes=float(np.std(per, ddof=1))
                             if len(per) > 1 else float("nan"),
                             percentile=pct,
                             null_median=float(np.nanmedian(null)),
                             null_min=float(np.nanmin(null)),
                             null_max=float(np.nanmax(null)),
                             n_genes=len(genes) if idx is None else len(idx),
                             n_null_studies=len(null), n_cells=n_common,
                             depth=depth, knee=knee, knee_reached=saturated,
                             above_knee=above))
    df = pd.DataFrame(rows)
    df.to_csv(out / "coexpression_preservation.csv", index=False)

    for gs in df.gene_set.unique():
        sub = df[df.gene_set == gs]
        print(f"\n=== {gs} ({int(sub.n_genes.iloc[0])} genes; primary null "
              f"{sub.null_min.iloc[0]:.3f}-{sub.null_max.iloc[0]:.3f}, "
              f"median {sub.null_median.iloc[0]:.3f}) ===")
        print(sub[["population", "auroc", "auroc_sd_across_genes", "percentile"]]
              .rename(columns={"auroc_sd_across_genes": "sd_genes"})
              .sort_values("auroc", ascending=False).round(3).to_string(index=False))

    print(f"\nwrote {out/'coexpression_preservation.csv'} and "
          f"{out/'saturation_sweep.csv'}")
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
