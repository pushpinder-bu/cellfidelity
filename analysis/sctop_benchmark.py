#!/usr/bin/env python3
"""Does scTOP already separate engineered from primary cells, without calibration?

This is the comparison the project's central claim stands or falls against.
scTOP (Yampolskaya et al., *Development* 2023, doi:10.1242/dev.201873) is the closest
published thing to what this repository scores: it projects a cell onto a basis
of reference cell-type pseudobulk profiles and returns a per-type identity
score. It is parameter-free, needs no training, and comes from Boston
University. The authors' own implementation is used here (`pip install sctop`)
rather than a reimplementation, because a reviewer will reasonably refuse a
comparison run against our version of someone else's method.

THE QUESTION. Our claim is that an uncalibrated identity score cannot tell
iPSC-derived cells from primary cells captured alongside them, and that
calibrating against held-out primary donors can. So far that is demonstrated
against OUR baseline (a kNN vote in HVG+PCA space). If scTOP separates them
raw, the claim narrows to "calibration improves an existing score". If scTOP
does not, the claim generalises to the method people actually use.

THE DATASET. The He 2022 fetal lung atlas as reference (`broad_celltype`,
target `Fibroblast`, 12 donors), with four pLM primary and four iLM engineered
populations from the SAME 10x capture. This is the project's one true positive
control: no cross-dataset batch gap separates the two arms, so any separation
is about the cells rather than about the experiment.

PRE-REGISTERED READING RULES, fixed before the first run:

  R1  raw scTOP separates      -- min over pLM populations of the mean target
                                  projection exceeds max over iLM populations.
  R2  calibrated scTOP separates -- same test on the percentile of each cell's
                                  projection within the held-out control's
                                  distribution.

  Outcome A  R1 holds.  Our claim narrows. The paper's contribution becomes
             calibration on top of an existing score, and the introduction
             leads with scTOP rather than with the failure of raw scores.
             This is a real possibility and must be reported if it happens.
  Outcome B  R1 fails, R2 holds. The strongest outcome: the failure of raw
             scores is a property of the approach, not of our baseline, and
             calibration fixes it on someone else's representation too.
  Outcome C  R1 and R2 both fail. Calibration is not sufficient on scTOP's
             representation. Report as a limit; do not quietly drop the arm.
  Outcome D  R1 holds and R2 fails. Calibration would be actively harmful
             here. Report it.

Discipline carried over from the main pipeline: identical reference, identical
equal caps, identical binomial thinning to a common depth, identical gene
space, and a leave-one-donor-out fold structure so the held-out primary control
is scored exactly as every query population is.

LICENSING NOTE. scTOP is GPL-3.0. This script imports it; the cellfidelity
library does not, and must not, so that the distributed package is not
entangled. Keep the dependency here, in a benchmark script. PSB should confirm
this is sufficient before distributing anything that bundles the two.

Usage:
    pip install sctop
    python analysis/sctop_benchmark.py \\
        --h5ad reference_data/fetal_lung_he2022/ref_fetal.h5ad \\
        --engineered data/merged_ilm_eq800 \\
        --lineage fibroblast --cell-type-col broad_celltype --study-col donor \\
        --outdir results/private/sctop_ilm
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.io import (LINEAGE_PATTERNS, check_caps,          # noqa: E402
                             downsample_to_common_depth,
                             harmonise, load_engineered,
                             load_multitype_reference)


def basis_from(ref_dense, ref_label, genes, keep):
    """One processed pseudobulk column per reference cell type.

    scTOP's basis is the rank-zscore of a cell-type average, which is what
    ``process(..., average=True)`` returns. Built type by type so only one
    type's cells are transposed at a time.
    """
    from sctop.processing import process
    cols = {}
    for t in sorted(set(ref_label[keep])):
        sel = keep & (ref_label == t)
        if sel.sum() == 0:
            continue
        sub = pd.DataFrame(ref_dense[sel].T, index=genes)
        cols[t] = process(sub, average=True)["avg"]
        del sub
    return pd.DataFrame(cols)


def project(basis, M, genes, cell_ids, chunk):
    """Per-cell projection onto every basis column. Returns types x cells."""
    from sctop.processing import process, score
    df = pd.DataFrame(M.T, index=genes, columns=cell_ids)
    return score(basis, process(df, chunk_size=chunk), chunk_size=chunk)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--lineage", default="fibroblast")
    ap.add_argument("--cell-type-col", default="broad_celltype")
    ap.add_argument("--study-col", default="donor")
    ap.add_argument("--max-per-study-target", type=int, default=800)
    ap.add_argument("--max-per-study-other", type=int, default=800)
    ap.add_argument("--allow-unequal-caps", action="store_true")
    ap.add_argument("--min-cells-per-type", type=int, default=300)
    ap.add_argument("--min-studies-per-type", type=int, default=3)
    ap.add_argument("--exclude-types", nargs="*", default=["Rare", "None"])
    ap.add_argument("--downsample", default="5900",
                    help="target UMI/cell for binomial thinning, or 'auto' to use "
                         "the smallest median across the matrices. Match whatever the "
                         "fidelity run being compared against used, or the two differ "
                         "in depth as well as in scorer.")
    ap.add_argument("--genotype-col", default="population")
    ap.add_argument("--chunk", type=int, default=2000)
    ap.add_argument("--min-overlap", type=float, default=0.30)
    ap.add_argument("--tag", default="sctop")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    check_caps(args.max_per_study_target, args.max_per_study_other,
               args.allow_unequal_caps)

    try:
        import sctop  # noqa: F401
    except ImportError:
        raise SystemExit(
            "scTOP is not installed. This benchmark deliberately uses the "
            "authors' implementation:\n    pip install sctop\n")

    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)

    ref_M, ref_var, ref_study, ref_label, target_label = load_multitype_reference(
        args.h5ad, args.cell_type_col, args.study_col,
        LINEAGE_PATTERNS[args.lineage],
        args.max_per_study_target, args.max_per_study_other,
        args.min_cells_per_type, args.min_studies_per_type,
        args.exclude_types, allow_unequal_caps=args.allow_unequal_caps)
    print(f"reference: {ref_M.shape[0]:,} cells, target {target_label!r}, "
          f"{len(np.unique(ref_study))} donors, {len(np.unique(ref_label))} types")

    eng_M, eng_genes, meta = load_engineered(Path(args.engineered))
    ref_M, eng_M, genes = harmonise(ref_M, ref_var, eng_M, eng_genes,
                                    None, args.min_overlap)
    print(f"shared gene space: {len(genes):,}")

    # Thin exactly as analysis/06 does: densify, then split the engineered
    # matrix into the SAME named populations before thinning. The thinning rng
    # is seeded by matrix name (trap 11), so lumping all queries into one
    # matrix would thin every cell with a different random stream and the
    # comparison would no longer differ only in the scorer.
    ref_dense = np.asarray(ref_M.todense(), dtype=np.float64)
    del ref_M
    geno = meta[args.genotype_col].astype(str).values
    line_data = {}
    for g in pd.unique(geno):
        m = geno == g
        if m.sum() < 50:
            print(f"  skipping {g}: only {m.sum()} cells")
            continue
        line_data[f"{g}_all"] = np.asarray(eng_M[m].todense(), dtype=np.float64)
    del eng_M
    if not line_data:
        raise SystemExit("no population had >= 50 cells")

    pack = {"reference": ref_dense, **line_data}
    tgt = None if str(args.downsample).lower() == "auto" else float(args.downsample)
    pack, used = downsample_to_common_depth(pack, target=tgt)
    ref_dense = pack.pop("reference").astype(np.float32)
    line_data = {k: v.astype(np.float32) for k, v in pack.items()}
    del pack
    print(f"  thinned to {used:,.0f} UMI/cell; populations: {list(line_data)}")

    donors = sorted(set(ref_study))
    is_target = ref_label == target_label

    rows = []
    for d in donors:
        held = (ref_study == d) & is_target
        if held.sum() < 50:
            print(f"  fold {d}: {held.sum()} held-out target cells, skipped")
            continue
        basis = basis_from(ref_dense, ref_label, genes, ref_study != d)
        if target_label not in basis.columns:
            print(f"  fold {d}: target absent from basis, skipped")
            continue
        ctrl = project(basis, ref_dense[held], genes,
                       [f"ctrl{i}" for i in range(int(held.sum()))], args.chunk)
        null = np.sort(ctrl.loc[target_label].to_numpy())
        todo = [("primary (held out)", ref_dense[held], ctrl)]
        todo += [(pop, M, None) for pop, M in line_data.items()]
        for pop, M, pre in todo:
            proj = pre if pre is not None else project(
                basis, M, genes, [f"{pop}_{i}" for i in range(M.shape[0])], args.chunk)
            v = proj.loc[target_label].to_numpy()
            rows.append({"fold": d, "population": pop, "n_cells": int(len(v)),
                         "raw_mean": float(np.mean(v)),
                         "calibrated_mean": float(
                             np.searchsorted(null, v).mean() / len(null) * 100.0)})
            del proj
        print(f"  fold {d}: {held.sum():,} control cells, basis {basis.shape[1]} types")
        del basis, ctrl

    df = pd.DataFrame(rows)
    df.to_csv(outdir / f"sctop_folds_{args.tag}.csv", index=False)
    summ = df.groupby("population")[["raw_mean", "calibrated_mean"]].mean().reset_index()
    summ.to_csv(outdir / f"sctop_summary_{args.tag}.csv", index=False)
    print("\n" + summ.to_string(index=False))

    prim = [p for p in summ["population"] if p.startswith("pLM")]
    eng = [p for p in summ["population"] if p.startswith("iLM")]
    print("\n--- pre-registered reading rules ---")
    verdicts = {}
    for rule, col in (("R1 raw scTOP", "raw_mean"), ("R2 calibrated scTOP", "calibrated_mean")):
        if not prim or not eng:
            print(f"  {rule}: UNTESTABLE (pLM {len(prim)}, iLM {len(eng)} populations)")
            continue
        lo = summ.set_index("population").loc[prim, col].min()
        hi = summ.set_index("population").loc[eng, col].max()
        ok = lo > hi
        verdicts[rule] = ok
        print(f"  {rule}: worst primary {lo:.3f} vs best engineered {hi:.3f}"
              f"  -> {'SEPARATES' if ok else 'OVERLAP'}")
    if len(verdicts) == 2:
        r1, r2 = verdicts["R1 raw scTOP"], verdicts["R2 calibrated scTOP"]
        print("\n  OUTCOME " + ("A -- our claim narrows; lead the paper with scTOP"
                                if r1 and r2 else
                                "D -- calibration is harmful here; report it" if r1 else
                                "B -- the strongest outcome; raw scores fail on scTOP too"
                                if r2 else
                                "C -- calibration insufficient on scTOP's representation"))
    print(f"\nwrote {outdir}/sctop_summary_{args.tag}.csv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
