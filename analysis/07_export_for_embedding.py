"""Write the exact cell set that a frozen embedding model should embed.

Why a separate step
-------------------
UCE and SCimilarity are inference-only GPU models. They run on the cluster, not
inside this pipeline, and they produce a .npy of embeddings. For that .npy to be
usable the cells must be the *same* cells the analysis will score, in a known
order, on a known gene space -- so the selection has to happen once, here, and be
written down rather than repeated by hand later.

What is written
---------------
``embed_input.h5ad``   raw counts, cells x shared genes, with obs carrying
                       source / study / cell_type / population / cell_id
``embed_input_ids.txt`` cell ids in row order, for
                       :class:`cellfidelity.embeddings.Precomputed`

Reference and engineered cells go in **one file**, so they are embedded in a
single pass and cannot drift onto different gene spaces or model versions.

Why this is the experiment that matters
---------------------------------------
Every number measured so far lives in HVG+PCA space, whose basis is fit on the
reference. `DESIGN.md` trap 1 is that fitting on the reference flatters the
query; trap 5 is that the percentile compresses in the tail; and PCA projects
out-of-distribution cells silently, which is exactly the regime the engineered
cells occupy (25-34% OOD). A frozen pretrained embedding fits nothing on the
reference, so it is immune to trap 1 by construction and is the cleanest test of
whether the findings are about the cells or about the representation.

Usage
-----
    python analysis/07_export_for_embedding.py --h5ad HLCA.h5ad \\
        --engineered data/sftpc_export --lineage AT2 \\
        --genotype-col genotype --timepoint-col timepoint \\
        --outdir data/embed_sftpc
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.io import (LINEAGE_PATTERNS, check_caps,        # noqa: E402
                             harmonise,
                             load_engineered, load_multitype_reference)


def main() -> int:
    ap = argparse.ArgumentParser(description="Export cells for a frozen embedding")
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--lineage", default="AT2", choices=sorted(LINEAGE_PATTERNS))
    ap.add_argument("--genotype-col", default="genotype")
    ap.add_argument("--timepoint-col", default=None)
    ap.add_argument("--cell-type-col", default="ann_level_3")
    ap.add_argument("--study-col", default="study")
    ap.add_argument("--ref-gene-col", default=None)
    ap.add_argument("--max-per-study-target", type=int, default=800)
    ap.add_argument("--max-per-study-other", type=int, default=800,
                    help="cells per study for every other type. Defaults to the "
                         "same value as the target: an unequal split biases the "
                         "neighbour vote toward the target and flatters every "
                         "query population.")
    ap.add_argument("--allow-unequal-caps", action="store_true",
                    help="permit --max-per-study-other to differ from the target "
                         "cap. Only for a deliberate cap-sensitivity run.")
    ap.add_argument("--exclude-types", nargs="*", default=["Rare"])
    ap.add_argument("--min-cells-per-type", type=int, default=300)
    ap.add_argument("--min-studies-per-type", type=int, default=3)
    ap.add_argument("--min-overlap", type=int, default=5000)
    ap.add_argument("--outdir", default="data/embed_input")
    args = ap.parse_args()
    check_caps(args.max_per_study_target,
               args.max_per_study_other,
               args.allow_unequal_caps)

    import anndata as ad
    import scipy.sparse as sp

    eng_M, eng_genes, meta = load_engineered(Path(args.engineered))
    print(f"engineered: {eng_M.shape[0]:,} cells x {eng_M.shape[1]:,} genes")

    ref_M, ref_var, ref_study, ref_label, target_label = load_multitype_reference(
        args.h5ad, args.cell_type_col, args.study_col,
        LINEAGE_PATTERNS[args.lineage],
        args.max_per_study_target, args.max_per_study_other,
        args.min_cells_per_type, args.min_studies_per_type,
        args.exclude_types, allow_unequal_caps=args.allow_unequal_caps)

    ref_M, eng_M, shared = harmonise(ref_M, ref_var, eng_M, eng_genes,
                                     args.ref_gene_col, args.min_overlap)

    if args.genotype_col not in meta.columns:
        raise SystemExit(f"--genotype-col {args.genotype_col!r} not in metadata")
    geno = meta[args.genotype_col].astype(str).values
    tp = (meta[args.timepoint_col].astype(str).values if args.timepoint_col
          else np.full(len(meta), "all"))
    population = np.array([f"{g}_{t}" for g, t in zip(geno, tp)])

    # Drop engineered cells in groups too small to be scored, so the embedding
    # job does not spend GPU time on cells the analysis will discard.
    counts = pd.Series(population).value_counts()
    keep_pop = set(counts[counts >= 50].index)
    dropped = sorted(set(population) - keep_pop)
    if dropped:
        print(f"  dropping {len(dropped)} group(s) under 50 cells: {dropped}")
    m = np.isin(population, list(keep_pop))
    eng_M, population = eng_M[m], population[m]
    eng_ids = [f"eng:{c}" for c in np.asarray(meta.index)[m]]

    ref_ids = [f"ref:{i}" for i in range(ref_M.shape[0])]

    X = sp.vstack([sp.csr_matrix(ref_M), sp.csr_matrix(eng_M)]).tocsr()
    obs = pd.DataFrame({
        "cell_id": ref_ids + eng_ids,
        "source": ["reference"] * ref_M.shape[0] + ["engineered"] * eng_M.shape[0],
        "study": list(np.asarray(ref_study).astype(str)) + [""] * eng_M.shape[0],
        "cell_type": list(np.asarray(ref_label).astype(str))
                     + ["__query__"] * eng_M.shape[0],
        "population": [""] * ref_M.shape[0] + list(population),
    })
    obs.index = obs["cell_id"].values
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=np.asarray(shared)))
    adata.uns["target_label"] = str(target_label)
    adata.uns["lineage"] = str(args.lineage)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    h5 = outdir / "embed_input.h5ad"
    ids = outdir / "embed_input_ids.txt"
    adata.write_h5ad(h5)
    ids.write_text("\n".join(obs["cell_id"]) + "\n")

    print(f"\nwrote {h5}  ({adata.n_obs:,} cells x {adata.n_vars:,} genes)")
    print(f"wrote {ids}")
    print(f"  reference : {ref_M.shape[0]:,} cells, target {target_label!r}")
    print(f"  engineered: {eng_M.shape[0]:,} cells, "
          f"{len(keep_pop)} population(s): {sorted(keep_pop)}")
    print("\nNext: embed this file on the GPU, then\n"
          "  python analysis/08_frozen_representation.py \\\n"
          f"      --embed-input {h5} \\\n"
          "      --embeddings <model>.npy --ids <model>_ids.txt --tag <model>\n"
          "\nThe .npy must have one row per cell and an id file in the same\n"
          "order. If the model reorders or drops cells, write ITS own id file --\n"
          "do not reuse embed_input_ids.txt, and do not assume the order held.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
