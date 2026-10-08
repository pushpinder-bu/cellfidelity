#!/usr/bin/env python
"""Convert a model's output .h5ad into the .npy + id file analysis/08 expects.

Why this exists
---------------
Frozen embedding models return an AnnData, not a bare array: UCE writes
``<dir>/<dataset>.h5ad`` with the embedding in ``.obsm["X_uce"]``, and
SCimilarity and scVI follow the same shape with their own keys.

More importantly, UCE's own README describes the output as "the processed input"
and does **not** promise that the cell set or the cell order match the file you
handed it. Inference pipelines filter on QC and reorder on batching. So the id
file must be taken from the model's output, never from the export -- and that is
precisely what this script does, by reading the ids out of the same AnnData the
embedding came from.

``--expect-ids`` turns the silent version of that failure into a loud one: it
reports how many cells the model dropped, and refuses if too many went missing.

Usage
-----
    python scripts/embedding_to_npy.py \\
        --h5ad uce_out/embed_input.h5ad --obsm-key X_uce \\
        --expect-ids data/embed_sftpc/embed_input_ids.txt \\
        --out-prefix uce
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np


def main() -> int:
    ap = argparse.ArgumentParser(description="model .h5ad -> .npy + id file")
    ap.add_argument("--h5ad", required=True, help="the MODEL's output .h5ad")
    ap.add_argument("--obsm-key", default="X_uce",
                    help="X_uce for UCE, X_scimilarity for SCimilarity, "
                         "X_scVI for scVI")
    ap.add_argument("--id-col", default=None,
                    help="obs column holding the cell id. Default: the obs index, "
                         "which is what analysis/07 writes.")
    ap.add_argument("--expect-ids", default=None,
                    help="embed_input_ids.txt, to report what the model dropped")
    ap.add_argument("--max-missing-frac", type=float, default=0.05,
                    help="refuse if the model dropped more than this fraction")
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()

    import anndata as ad

    adata = ad.read_h5ad(args.h5ad, backed="r")
    if args.obsm_key not in adata.obsm:
        raise SystemExit(
            f"{args.obsm_key!r} not in obsm. Present: {list(adata.obsm)}. "
            "Pass --obsm-key with the right name for this model.")
    X = np.asarray(adata.obsm[args.obsm_key])
    ids = (adata.obs[args.id_col].astype(str).tolist() if args.id_col
           else [str(i) for i in adata.obs_names])

    if len(ids) != len(X):
        raise SystemExit(f"{len(X)} embedding rows but {len(ids)} ids")
    if len(set(ids)) != len(ids):
        raise SystemExit("duplicate cell ids -- the id file would be ambiguous")
    if not np.isfinite(X).all():
        raise SystemExit(f"{int((~np.isfinite(X)).any(axis=1).sum())} rows "
                         "contain NaN or inf")

    print(f"embedding: {X.shape[0]:,} cells x {X.shape[1]} dims "
          f"from obsm[{args.obsm_key!r}]")

    if args.expect_ids:
        expected = [l.strip() for l in Path(args.expect_ids).read_text().splitlines()
                    if l.strip()]
        got = set(ids)
        missing = [c for c in expected if c not in got]
        extra = sorted(got - set(expected))
        frac = len(missing) / max(len(expected), 1)
        print(f"expected  : {len(expected):,} cells")
        print(f"dropped   : {len(missing):,} ({frac:.1%})"
              + (f"  e.g. {missing[:3]}" if missing else ""))
        if extra:
            print(f"unexpected: {len(extra):,} ids not in the export, "
                  f"e.g. {extra[:3]}")
        same_order = ids == expected
        print(f"row order : {'unchanged' if same_order else 'CHANGED by the model'}"
              + ("" if same_order else " -- which is why the id file comes from "
                                       "the model, not the export"))
        if frac > args.max_missing_frac:
            raise SystemExit(
                f"the model dropped {frac:.1%} of cells, above "
                f"--max-missing-frac {args.max_missing_frac:.0%}. Scoring a "
                "population that lost a biased slice of its cells is not a "
                "replication of anything -- find out what was filtered first.")

    npy = Path(f"{args.out_prefix}.npy")
    idf = Path(f"{args.out_prefix}_ids.txt")
    np.save(npy, X)
    idf.write_text("\n".join(ids) + "\n")
    print(f"\nwrote {npy}\nwrote {idf}")
    print(f"\nNext:\n  EMB={npy} IDS={idf} TAG={args.out_prefix} \\\n"
          "  qsub scripts/run_frozen.qsub score")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
