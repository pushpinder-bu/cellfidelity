"""Put several engineered datasets into one export, so they can be scored once.

The problem this exists for
---------------------------
Depth-matched to the same ~4.1-4.3k UMI, against the same HLCA reference and the
same pipeline, two iPSC-derived AT2 datasets from the SAME LAB and the same
differentiation protocol came back fourteenfold apart on the same statistic:

    GSE193716 iAEC2   5.2% of cells above the control floor
    GSE160801 iAT2    67-78%

Protocol does not explain that. What is left is culture age, line, or the
pipeline itself -- and the pipeline is the suspect worth eliminating first,
because of how `harmonise` works. The HLCA reference is restricted to the genes
shared with *whichever engineered dataset is being scored*: 19,892 genes for one
of these runs, 17,649 for the other. A different gene set means different
highly-variable genes, different components, a different null and a different
control floor. **The two runs did not share a scale.** They were never comparable
and nothing in either output said so.

This script removes that difference. Every dataset is intersected to one common
gene set first, so a single run produces one reference, one embedding, one null
and one floor for all of them. Whatever difference survives is about the cells.

If the fourteenfold gap collapses, the finding is about the method and belongs
in the reporting standard: **a fidelity score is not comparable across datasets
unless they were scored together.** If it survives, it is about the cells, and
culture age is the obvious candidate -- GSE193716's iAEC2 are day 7 after
passage of a long-established culture, GSE160801's are day 30 and day 113 of
differentiation.

Either answer is worth more than any single-dataset number.

Usage
-----
    python scripts/merge_exports.py \\
        --exports data/gse193716_export data/sftpc_export \\
        --names GSE193716 GSE160801 \\
        --labels arm genotype+timepoint \\
        --outdir data/merged_iat2

``--labels`` names the metadata column(s) that define populations within each
export; join several with ``+``. The merged export carries a ``population``
column of ``<name>_<label>``, which is what ``analysis/06 --genotype-col
population`` splits on.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.io import load_engineered  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Merge engineered exports onto one gene set")
    ap.add_argument("--exports", nargs="+", required=True)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--labels", nargs="+", required=True,
                    help="per export, the metadata column(s) defining "
                         "populations; join several with '+'")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-shared", type=int, default=8000,
                    help="refuse below this many shared genes; a thin "
                         "intersection is its own confound")
    args = ap.parse_args()

    if not (len(args.exports) == len(args.names) == len(args.labels)):
        raise SystemExit("--exports, --names and --labels must be the same length")
    if len(set(args.names)) != len(args.names):
        raise SystemExit("--names must be unique")

    import scipy.io as sio
    import scipy.sparse as sp

    loaded = []
    for path, name, label in zip(args.exports, args.names, args.labels):
        M, genes, meta = load_engineered(Path(path))
        cols = label.split("+")
        missing = [c for c in cols if c not in meta.columns]
        if missing:
            raise SystemExit(
                f"{name}: --labels names {missing}, which {path} does not have. "
                f"It has: {sorted(meta.columns)}")
        pop = meta[cols[0]].astype(str)
        for c in cols[1:]:
            pop = pop + "_" + meta[c].astype(str)
        meta = meta.copy()
        meta["dataset"] = name
        meta["population"] = name + "_" + pop
        print(f"{name:>12}: {M.shape[0]:>6,} cells x {M.shape[1]:>6,} genes, "
              f"{meta['population'].nunique()} populations")
        loaded.append((name, M, np.asarray(genes).astype(str), meta))

    # One gene set for everybody, decided BEFORE anything touches the reference.
    shared = set(loaded[0][2])
    for _, _, g, _ in loaded[1:]:
        shared &= set(g)
    shared = np.array(sorted(shared))
    if len(shared) < args.min_shared:
        raise SystemExit(
            f"only {len(shared):,} genes shared across the exports, below "
            f"--min-shared {args.min_shared:,}. Scoring on an intersection this "
            "thin trades one incomparability for another.")

    print(f"\nshared gene set: {len(shared):,}")
    mats, metas = [], []
    for name, M, g, meta in loaded:
        idx = pd.Index(g).get_indexer(shared)
        if (idx < 0).any():
            raise SystemExit(f"{name}: gene lookup failed")
        sub = sp.csr_matrix(M)[:, idx]
        kept = float(np.asarray(sub.sum()) / max(float(np.asarray(M.sum())), 1.0))
        print(f"  {name:>12}: {len(g):>6,} -> {len(shared):,} genes, "
              f"{kept:.1%} of counts retained"
              + ("   <-- loses the most" if kept < 0.95 else ""))
        mats.append(sub)
        meta = meta.copy()
        # Exports disagree about whether they already carry a cell_id:
        # prepare_gse193716.py writes one, seurat_export.R does not. Keep the
        # original as provenance under a name that cannot collide, because the
        # merged id has to be unique across datasets and the original is not.
        if "cell_id" in meta.columns:
            meta = meta.rename(columns={"cell_id": "source_cell_id"})
        else:
            meta["source_cell_id"] = meta.index.astype(str)
        meta.index = [f"{name}:{i}" for i in meta.index.astype(str)]
        metas.append(meta)

    M = sp.vstack(mats).tocsr()
    meta = pd.concat(metas, axis=0, join="outer")
    meta.insert(0, "cell_id", meta.index.astype(str))
    if meta["cell_id"].duplicated().any():
        dup = meta.loc[meta["cell_id"].duplicated(), "cell_id"].head(3).tolist()
        raise SystemExit(f"duplicate merged cell ids, e.g. {dup}. Barcodes must "
                         "be unique within each export before merging.")

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    # CSR cells x genes, not MatrixMarket text. `load_engineered` reads either,
    # and the merged matrix here is ~128M stored values -- about 2 GB as text,
    # written and re-parsed on every run, against ~250 MB compressed.
    sp.save_npz(out / "counts.npz", M.tocsr(), compressed=True)
    (out / "features.tsv").write_text("\n".join(shared) + "\n")
    (out / "barcodes.tsv").write_text("\n".join(meta["cell_id"]) + "\n")
    meta.to_csv(out / "metadata.csv", index=False)

    print(f"\n{M.shape[0]:,} cells x {M.shape[1]:,} genes -> {out}")
    print(meta.groupby(["dataset", "population"]).size().to_string())
    print("\nDepth by population -- --downsample auto will thin to the lowest of")
    print("these, or to the reference's median if that is lower still:")
    dep = pd.Series(np.asarray(M.sum(axis=1)).ravel(),
                    index=meta["population"].to_numpy())
    print(dep.groupby(level=0).median().round(0).to_string())
    print("\nNext -- one reference, one embedding, one null, one floor:")
    print(f"  python analysis/06_composition.py --h5ad <HLCA> --engineered {out} \\")
    print("      --lineage AT2 --genotype-col population --downsample auto \\")
    print("      --cell-calls --tag merged --outdir results/merged")
    print("\nThere is no --corrected-label here on purpose: with populations from")
    print("two studies, a paired contrast is only meaningful inside one of them.")
    print("Read the per-population table; take paired contrasts from the")
    print("single-dataset runs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
