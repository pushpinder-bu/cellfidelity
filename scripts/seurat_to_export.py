"""Write the pipeline's engineered export from a Seurat .RDS, without R.

    python scripts/seurat_to_export.py --rds X.Rds --outdir data/iat1_d1 \
        [--assay RNA] [--keep-cols orig.ident Phase] [--population orig.ident]

The Python twin of `scripts/seurat_export.R`, for a machine with no R. It
writes what `cellfidelity.io.load_engineered` reads:

    counts.npz     cells x genes, CSR, raw integer counts
    features.tsv   gene symbols, one per line, in matrix column order
    barcodes.tsv   cell barcodes, one per line, in matrix row order
    metadata.csv   one row per cell, in the same order, with `cell_id`

Why .npz and not .mtx
---------------------
`seurat_export.R` and `merge_exports.py` write MatrixMarket text. A 17,000
cell object has tens of millions of stored values, and the immune compendium
in this project has 343,976 cells -- roughly 20 GB of text, which has to be
written, copied to the cluster and re-parsed on every run. The same matrix as
a compressed CSR .npz is a couple of hundred megabytes and loads in seconds.
`load_engineered` reads either, so every existing export still works and the
canonical runs still reproduce byte for byte.

Why there is no transpose
-------------------------
A dgCMatrix is column-major (CSC) and Seurat stores genes x cells, so its
`i`, `p`, `x` slots are the row indices, row pointers and values of the SAME
matrix read as cells x genes in CSR. The export is a relabelling, not a
transpose: nothing is sorted, copied twice or held in both orientations.

Refusals and checks, both inherited from seurat_centroids.py and both paid
for elsewhere in this project:

* **SCT and `integrated` are rejected by name.** Their counts layer is
  integer-valued and passes any numeric raw-count test while being model
  residuals with the batch structure already removed.
* Every run checks the matrix it read against the object's own metadata:
  column sums must equal `nCount_RNA` and stored values per column must equal
  `nFeature_RNA`, cell for cell. A reader that silently mis-parses a sparse
  matrix is the failure this guards against, and it is not hypothetical --
  rds_walk had three such bugs in the fortnight this was written.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rds_walk as rw  # noqa: E402
from extract_seurat_metadata import metadata_frame  # noqa: E402
from survey_seurat import names_of, slots_of  # noqa: E402
from seurat_centroids import REFUSED, decompress, default_tmpdir, slice_of, vector  # noqa: E402


# Refused by name at export. Anchored where it matters so that, say, a gene
# called ANNOTATION1 or a sample named "predicted" is not caught by accident.
DERIVED = re.compile(
    r"^predicted\.|^prediction\.score|^mapping\.score$|^ref\.|"
    r"^Hb_|^Mouse_Adult_|^SP_Cluster|^Early_CD4SP|"
    r"_snn_res|^seurat_clusters$|^old\.ident$|^annotation$|"
    r"^iAEC2\.|^differ_long$|"
    r"\.cells$|\.Cells$|^Th\d|^Treg|^Naive|^Temra$|^Tfh$|^MAIT|^NK\.|"
    r"^Myeloid|^B\.cells$|^Progenitor|^Exhausted|^Terminal|^HLAneg|^DN\.|^gd\.",
    re.IGNORECASE)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rds", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--assay", default="RNA")
    ap.add_argument("--keep-cols", nargs="*", default=None,
                    help="metadata columns to carry (default: everything that is "
                         "not a per-cell score, i.e. <200 distinct values)")
    ap.add_argument("--allow-derived", nargs="*", default=(),
                    help="carry these reference-derived or clustering columns anyway, "
                         "named one by one. Nothing in the pipeline may consume them; "
                         "this exists so a column can be kept for a figure, deliberately.")
    ap.add_argument("--population", default=None,
                    help="metadata column(s), joined with '+', copied to a "
                         "`population` column for --genotype-col population")
    ap.add_argument("--block", type=int, default=20000, help="cells per streamed block")
    ap.add_argument("--tmpdir", default=None,
                    help="where the decompressed copy goes (default: _rds_tmp beside "
                         "--outdir; never the home directory)")
    ap.add_argument("--keep-tmp", action="store_true",
                    help="leave the decompressed copy in place for a second run")
    args = ap.parse_args()

    import scipy.sparse as sp

    if args.assay in REFUSED:
        raise SystemExit(f"{args.assay} holds corrected counts, not raw ones. Use --assay RNA.")

    src = Path(args.rds)
    tmpdir = Path(args.tmpdir) if args.tmpdir else default_tmpdir(args.outdir)
    plain, made = decompress(src, tmpdir)
    try:
        slots = slots_of(plain)
        md = metadata_frame(slots["meta.data"])
        assays = slots["assays"]
        names = names_of(assays)
        if args.assay not in names:
            raise SystemExit(f"no assay {args.assay!r}; have {names}")
        assay = assays.v[names.index(args.assay)]
        counts = assay.a.get("counts")
        if counts is None:
            lay = assay.a.get("layers")
            counts = lay.v[names_of(lay).index("counts")] if lay is not None else None
        if counts is None:
            raise SystemExit(f"assay {args.assay!r} has no counts layer")

        # Seurat v5 keeps the dimnames OUT of the matrix: `layers$counts` has
        # Dimnames = list(NULL, NULL) and the names live in the assay's
        # `features` and `cells` slots, each a LogMap whose ROWNAMES are the
        # names (note the lowercase `dimnames` attribute on those, against the
        # matrix's capitalised `Dimnames`). A v3/v4 assay carries them on the
        # matrix as usual. Both shapes are read here; the v5 one is what the
        # iCD4 object turned out to be, and the old code died on
        # `dn.v[0].v` with AttributeError: 'NoneType'.
        def _logmap_rownames(node):
            if node is None:
                return None
            dn_ = node.a.get("dimnames") or node.a.get("Dimnames")
            if dn_ is None or not dn_.v or dn_.v[0] is None:
                return None
            return np.asarray([str(x) for x in dn_.v[0].v])

        with plain.open("rb") as fh:
            nrow, ncol = (int(x) for x in np.asarray(counts.a["Dim"].v))
            dn = counts.a.get("Dimnames")
            g0 = dn.v[0] if dn is not None and dn.v else None
            c0 = dn.v[1] if dn is not None and len(getattr(dn, "v", [])) > 1 else None

            genes = (np.asarray([str(x) for x in g0.v]) if isinstance(g0, rw.Node)
                     else _logmap_rownames(assay.a.get("features")))
            if genes is None:
                raise SystemExit(
                    f"assay {args.assay!r} has no gene names: the counts matrix has "
                    "no Dimnames and the assay has no `features` slot to take them "
                    "from. Not guessable -- inspect the object.")

            cells = (np.asarray([str(x) for x in c0.v]) if isinstance(c0, rw.Node)
                     else _logmap_rownames(assay.a.get("cells")))
            if cells is None:
                cells = np.asarray(md.index.astype(str))
            p = vector(counts.a["p"], fh, np.dtype(">i4")).astype(np.int64)
        nnz = int(p[-1])
        print(f"  {args.assay} counts: {nrow:,} genes x {ncol:,} cells, {nnz:,} stored values")
        if len(genes) != nrow:
            raise SystemExit(f"{len(genes)} gene names for {nrow} rows")
        if len(md) != ncol:
            raise SystemExit(f"metadata has {len(md)} rows for {ncol} cells")

        # The dgCMatrix arrays ARE the cells x genes CSR arrays. Read them in
        # blocks so peak memory is the block plus the two output arrays, not
        # the decompressed object.
        indices = np.empty(nnz, dtype=np.int32)
        data = np.empty(nnz, dtype=np.int32)
        tot = np.zeros(ncol, dtype=np.float64)
        I, X = counts.a["i"], counts.a["x"]
        for c0 in range(0, ncol, args.block):
            c1 = min(c0 + args.block, ncol)
            lo, hi = int(p[c0]), int(p[c1])
            if hi > lo:
                ii = slice_of(I, plain, np.dtype(">i4"), lo, hi)
                xx = slice_of(X, plain, np.dtype(">f8"), lo, hi)
                if not np.allclose(xx, np.round(xx)):
                    raise SystemExit(
                        f"{args.assay} counts are not whole numbers -- this is "
                        "normalised or corrected data, not raw counts")
                indices[lo:hi] = ii
                data[lo:hi] = np.round(xx).astype(np.int32)
                ptr = p[c0:c1 + 1] - lo
                sums = np.add.reduceat(xx, ptr[:-1])
                sums[np.diff(ptr) == 0] = 0.0
                tot[c0:c1] = sums
            print(f"    cells {c1:,}/{ncol:,}", flush=True)

        nnz_per_cell = np.diff(p)
        for name, want in (("nCount_RNA", tot), ("nFeature_RNA", nnz_per_cell)):
            if name in md.columns:
                bad = int((~np.isclose(md[name].to_numpy(float), want)).sum())
                print(f"  check {name}: {'OK' if bad == 0 else f'{bad:,} of {ncol:,} cells DISAGREE'}")
                if bad:
                    raise SystemExit("the matrix as read does not reproduce the object's own metadata")

        M = sp.csr_matrix((data, indices, p), shape=(ncol, nrow))
        M.sort_indices()

        out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
        sp.save_npz(out / "counts.npz", M, compressed=True)
        (out / "features.tsv").write_text("\n".join(genes) + "\n")
        (out / "barcodes.tsv").write_text("\n".join(cells) + "\n")

        # Per-cell QC columns are always carried, whatever their cardinality.
        # They are the audit trail: nCount_RNA and nFeature_RNA are what the
        # integrity check above compares against, so an export that drops them
        # cannot be re-checked downstream. The first version of this script
        # filtered on distinct values alone and silently lost both.
        ALWAYS = ["nCount_RNA", "nFeature_RNA", "percent.mito", "percent_mito",
                  "percent.mt", "nCount_SCT", "nFeature_SCT"]
        keep = args.keep_cols
        if keep is None:
            keep = [c for c in md.columns
                    if md[c].dtype == object or md[c].nunique() < 200]
        keep = list(dict.fromkeys([c for c in ALWAYS if c in md.columns] + list(keep)))

        # A column that already says what these cells are cannot be an input to
        # a method whose job is to say what these cells are. Two kinds qualify:
        # labels transferred from a reference (Azimuth `predicted.*`, Seurat
        # `AddModuleScore` signatures, the `Hb_*` Habermann scores that ride
        # along in every object this lab produces), and labels derived by
        # clustering these same cells (`*_snn_res.*`, `seurat_clusters`,
        # `annotation`). Carrying them is how a circular result gets written by
        # accident: the first iLM attempt used `Hb_*` columns for exactly one
        # run before anyone noticed. They are refused by name, loudly, and
        # --allow-derived takes them back one at a time.
        allowed = set(args.allow_derived or ())
        refused = [c for c in keep
                   if c not in allowed and DERIVED.search(str(c))]
        if refused:
            keep = [c for c in keep if c not in set(refused)]
            print(f"  REFUSED {len(refused)} reference-derived or clustering "
                  f"columns, which cannot be inputs:")
            for c in refused:
                print(f"      {c}")
            print("    (--allow-derived NAME ... to carry one anyway)")
        meta = md[[c for c in keep if c in md.columns]].copy()
        meta.insert(0, "cell_id", cells)
        if args.population:
            cols = args.population.split("+")
            miss = [c for c in cols if c not in md.columns]
            if miss:
                raise SystemExit(f"--population names missing columns: {miss}")
            meta["population"] = md[cols].astype(str).agg("_".join, axis=1).to_numpy()
            print(f"  population: {meta['population'].nunique()} values -> "
                  f"{sorted(meta['population'].unique())[:8]}")
        meta.to_csv(out / "metadata.csv", index=False)
        # Which file these cells came from, written beside them. An export
        # folder is otherwise only as trustworthy as the name someone gave it.
        st = src.stat()
        (out / "source.json").write_text(json.dumps({
            "rds": str(src.resolve()), "bytes": st.st_size,
            "modified": datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds"),
            "assay": args.assay, "n_cells": int(M.shape[0]), "n_genes": int(M.shape[1]),
            "total_counts": int(M.sum()),
        }, indent=2) + "\n")
        print(f"  wrote {out}/counts.npz  ({M.shape[0]:,} cells x {M.shape[1]:,} genes), "
              f"{len(meta.columns)} metadata columns")
    finally:
        if made and not args.keep_tmp and plain.exists():
            plain.unlink()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
