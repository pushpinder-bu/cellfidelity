"""Pseudobulk centroids from a Seurat .RDS without R, on a small machine.

    python scripts/seurat_centroids.py --rds X.Rds \
        --groups "orig.ident" "orig.ident+Phase" --outdir out/ [--assay RNA]

The Python twin of `scripts/export_centroids.R`, for a machine with no R. It
writes the same two files per grouping, in the same format and with the same
normalisation, so a centroid made here and one made there are comparable:

    centroids_<slug>.csv.gz   genes x groups, mean of log1p(CP10K) from COUNTS
    groups_<slug>.csv         group, n_cells, and the columns that made it

Why it streams. The machine this was written for has 2 GB of RAM and a 17,000
cell object has tens of millions of stored values. A dgCMatrix is
column-major and cells are columns, so the file can be read one block of
columns at a time and folded straight into a genes x groups accumulator; peak
memory is the block, not the matrix. A compressed .Rds is decompressed once to
`--tmpdir` because the second pass seeks, and is deleted unless --keep-tmp.

Two refusals, both paid for elsewhere in this project:

* **SCT and `integrated` are rejected by name.** Their counts layer is
  integer-valued and will pass any numeric raw-count check while being model
  residuals with the batch structure already removed.
* **`data` is not used.** Normalisation is recomputed from counts, so two
  objects normalised differently before they reached here still produce
  comparable centroids.

Every run checks the matrix it read against the object's own metadata:
column sums must equal `nCount_RNA` and stored values per column must equal
`nFeature_RNA`, cell for cell. A reader that silently mis-parses a sparse
matrix is the failure this guards against, and it is not hypothetical --
rds_walk had two such bugs the week this was written.
"""
from __future__ import annotations

import argparse
import bz2
import gzip
import lzma
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rds_walk as rw  # noqa: E402
from extract_seurat_metadata import metadata_frame  # noqa: E402
from survey_seurat import names_of, slots_of  # noqa: E402

REFUSED = {"SCT", "integrated", "INTEGRATED"}


def decompress(src: Path, tmpdir: Path) -> tuple[Path, bool]:
    head = src.open("rb").read(6)
    op = (gzip.open if head.startswith(b"\x1f\x8b") else
          bz2.open if head.startswith(b"BZh") else
          lzma.open if head.startswith(b"\xfd7zXZ\x00") else None)
    if op is None:
        return src, False
    tmpdir.mkdir(parents=True, exist_ok=True)
    dst = tmpdir / (src.stem + ".plain.rds")
    if not dst.exists():
        print(f"  decompressing to {dst} ...", flush=True)
        with op(src, "rb") as fi, dst.open("wb") as fo:
            shutil.copyfileobj(fi, fo, length=1 << 24)
    return dst, True


def vector(node, f, dtype) -> np.ndarray:
    """A whole vector, whether the walk kept it or stubbed it."""
    v = node.v if isinstance(node, rw.Node) else node
    if isinstance(v, np.ndarray):
        return v.astype(dtype.newbyteorder("="), copy=False)
    return np.fromfile(f, dtype=dtype, count=v.n, offset=v.off).astype(
        dtype.newbyteorder("="), copy=False)


def slice_of(stub_or_arr, f, dtype, start, stop) -> np.ndarray:
    v = stub_or_arr.v if isinstance(stub_or_arr, rw.Node) else stub_or_arr
    if isinstance(v, np.ndarray):
        return v[start:stop].astype(dtype.newbyteorder("="), copy=False)
    with f.open("rb") as fh:
        fh.seek(v.off + start * dtype.itemsize)
        return np.frombuffer(fh.read((stop - start) * dtype.itemsize),
                             dtype=dtype).astype(dtype.newbyteorder("="), copy=False)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rds", required=True)
    ap.add_argument("--groups", nargs="+", required=True, help='e.g. "orig.ident" "orig.ident+Phase"')
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--assay", default="RNA")
    ap.add_argument("--min-cells", type=int, default=20)
    ap.add_argument("--block", type=int, default=2000, help="cells per streamed block")
    ap.add_argument("--tmpdir", default=None)
    ap.add_argument("--keep-tmp", action="store_true")
    args = ap.parse_args()
    if args.assay in REFUSED:
        raise SystemExit(f"{args.assay} holds corrected counts, not raw ones. Use --assay RNA.")

    src = Path(args.rds)
    tmpdir = Path(args.tmpdir) if args.tmpdir else Path.home() / "rds_tmp"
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

        with plain.open("rb") as fh:
            nrow, ncol = (int(x) for x in np.asarray(counts.a["Dim"].v))
            dn = counts.a["Dimnames"]
            genes = np.asarray([str(x) for x in dn.v[0].v])
            cells = np.asarray([str(x) for x in dn.v[1].v]) if isinstance(dn.v[1], rw.Node) else None
            p = vector(counts.a["p"], fh, np.dtype(">i4")).astype(np.int64)
        print(f"  {args.assay} counts: {nrow:,} genes x {ncol:,} cells, {p[-1]:,} stored values")
        if len(genes) != nrow:
            raise SystemExit(f"{len(genes)} gene names for {nrow} rows")
        if len(md) != ncol:
            raise SystemExit(f"metadata has {len(md)} rows for {ncol} cells")
        if cells is not None and list(md.index[:50]) != list(cells[:50]):
            print("  NOTE: metadata row names and matrix column names differ; using file order")

        specs = []
        for spec in args.groups:
            cols = spec.split("+")
            missing = [c for c in cols if c not in md.columns]
            if missing:
                print(f"  SKIP {spec}: no column {missing}")
                continue
            key = md[cols[0]].astype(str)
            for c in cols[1:]:
                key = key + "|" + md[c].astype(str)
            vc = key.value_counts()
            keep = sorted(vc[vc >= args.min_cells].index)
            print(f"  {spec}: {len(vc)} groups, {len(keep)} with >= {args.min_cells} cells")
            if keep:
                idx = pd.Index(keep)
                specs.append((spec, cols, idx, idx.get_indexer(key.to_numpy()), np.asarray(vc[keep])))
        if not specs:
            raise SystemExit("no grouping survived --min-cells")

        acc = [np.zeros((nrow, len(idx)), dtype=np.float64) for _, _, idx, _, _ in specs]
        tot = np.zeros(ncol); nnz = np.zeros(ncol, dtype=np.int64)
        I, X = counts.a["i"], counts.a["x"]
        for c0 in range(0, ncol, args.block):
            c1 = min(c0 + args.block, ncol)
            lo, hi = int(p[c0]), int(p[c1])
            if hi == lo:
                continue
            ii = slice_of(I, plain, np.dtype(">i4"), lo, hi).astype(np.int64)
            xx = slice_of(X, plain, np.dtype(">f8"), lo, hi)
            ptr = p[c0:c1 + 1] - lo
            col = np.repeat(np.arange(c0, c1), np.diff(ptr))
            sums = np.add.reduceat(xx, ptr[:-1]) if hi > lo else np.zeros(c1 - c0)
            sums[np.diff(ptr) == 0] = 0.0
            tot[c0:c1] = sums
            nnz[c0:c1] = np.diff(ptr)
            with np.errstate(divide="ignore", invalid="ignore"):
                ln = np.log1p(xx / np.repeat(np.where(sums > 0, sums, 1.0), np.diff(ptr)) * 1e4)
            for k, (_, _, idx, assign, _) in enumerate(specs):
                g = assign[col]
                ok = g >= 0
                if ok.any():
                    np.add.at(acc[k], (ii[ok], g[ok]), ln[ok])
            print(f"    cells {c1:,}/{ncol:,}", flush=True)

        for name, want in (("nCount_RNA", tot), ("nFeature_RNA", nnz)):
            if name in md.columns:
                have = md[name].to_numpy(float)
                bad = int((~np.isclose(have, want)).sum())
                print(f"  check {name}: {'OK' if bad == 0 else f'{bad:,} of {ncol:,} cells DISAGREE'}")
                if bad:
                    raise SystemExit("the matrix as read does not reproduce the object's own metadata")

        out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
        for k, (spec, cols, idx, _, n) in enumerate(specs):
            M = acc[k] / n[None, :]
            slug = "".join(ch if ch.isalnum() else "_" for ch in spec).strip("_")
            df = pd.DataFrame(M, columns=list(idx)); df.insert(0, "gene", genes)
            df.to_csv(out / f"centroids_{slug}.csv.gz", index=False)
            gi = pd.DataFrame({"group": list(idx), "n_cells": n.astype(int)})
            parts = [s.split("|") for s in idx]
            for j, c in enumerate(cols):
                gi[c] = [q[j] for q in parts]
            gi.to_csv(out / f"groups_{slug}.csv", index=False)
            print(f"  wrote {out}/centroids_{slug}.csv.gz  ({M.shape[0]:,} x {M.shape[1]})")
    finally:
        if made and not args.keep_tmp and plain.exists():
            plain.unlink()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
