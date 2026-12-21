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
import hashlib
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


def cache_name(src: Path) -> str:
    """File name for the decompressed copy of `src`.

    Built from the full path, size and modification time -- not from the file
    name. Nearly every object in this lab is called `sc.Rds`, and the first
    version of this cache was keyed on the name alone: a twelve-object export
    wrote the first object's cells twelve times under twelve names, and every
    integrity check passed, because the counts and the metadata they were
    checked against came out of the same wrong file.
    """
    st = src.stat()
    key = f"{src.resolve()}|{st.st_size}|{st.st_mtime_ns}"
    return f"{src.stem}.{hashlib.sha1(key.encode()).hexdigest()[:12]}.plain.rds"


def default_tmpdir(outdir) -> Path:
    """Beside the output, never in $HOME: a decompressed object is several
    gigabytes and a home quota is not."""
    return Path(outdir).resolve().parent / "_rds_tmp"


def decompress(src: Path, tmpdir: Path) -> tuple[Path, bool]:
    head = src.open("rb").read(6)
    op = (gzip.open if head.startswith(b"\x1f\x8b") else
          bz2.open if head.startswith(b"BZh") else
          lzma.open if head.startswith(b"\xfd7zXZ\x00") else None)
    if op is None:
        return src, False
    tmpdir.mkdir(parents=True, exist_ok=True)
    dst = tmpdir / cache_name(src)
    if not dst.exists():
        # Written under another name and renamed when complete, so a copy cut
        # short (a full disk, a killed job) is never mistaken for a whole one.
        part = dst.with_name(dst.name + ".part")
        print(f"  decompressing to {dst} ...", flush=True)
        try:
            with op(src, "rb") as fi, part.open("wb") as fo:
                shutil.copyfileobj(fi, fo, length=1 << 24)
            part.replace(dst)
        except BaseException:
            part.unlink(missing_ok=True)
            raise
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
    ap.add_argument("--downsample", type=float, default=None, metavar="UMI",
                    help="binomially thin every cell to this library size first "
                         "(cells already below it are left alone)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--genes", default=None,
                    help="comma-separated symbols; also write per-cell counts for these")
    ap.add_argument("--extra-meta", default=None,
                    help="CSV with a `cell` column and more per-cell columns to group on; "
                         "the usual source is a previous run's per_cell_genes.csv.gz")
    ap.add_argument("--tmpdir", default=None)
    ap.add_argument("--keep-tmp", action="store_true")
    args = ap.parse_args()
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

        if args.extra_meta:
            ex = pd.read_csv(args.extra_meta)
            if "cell" not in ex.columns:
                raise SystemExit("--extra-meta needs a `cell` column")
            ex = ex.set_index("cell")
            key = pd.Index(cells if cells is not None else md.index.astype(str))
            miss = int((~key.isin(ex.index)).sum())
            if miss:
                raise SystemExit(f"--extra-meta is missing {miss:,} of {len(key):,} cells")
            add = [c for c in ex.columns if c not in md.columns]
            md = md.copy()
            for c in add:
                md[c] = ex.loc[key, c].to_numpy()
            print(f"  --extra-meta added {len(add)} columns: {add[:6]}")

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

        want = [g.strip() for g in args.genes.split(",")] if args.genes else []
        grow = {g: int(np.flatnonzero(genes == g)[0]) for g in want if (genes == g).any()}
        for g in want:
            if g not in grow:
                print(f"  NOTE: gene {g!r} is not in this object")
        per_cell = {g: np.zeros(ncol) for g in grow}

        acc = [np.zeros((nrow, len(idx)), dtype=np.float64) for _, _, idx, _, _ in specs]
        tot = np.zeros(ncol); nnz = np.zeros(ncol, dtype=np.int64)
        raw_tot = np.zeros(ncol)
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
            raw_tot[c0:c1] = sums
            if args.downsample:
                # Binomial thinning, the generative model for sequencing less
                # deeply. Seeded PER CELL so the result does not depend on
                # --block: one shared stream would re-draw every cell when the
                # block size changed (trap 17 is about exactly this).
                for j in range(c1 - c0):
                    a, b = int(ptr[j]), int(ptr[j + 1])
                    if b == a or sums[j] <= args.downsample:
                        continue
                    rng = np.random.default_rng([args.seed, c0 + j])
                    xx[a:b] = rng.binomial(xx[a:b].astype(np.int64),
                                           args.downsample / sums[j]).astype(float)
                sums = np.add.reduceat(xx, ptr[:-1])
                sums[np.diff(ptr) == 0] = 0.0
            tot[c0:c1] = sums
            nnz[c0:c1] = np.diff(ptr)
            with np.errstate(divide="ignore", invalid="ignore"):
                ln = np.log1p(xx / np.repeat(np.where(sums > 0, sums, 1.0), np.diff(ptr)) * 1e4)
            for g, r in grow.items():
                hit = ii == r
                if hit.any():
                    per_cell[g][col[hit]] = xx[hit]
            for k, (_, _, idx, assign, _) in enumerate(specs):
                g = assign[col]
                ok = g >= 0
                if ok.any():
                    np.add.at(acc[k], (ii[ok], g[ok]), ln[ok])
            print(f"    cells {c1:,}/{ncol:,}", flush=True)

        if args.downsample:
            print(f"  thinned to {args.downsample:,.0f} UMI: median library "
                  f"{np.median(raw_tot):,.0f} -> {np.median(tot):,.0f}")
        for name, want in (("nCount_RNA", raw_tot), ("nFeature_RNA", nnz)):
            if name in md.columns:
                have = md[name].to_numpy(float)
                bad = int((~np.isclose(have, want)).sum())
                if name == "nFeature_RNA" and args.downsample:
                    print("  check nFeature_RNA: skipped (thinning drops genes)")
                    continue
                print(f"  check {name}: {'OK' if bad == 0 else f'{bad:,} of {ncol:,} cells DISAGREE'}")
                if bad:
                    raise SystemExit("the matrix as read does not reproduce the object's own metadata")

        out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
        if per_cell:
            cols = {"cell": (cells if cells is not None else md.index.astype(str)),
                    "library_size": tot, "genes_detected": nnz}
            for c in md.columns:
                if md[c].dtype == object or md[c].nunique() < 30:
                    cols[c] = md[c].to_numpy()
            cols.update({f"count_{g}": v for g, v in per_cell.items()})
            pd.DataFrame(cols).to_csv(out / "per_cell_genes.csv.gz", index=False)
            print(f"  wrote {out}/per_cell_genes.csv.gz ({len(grow)} genes)")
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
