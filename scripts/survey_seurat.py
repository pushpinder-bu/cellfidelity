"""What is in a Seurat .RDS, without R and without loading the matrices.

    python scripts/survey_seurat.py OBJECT.RDS [OBJECT2.RDS ...] [--out DIR]

Prints, per object: cells and genes, the assays and their layers with the
dimensions of each, whether a raw-count layer is present, the species inferred
from gene symbols, every metadata column with a small number of values and
their counts, and the reductions. With --out it also writes the per-cell
metadata to DIR/<name>_cells.csv.gz.

Why this exists. A fidelity score cannot be computed from an object that has
no raw counts (depth matching thins counts and is meaningless on normalised
data, trap 10), and cannot be compared with the Human Lung Cell Atlas if the
cells are mouse. Both are properties of the file, both are invisible in a
folder listing, and both have cost this project a run before. This answers
them in a minute per object instead of a queue job.

Handles gzip/bzip2/xz-compressed RDS (Seurat's default `saveRDS` is gzip) by
streaming; the walker only ever seeks forward, so no temporary copy is made.
The walk stops at the first R closure, which in a Seurat object sits in
`commands` or `tools`, after every slot read here.
"""
from __future__ import annotations

import argparse
import bz2
import gzip
import lzma
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rds_walk as rw  # noqa: E402
from extract_seurat_metadata import metadata_frame  # noqa: E402

# Human HGNC symbols are upper case (SFTPC); mouse MGI symbols are title case
# (Sftpc). A marker list is not enough: an object whose first few thousand
# symbols happen to miss the list reports "unclear", which is what the first
# version did on a plainly mouse object (iLM Dataset1, 15 Dec). Counting the
# casing of every symbol cannot miss.


def opener(path: Path):
    head = path.open("rb").read(6)
    if head.startswith(b"\x1f\x8b"):
        return gzip.open(path, "rb")
    if head.startswith(b"BZh"):
        return bz2.open(path, "rb")
    if head.startswith(b"\xfd7zXZ\x00"):
        return lzma.open(path, "rb")
    return path.open("rb", buffering=1 << 22)


def slots_of(path: Path) -> dict:
    """Top-level S4 slots, in file order, keeping what was read before any stop."""
    sys.setrecursionlimit(100000)
    r = rw.R.__new__(rw.R)
    r.f, r.refs = opener(path), []
    if r.f.read(2) != b"X\n":
        raise SystemExit(f"{path.name}: not an XDR RDS after decompression")
    ver, r.wr, _ = r.i(), r.i(), r.i()
    if ver == 3:
        r.f.read(r.i())
    out, stopped = {}, None
    if r.i() & 0xFF != 25:
        raise SystemExit(f"{path.name}: top-level object is not S4")
    flags = r.i()
    try:
        while flags & 0xFF == 2:
            if flags & 0x200:
                r.attrs()
            tag = r.item() if flags & 0x400 else None
            out[tag] = r.item()
            flags = r.i()
    except Exception as e:                       # noqa: BLE001 - any malformed tail
        stopped = f"{type(e).__name__}: {str(e)[:90]}"
    out["__stopped__"] = stopped
    return out


def dim_of(node) -> list | None:
    if isinstance(node, rw.Node) and "Dim" in node.a:
        return [int(x) for x in np.asarray(node.a["Dim"].v)]
    return None


def names_of(node) -> list:
    n = node.a.get("names") if isinstance(node, rw.Node) else None
    return list(n.v) if n is not None else []


def layer_report(assay) -> list[tuple[str, list | None, str]]:
    """(layer name, dim, 'counts-like' | 'not integer' | 'unknown') per layer."""
    rows = []
    lay = assay.a.get("layers") if isinstance(assay, rw.Node) else None
    if lay is not None:                                            # Seurat v5
        for name, obj in zip(names_of(lay), lay.v):
            rows.append((name, dim_of(obj), integerness(obj)))
        return rows
    for name in ("counts", "data", "scale.data"):                  # Seurat v3/v4
        obj = assay.a.get(name)
        if obj is not None:
            rows.append((name, dim_of(obj), integerness(obj)))
    return rows


def integerness(obj) -> str:
    """Are the stored values whole numbers? Reads the value vector if it is small."""
    if not isinstance(obj, rw.Node):
        return "unknown"
    x = obj.a.get("x")
    v = x.v if isinstance(x, rw.Node) else None
    if isinstance(v, rw.Stub):
        v = v.head                       # the first 4,096 stored values
    if isinstance(v, np.ndarray) and v.size:
        s = v[: min(v.size, 200_000)].astype(float)
        return "counts-like" if np.allclose(s, np.round(s)) else "NOT integer"
    return "unknown"


def species(genes) -> str:
    g = [str(x) for x in genes if str(x)[:1].isalpha()]
    if not g:
        return "unknown"
    up = sum(1 for x in g if x.isupper())
    title = sum(1 for x in g if x[:1].isupper() and x[1:].islower())
    if up > 4 * title:
        return "human"
    if title > 4 * up:
        return f"MOUSE  <-- not scoreable against the human atlas ({title:,}/{len(g):,} title-case symbols)"
    return f"unclear ({up:,} upper-case, {title:,} title-case of {len(g):,})"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("objects", nargs="+")
    ap.add_argument("--out", default=None, help="also write <name>_cells.csv.gz here")
    ap.add_argument("--max-values", type=int, default=12,
                    help="list the values of a metadata column with at most this many")
    args = ap.parse_args()
    for p in map(Path, args.objects):
        print("=" * 78)
        print(p)
        s = slots_of(p)
        md = s.get("meta.data")
        df = metadata_frame(md) if md is not None else pd.DataFrame()
        assays = s.get("assays")
        genes = []
        if assays is not None:
            for aname, assay in zip(names_of(assays), assays.v):
                feats = assay.a.get("features")
                gl = list(feats.a["names"].v) if isinstance(feats, rw.Node) and "names" in feats.a else []
                if not gl:
                    # Seurat v3/v4: the symbols are the matrix's own row names.
                    lays = assay.a.get("layers")
                    cand = list(lays.v) if lays is not None else [
                        assay.a.get(k) for k in ("counts", "data") if assay.a.get(k) is not None]
                    for lay in cand:
                        dn = lay.a.get("Dimnames") if isinstance(lay, rw.Node) else None
                        rows = dn.v[0] if dn is not None and dn.v else None
                        if isinstance(rows, rw.Node) and isinstance(rows.v, list):
                            gl = list(rows.v); break
                genes = genes or gl
                print(f"  assay {aname!r}: {len(gl):,} features" if gl else f"  assay {aname!r}")
                for lname, d, kind in layer_report(assay):
                    print(f"      layer {lname:<14} dim {d}   {kind}")
        print(f"  cells {len(df):,}" + (f"   genes {len(genes):,}   species {species(genes)}" if genes else ""))
        red = s.get("reductions")
        if red is not None:
            print("  reductions:", ", ".join(names_of(red)) or "none")
        for c in df.columns:
            u = df[c].nunique(dropna=False)
            if u <= args.max_values:
                vc = df[c].value_counts(dropna=False)
                print(f"  {c} ({u}): " + ", ".join(f"{k}={v:,}" for k, v in vc.items()))
            elif df[c].dtype == object:
                print(f"  {c}: {u:,} values, e.g. " + ", ".join(map(str, df[c].dropna().unique()[:4])))
            else:
                print(f"  {c}: {df[c].min():.1f} to {df[c].max():.1f}, median {df[c].median():.1f}")
        if s.get("__stopped__"):
            print(f"  [walk stopped in the tail: {s['__stopped__']}]")
        if args.out and len(df):
            o = Path(args.out); o.mkdir(parents=True, exist_ok=True)
            # Two folders called Dataset2 overwrote each other on the first
            # run; the grandparent is what tells iAT1/Dataset2 from iLM/Dataset2.
            dst = o / f"{p.parent.parent.name}_{p.parent.name}_{p.stem}_cells.csv.gz"
            df.to_csv(dst)
            print(f"  -> {dst}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
