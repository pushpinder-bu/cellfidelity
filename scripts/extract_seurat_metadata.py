"""Pull the per-cell metadata out of a Seurat .RDS without R and without
loading the matrices.

    python scripts/extract_seurat_metadata.py OBJECT.RDS cells.csv.gz

Works on an *uncompressed* RDS (the first two bytes are "X\\n"); the expression
vectors are skipped with a seek, so a 4 GB object needs well under 1 GB of
memory. Written for GSE277968, whose only deposit is one Seurat v5 object.

The walker stops at the first closure it meets (R bytecode is not parsed). In a
Seurat object that is inside `commands` or `tools`, after every slot this
script needs, and the slots read before it are kept.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rds_walk import R, Node  # noqa: E402

NA_INT = -2147483648


def read_slots(path):
    sys.setrecursionlimit(100000)
    r = R(path)
    slots = {}
    top = r.i()
    if top & 0xFF != 25:
        raise SystemExit("top-level object is not S4; is this a Seurat object?")
    flags = r.i()
    try:
        while flags & 0xFF == 2:
            if flags & 0x200:
                r.attrs()
            tag = r.item() if flags & 0x400 else None
            slots[tag] = r.item()
            flags = r.i()
    except SystemExit as e:
        print(f"  stopped after {list(slots)[-1]!r}: {e}")
    return slots


def metadata_frame(md):
    out = {}
    for name, col in zip(md.a["names"].v, md.v):
        v = col.v
        if isinstance(v, list):
            out[name] = pd.Series(v, dtype="object")
        elif "levels" in col.a:
            lv = np.array(col.a["levels"].v, dtype=object)
            codes = np.asarray(v).astype(np.int64)
            out[name] = pd.Series(
                np.where(codes == NA_INT, None, lv[np.clip(codes, 1, len(lv)) - 1]),
                dtype="object")
        else:
            out[name] = pd.Series(np.asarray(v).astype(
                float if v.dtype.kind == "f" else np.int64))
    df = pd.DataFrame(out)
    rn = md.a.get("row.names")
    if rn is not None and isinstance(rn.v, list):
        df.index = rn.v
    return df


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    slots = read_slots(sys.argv[1])
    if "meta.data" not in slots:
        raise SystemExit("no meta.data slot was reached")
    df = metadata_frame(slots["meta.data"])
    df.to_csv(sys.argv[2])
    counts = slots["assays"].v[0].a["layers"].v[0] if "assays" in slots else None
    dim = [int(x) for x in np.asarray(counts.a["Dim"].v)] if isinstance(counts, Node) else "?"
    print(f"{len(df):,} cells x {df.shape[1]} columns -> {sys.argv[2]}  (first layer dim {dim})")
