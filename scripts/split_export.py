"""Cut one merged export into batches that fit in memory, without changing it.

    python scripts/split_export.py --export data/merged_panel_ann --max-cells 30000

`analysis/06_composition.py` holds every population as a dense matrix, so a
merged export of 150,000 cells does not fit where one of 30,000 does. This
writes `<export>/batches/batch_01`, `batch_02`, ... each a complete export
with the SAME features.tsv, taking whole datasets in the order they appear.

Why that is not "scoring separately". What makes two runs incomparable is a
different gene set, a different depth, or a different reference. Every batch
here has the merged export's gene list, so the reference is harmonised to the
same genes; the depth is pinned by the caller; the reference cells are drawn
with the same seed. The reference side of every batch is then the same
computation, and that is checkable: the held-out control rows of all batches
must agree. If they do not, the batches may not be quoted together.

A dataset larger than --max-cells gets a batch to itself and is reported.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp


def plan(sizes: dict[str, int], max_cells: int) -> list[list[str]]:
    """Greedy, in the given order: start a new batch when the next dataset
    would overflow the current one."""
    batches, cur, n = [], [], 0
    for name, k in sizes.items():
        if cur and n + k > max_cells:
            batches.append(cur); cur, n = [], 0
        cur.append(name); n += k
    if cur:
        batches.append(cur)
    return batches


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--export", required=True)
    ap.add_argument("--by", default="dataset")
    ap.add_argument("--max-cells", type=int, default=30000)
    args = ap.parse_args()

    src = Path(args.export)
    meta = pd.read_csv(src / "metadata.csv", low_memory=False)
    if args.by not in meta.columns:
        raise SystemExit(f"{src}/metadata.csv has no {args.by!r} column")
    M = sp.load_npz(src / "counts.npz").tocsr()
    cells = np.array([l for l in (src / "barcodes.tsv").read_text().split("\n") if l])
    if not (M.shape[0] == len(meta) == len(cells)):
        raise SystemExit("counts, metadata and barcodes disagree on the number of cells")

    key = meta[args.by].astype(str).to_numpy()
    sizes = {k: int((key == k).sum()) for k in pd.unique(key)}
    batches = plan(sizes, args.max_cells)
    root = src / "batches"
    if root.exists():
        shutil.rmtree(root)
    rows = []
    for b, names in enumerate(batches, 1):
        d = root / f"batch_{b:02d}"
        d.mkdir(parents=True)
        m = np.isin(key, names)
        sp.save_npz(d / "counts.npz", M[m], compressed=True)
        shutil.copyfile(src / "features.tsv", d / "features.tsv")
        (d / "barcodes.tsv").write_text("\n".join(cells[m]) + "\n")
        meta[m].to_csv(d / "metadata.csv", index=False)
        n = int(m.sum())
        over = "   <-- one dataset, larger than --max-cells" if n > args.max_cells else ""
        print(f"batch_{b:02d}: {n:>7,} cells  {', '.join(names)}{over}")
        rows += [(f"batch_{b:02d}", k, sizes[k]) for k in names]
    pd.DataFrame(rows, columns=["batch", args.by, "n_cells"]).to_csv(
        root / "batches.tsv", sep="\t", index=False)
    if sum(r[2] for r in rows) != M.shape[0]:
        raise SystemExit("cells were lost in the split")
    print(f"\n{len(batches)} batches under {root}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
