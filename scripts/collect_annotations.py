"""Find the Cell Ranger gene list behind each Seurat object in a manifest.

    python scripts/collect_annotations.py --manifest MANIFEST --out DIR [--root-marker project_workspace]

Why. A Seurat object keeps only the genes that were detected in its own cells,
so the gene list of an object depends on what the cells express. Intersecting
eighteen such objects left 13,085 genes and removed SCGB1A1, KRT5, AFP, ALB
and SERPINA1 -- the genes that say a cell is something other than the target.
A gene can be missing from an object for two different reasons, and only one
of them is a zero:

  * it is in the annotation the reads were counted against, and no cell
    expressed it  -> a true zero, and it may be filled in as one;
  * it is not in that annotation at all (an older or newer gene model, a
    renamed symbol)  -> not measured, and it must not be filled in.

The object cannot tell these apart. Cell Ranger's own `features.tsv.gz` /
`genes.tsv` can: it lists every gene in the annotation, detected or not.

This script only reads those small files. For each manifest line
`<name> <path to .Rds>` it searches the project folder (the path up to and
including the directory after --root-marker) for a filtered matrix and writes

    DIR/<name>.features.tsv     gene id <tab> symbol, every gene in the annotation
    DIR/summary.tsv             name, genes, where it was found, how many matrices agree

Nothing is copied but gene names. Run it on a login node; it takes no memory.
"""
from __future__ import annotations

import argparse
import gzip
import os
import sys
from pathlib import Path

TSV = {"features.tsv.gz", "features.tsv", "genes.tsv", "genes.tsv.gz"}
H5 = {"filtered_feature_bc_matrix.h5", "filtered_gene_bc_matrices_h5.h5"}
PRUNE_PREFIX = ("SC_RNA_", "SC_MULTI_", "_", ".")


def read_tsv(p: Path) -> list[tuple[str, str]]:
    op = gzip.open if p.name.endswith(".gz") else open
    out = []
    with op(p, "rt") as f:
        for line in f:
            q = line.rstrip("\n").split("\t")
            if q and q[0]:
                out.append((q[0], q[1] if len(q) > 1 else q[0]))
    return out


def read_h5(p: Path) -> list[tuple[str, str]]:
    import h5py
    with h5py.File(p, "r") as h:
        if "matrix" in h and "features" in h["matrix"]:
            g = h["matrix"]["features"]
            ids, names = g["id"][:], g["name"][:]
        else:                                   # Cell Ranger 2: one group per genome
            g = h[list(h.keys())[0]]
            ids, names = g["genes"][:], g["gene_names"][:]
    return [(a.decode(), b.decode()) for a, b in zip(ids, names)]


def search(root: Path, max_depth: int, limit: int) -> list[Path]:
    hits, base = [], len(root.parts)
    for d, subdirs, files in os.walk(root):
        depth = len(Path(d).parts) - base
        subdirs[:] = [] if depth >= max_depth else sorted(
            s for s in subdirs if not s.startswith(PRUNE_PREFIX) and "raw_" not in s)
        here = Path(d)
        filtered = "filtered" in d
        for f in files:
            if (f in TSV and filtered) or f in H5:
                hits.append(here / f)
        if len(hits) >= limit:
            break
    return hits[:limit]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--root-marker", default="project_workspace",
                    help="the project folder is the directory just below this one")
    ap.add_argument("--max-depth", type=int, default=9)
    ap.add_argument("--limit", type=int, default=4, help="matrices to compare per project")
    args = ap.parse_args()

    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    rows, missing = [], []
    for line in Path(args.manifest).read_text().splitlines():
        q = line.split()
        if len(q) < 2 or q[0].startswith("#"):
            continue
        name, rds = q[0], Path(q[1])
        parts = rds.parts
        root = (Path(*parts[:parts.index(args.root_marker) + 2])
                if args.root_marker in parts else rds.parent)
        hits = search(root, args.max_depth, args.limit)
        lists = []
        for h in hits:
            try:
                lists.append((h, read_h5(h) if h.suffix == ".h5" else read_tsv(h)))
            except Exception as e:                       # unreadable file: say so, keep going
                print(f"   {name}: could not read {h}: {e}")
        if not lists:
            print(f"!! {name}: no filtered matrix found under {root}")
            missing.append(name)
            rows.append((name, 0, "", 0, 0))
            continue
        first = lists[0][1]
        same = sum(1 for _, l in lists if l == first)
        (out / f"{name}.features.tsv").write_text("".join(f"{a}\t{b}\n" for a, b in first))
        print(f"   {name:<18} {len(first):>7,} genes   {same} of {len(lists)} matrices agree   {lists[0][0]}")
        if same != len(lists):
            print(f"!! {name}: matrices in this project were counted against different annotations")
        rows.append((name, len(first), str(lists[0][0]), same, len(lists)))

    with (out / "summary.tsv").open("w") as f:
        f.write("name\tgenes\tfound_at\tagree\tcompared\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")
    print(f"\nwrote {out}/summary.tsv")
    if missing:
        print("not found: " + ", ".join(missing) +
              "\nTheir Cell Ranger output is not under the project folder; it has to be located by hand.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
