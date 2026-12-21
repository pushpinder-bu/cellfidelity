"""One gene space for objects that were filtered and annotated differently.

A processed single-cell object keeps the genes detected in its own cells. Its
gene list is therefore a property of what the cells express, and intersecting
many such lists removes exactly the genes that tell the cells apart: across
eighteen iAT2 objects the intersection kept 13,085 of 29,718 genes and lost
SCGB1A1, KRT5, AFP, ALB and SERPINA1.

A gene can be missing from an object for two reasons, and only one is a zero:

* it is in the annotation the reads were counted against and (almost) no cell
  expressed it -- a true zero, which may be written back as one;
* it is not in that annotation -- not measured, and never to be filled in.
  MT-RNR2 is the cautionary case: present in 8 of those 18 objects at 250 to
  2,100 UMI per cell and absent from the annotation of the other ten.

The annotation's own gene list separates the two, and its Ensembl ids make a
renamed gene (ZCCHC11 / TUT4) one gene again. So:

    universe = ids present in EVERY export's annotation
    a gene of the universe missing from an object = 0 in that object

Nothing here looks at expression values to decide which genes to keep.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def seurat_names(symbols) -> np.ndarray:
    """Gene symbols as Seurat's Read10X + CreateSeuratObject name them:
    underscores become dashes, and a repeated symbol gets .1, .2, ..."""
    s = pd.Series(np.asarray(symbols, dtype=str)).str.replace("_", "-", regex=False)
    k = s.groupby(s).cumcount()
    return np.where(k == 0, s, s + "." + k.astype(str)).astype(str)


def read_annotation(path) -> pd.DataFrame:
    """`id <tab> symbol` per line (what collect_annotations.py writes, or a
    Cell Ranger features.tsv); or one symbol per line, in which case `id` is
    empty and has to be resolved by name."""
    rows = [l.split("\t") for l in Path(path).read_text().splitlines() if l.strip()]
    if not rows:
        raise SystemExit(f"{path} is empty")
    if len(rows[0]) == 1:
        return pd.DataFrame({"id": "", "symbol": [r[0] for r in rows]})
    return pd.DataFrame({"id": [r[0] for r in rows], "symbol": [r[1] for r in rows]})


def name_lookup(annotations) -> dict[str, str]:
    """name -> id over several annotations, keeping only names that mean one
    id everywhere. For exports whose annotation carries symbols only."""
    seen: dict[str, set] = {}
    for a in annotations:
        if not (a["id"] != "").all():
            continue
        for n, i in zip(seurat_names(a["symbol"]), a["id"]):
            seen.setdefault(n, set()).add(i)
        for n, i in zip(a["symbol"].astype(str), a["id"]):
            seen.setdefault(n, set()).add(i)
    return {n: next(iter(v)) for n, v in seen.items() if len(v) == 1}


def resolve(genes, annotation: pd.DataFrame, lookup: dict[str, str] | None = None):
    """Ids for an export's genes, and the id set of its annotation.

    Returns (ids, annotated): `ids[j]` is the id of gene j or "" when it could
    not be placed; `annotated` is every id the annotation holds, detected in
    this object or not.
    """
    genes = np.asarray(genes, dtype=str)
    if (annotation["id"] != "").all():
        m = dict(zip(seurat_names(annotation["symbol"]), annotation["id"]))
        m.update({s: i for s, i in zip(annotation["symbol"].astype(str), annotation["id"])
                  if s not in m})
        annotated = set(annotation["id"])
    else:
        if lookup is None:
            raise SystemExit("a symbol-only annotation needs at least one annotation with ids beside it")
        names = annotation["symbol"].astype(str)
        m = {}
        for n in names:
            i = lookup.get(n) or lookup.get(n.replace("_", "-"))
            if i:
                m[n] = i
                m[n.replace("_", "-")] = i
        annotated = set(m.values())
    ids = np.array([m.get(g, "") for g in genes], dtype=object)
    # two names of one object landing on one id would double-count it
    s = pd.Series(ids)
    dup = s[(s != "") & s.duplicated(keep="first")].index
    ids[dup] = ""
    return ids, annotated


def place(M, pos: np.ndarray, width: int):
    """Spread the columns of a cells x genes CSR matrix into a wider one.
    `pos[j]` is the destination column of column j, or -1 to drop it. Columns
    of the wide matrix that receive nothing stay empty, i.e. zero."""
    import scipy.sparse as sp
    M = sp.csr_matrix(M)
    kept = np.flatnonzero(pos >= 0)
    sub = M[:, kept].tocsr()
    out = sp.csr_matrix((sub.data, pos[kept][sub.indices].astype(np.int32), sub.indptr),
                        shape=(M.shape[0], width))
    out.sort_indices()
    return out


def canonical_symbols(universe, annotations, reference_var: pd.DataFrame | None = None,
                      reference_col: str = "feature_name") -> np.ndarray:
    """One symbol per id: the reference's own where it has the id, so that the
    later symbol match against the reference is exact; otherwise the first
    annotation's. Kept unique by appending the id to any repeat."""
    sym: dict[str, str] = {}
    for a in annotations:
        if (a["id"] != "").all():
            for n, i in zip(seurat_names(a["symbol"]), a["id"]):
                sym.setdefault(i, n)
    if reference_var is not None:
        col = (reference_var[reference_col].astype(str) if reference_col in reference_var.columns
               else pd.Series(reference_var.index.astype(str), index=reference_var.index))
        ref = dict(zip(reference_var.index.astype(str), col))
        for i in universe:
            if i in ref:
                sym[i] = ref[i]
    out = pd.Series([sym.get(i, i) for i in universe], dtype=object)
    rep = out.duplicated(keep="first")
    out[rep] = out[rep] + "|" + pd.Series(list(universe), dtype=object)[rep]
    return out.to_numpy().astype(str)
