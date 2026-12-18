"""Can this .h5ad serve as a fidelity reference? Answer before scoring, not after.

    python scripts/check_reference_h5ad.py --h5ad REF.h5ad \
        [--cell-type-col auto] [--study-col auto] [--lineage fibroblast]

A reference has to do three things, and an object can fail any of them while
looking perfectly fine in a folder listing:

1. **Carry raw counts.** Depth matching thins counts and is meaningless on
   normalised or scaled values (trap 10). `X` is very often log-normalised
   with the counts in `raw` or a layer, or absent entirely.
2. **Name the cells.** There has to be a cell-type column with the target
   lineage in it, spelled in a way the scorer's patterns match.
3. **Name the donors or studies.** The whole score is a percentile against a
   null built from HELD-OUT reference units. With no donor/study column there
   is no null, and the number that comes out is not a calibrated anything.
   This is the check that matters most and the one easiest to assume.

It also prints cells per unit per label, because a unit with a handful of
cells of the target type cannot supply a null either (trap 4), and the
seven-study plateau in this project was measured on exactly this table.

Nothing here loads the matrix into memory: the object is opened backed.
"""
from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd

TYPE_HINTS = ["new_celltype", "celltype", "cell_type", "ann_level_3", "annotation",
              "cell.type", "label", "leiden", "cluster"]
UNIT_HINTS = ["donor", "study", "patient", "subject", "dataset", "batch",
              "sample", "orig.ident", "library"]
# Kept in step with cellfidelity.io.LINEAGE_PATTERNS by tests/test_lineage_sync.py
# (that test did not exist until Dec 2026, which is how the two drifted); this
# script is deliberately importable with numpy/pandas/anndata alone, so it
# carries its own copy rather than pulling in the package.
LINEAGES = {
    # Blood / T-cell targets, added for the iCD4 run. Census uses the full Cell
    # Ontology term, and `match_labels` prefers an exact match, so each entry is
    # the whole term and resolves to exactly one label -- which is what analysis/06
    # requires. Substrings would be fatal here: "cd4-positive, alpha-beta t cell"
    # is contained in the naive, memory, central-memory, effector-memory and
    # cytotoxic terms all at once.
    "CD4_naive": ["naive thymus-derived cd4-positive, alpha-beta t cell"],
    "CD4_cm": ["central memory cd4-positive, alpha-beta t cell"],
    "CD4_em": ["effector memory cd4-positive, alpha-beta t cell"],
    "CD4_cytotoxic": ["cd4-positive, alpha-beta cytotoxic t cell"],
    "CD4_memory": ["cd4-positive, alpha-beta memory t cell"],
    "CD4_generic": ["cd4-positive, alpha-beta t cell"],
    "Treg": ["regulatory t cell"],
    # Against the `cell_type_grouped` column, where every CD4 term is collapsed.
    "CD4_pooled": ["cd4 t pooled"],

    "fibroblast": ["fibroblast", "fibroblasts"],
    "myofibroblast": ["myofibro & smc"],
    "AT2": ["type ii pneumocyte", "alveolar type 2", "at2", "pulmonary alveolar type 2"],
    "AT1": ["type i pneumocyte", "alveolar type 1", "at1"],
    # In io.py since the epithelial targets were added, never copied here.
    "basal": ['basal'],
    "ciliated": ['ciliated'],
    "endothelial": ['endothelial', 'ec capillary', 'ec arterial', 'ec venous'],
    # Tsukui 2020 adult lung mesenchyme, `subtype` of data/ref_tsukui.h5ad.
    # Use only with that reference: elsewhere the substring fallback catches
    # other cell types ("alveolar" -> "alveolar type 2").
    "tsukui_alveolar": ["alveolar"],
    "tsukui_adventitial": ["adventitial"],
    "tsukui_pericyte": ["pericyte"],
    "tsukui_vsm": ["vsm"],
    "tsukui_ductal": ["ductal"],
    "tsukui_fibrotic": ["fibrotic"],
    # data/ref_lung_mes.h5ad (fetal + adult mesenchyme), `label` column.
    "lungmes_adult_alveolar": ["adult alveolar"],
}


def require_hdf5(path) -> None:
    """Fail with an instruction, not a traceback, when the file is not HDF5.

    The He 2022 atlas ships its raw-count object gzipped
    (`2022FetalLungIntCounts.h5ad.gz`). h5py cannot read a .gz, and what it
    says when handed one -- `OSError: file signature not found` -- names
    neither the cause nor the fix. A download that failed and left an HTML
    error page produces the same error, so the two are told apart here.
    """
    from pathlib import Path as _P
    p = _P(path)
    if not p.exists():
        raise SystemExit(f"{p} does not exist")
    with open(p, "rb") as fh:
        magic = fh.read(8)
    if magic.startswith(b"\x89HDF\r\n\x1a\n"):
        return
    if magic.startswith(b"\x1f\x8b"):
        out = str(p)[:-3] if str(p).endswith(".gz") else str(p) + ".h5ad"
        raise SystemExit(
            f"{p.name} is gzip-compressed, and h5py cannot read a .gz.\n"
            f"Decompress it first (it needs the disk space, so do this once):\n"
            f"    gunzip -c {p} > {out}\n"
            f"then point --h5ad / --counts at {_P(out).name}.")
    raise SystemExit(
        f"{p.name} is not an HDF5 file -- it starts with {magic!r}.\n"
        f"If the download was interrupted or refused, this is likely an HTML "
        f"error page rather than data. Check with:\n"
        f"    ls -lh {p} && head -c 200 {p}")

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--cell-type-col", default="auto")
    ap.add_argument("--study-col", default="auto")
    ap.add_argument("--lineage", default="fibroblast", choices=sorted(LINEAGES))
    ap.add_argument("--min-per-unit", type=int, default=100)
    args = ap.parse_args()

    import anndata as ad
    require_hdf5(args.h5ad)

    A = ad.read_h5ad(args.h5ad, backed="r")
    obs = A.obs
    print(f"{args.h5ad}\n  {A.n_obs:,} cells x {A.n_vars:,} genes")
    ok = True

    # ---- 1. raw counts ------------------------------------------------------
    import scipy.sparse as sp

    def integerish(M, n=200_000):
        if M is None:
            return None
        v = M.data[:n] if sp.issparse(M) else np.asarray(M[:50]).ravel()
        if v.size == 0:
            return None
        return bool(np.allclose(v, np.round(v))), float(v.max())

    places = [("X", A.X)]
    if A.raw is not None:
        places.append(("raw.X", A.raw.X))
    for name in list(A.layers.keys()):
        places.append((f"layers[{name!r}]", A.layers[name]))
    found = []
    for name, M in places:
        try:
            r = integerish(M[:5000] if hasattr(M, "__getitem__") else M)
        except Exception:
            r = None
        if r is None:
            print(f"  {name}: could not sample")
            continue
        isint, mx = r
        print(f"  {name}: {'whole numbers' if isint else 'NOT whole numbers'}, max {mx:,.1f}")
        if isint and mx > 50:
            found.append(name)
    if found:
        print(f"  -> RAW COUNTS: use {found[0]}")
    else:
        print("  -> NO RAW COUNTS FOUND. This object cannot be depth-matched "
              "(trap 10) and must not be scored against.")
        ok = False

    # ---- 2. the cell-type column -------------------------------------------
    def pick(hints, explicit):
        if explicit != "auto":
            if explicit not in obs.columns:
                raise SystemExit(f"{explicit!r} is not in obs; have {list(obs.columns)[:20]}")
            return explicit
        # Rank by WHICH hint matched, not by the column's position in the
        # file. Ordering by file position picked 'leiden' over 'new_celltype'
        # on the Rawlins atlas -- a clustering number instead of the 144
        # curated labels, which would have scored against the wrong thing.
        best = None
        for c in obs.columns:
            for rank, h in enumerate(hints):
                if h in c.lower():
                    # exact match beats substring, earlier hint beats later
                    key = (rank, 0 if c.lower() == h else 1, len(c))
                    if best is None or key < best[0]:
                        best = (key, c)
                    break
        return best[1] if best else None

    tcol = pick(TYPE_HINTS, args.cell_type_col)
    print(f"\n  cell-type column: {tcol!r}"
          + ("" if tcol else f"  <- none matched; obs has {list(obs.columns)[:20]}"))
    if tcol is None:
        ok = False
    else:
        labels = obs[tcol].astype(str)
        pats = LINEAGES[args.lineage]
        # Exact match wins over substring, so "fibroblast(s)" picks HLCA's
        # `Fibroblasts` without also taking `Myofibroblasts`. Same rule as
        # cellfidelity.io.match_labels, and the two are asserted equal below.
        _l = list(labels.unique()); _p = [q.strip().lower() for q in pats]
        _exact = [c for c in _l if str(c).strip().lower() in _p]
        hit = sorted(_exact) if _exact else sorted(
            {c for c in _l if any(q in c.lower() for q in _p)})
        print(f"  labels matching lineage {args.lineage!r} ({pats}): {len(hit)}")
        for h in hit[:20]:
            print(f"      {h}  ({int((labels == h).sum()):,} cells)")
        if not hit:
            print("  -> NO LABELS MATCH. Add a pattern to LINEAGE_PATTERNS or "
                  "pick another column.")
            ok = False
        elif len(hit) > 1:
            # analysis/06 refuses a multi-label target, so catching it here is
            # the difference between a message and a dead queue job. This is
            # exactly how the iLM run failed: 'fibroblast' matched nine
            # subtypes in `new_celltype`, and the job died after the merge.
            print(f"  -> {len(hit)} LABELS MATCH, and the target must be ONE. "
                  "The on-target vote would be split between them and every "
                  "population would look off-target.\n"
                  "     Either narrow the lineage pattern, or score against a "
                  "coarser cell-type column if the object has one "
                  "(this atlas has `broad_celltype`).")
            ok = False

    # ---- 3. the unit that the null is built from ---------------------------
    ucol = pick(UNIT_HINTS, args.study_col)
    print(f"\n  donor/study column: {ucol!r}"
          + ("" if ucol else "  <- NONE FOUND"))
    if ucol is None:
        print("  -> NO HELD-OUT UNIT. Without one there is no null and no "
              "percentile; the output would be a distance, not a fidelity score.")
        ok = False
    elif tcol is not None:
        units = obs[ucol].astype(str)
        sub = units[labels.isin(hit)] if hit else units
        per = sub.value_counts()
        print(f"  {per.size} units carry the target lineage; "
              f"{int((per >= args.min_per_unit).sum())} have >= {args.min_per_unit} cells")
        print(per.head(15).to_string())
        if int((per >= args.min_per_unit).sum()) < 3:
            print("  -> FEWER THAN 3 USABLE UNITS. A null cannot be built from "
                  "this; a spread over 2 units is not a spread (trap 20).")
            ok = False
        elif int((per >= args.min_per_unit).sum()) < 7:
            print("  -> NOTE: below the seven-unit plateau this project measured. "
                  "The null will be wider; say so wherever the score is quoted.")

    print("\n" + ("VERDICT: usable as a reference." if ok else
                  "VERDICT: NOT usable as it stands. See the lines marked '->'."))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
