#!/usr/bin/env python3
"""Re-pool the target labels in an existing blood reference, without rebuilding it.

Why this exists. Changing CD4_TERMS changes one obs column. Rebuilding the
reference to achieve that re-runs a CELLxGENE Census query that needs a
96 GB node, a 3.10-3.12 python, a venv and a network-capable compute node --
and on a busy cluster the queue wait for that node is longer than the whole
analysis. The census download is not what changed, so it should not be redone.

This reads the reference that already exists, recomputes `cell_type_grouped`
from the preserved `cell_type` column using the current CD4_TERMS, reports
what moved, and writes a new file. Minutes, on a login node.

It refuses rather than guesses when the inputs are not what it expects: no
`cell_type` column, or a regrouping that changes nothing, both mean the
assumption behind this shortcut is wrong and the full rebuild is the honest
answer.

    python scripts/regroup_blood_target.py \\
        --in  data/ref_blood_coarse.h5ad \\
        --out data/ref_blood_coarse_treg.h5ad
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_blood_reference import CD4_TERMS, report_label_match  # noqa: E402

TARGET = "CD4 T pooled"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cell-type-col", default="cell_type")
    ap.add_argument("--grouped-col", default="cell_type_grouped")
    ap.add_argument("--allow-no-change", action="store_true",
                    help="write even if nothing moved (normally a sign the "
                         "wrong file or column was given)")
    args = ap.parse_args()

    import anndata as ad

    # A results directory is the easy mistake here, because until commit
    # 8958856 the composition report recorded the reference's SHAPE but not
    # its path -- so the obvious place to look for "the reference this run
    # used" is the run's own output folder, which does not contain it.
    inp = Path(args.inp)
    if inp.is_dir():
        raise SystemExit(
            f"{inp} is a directory. --in wants the reference .h5ad the run was "
            f"scored AGAINST, not the folder of results it produced.\n"
            f"  Find it with:\n"
            f"      grep -l 'TAG *<tag>' logs/fidelity_icd4*.log\n"
            f"      grep -A12 'resolved parameters' <that log>   # the H5AD line\n"
            f"  or list the candidates:  ls -lh data/*.h5ad\n"
            f"  Reports written after commit 8958856 carry a '_Built from ...' "
            f"line naming it.")
    if not inp.exists():
        raise SystemExit(f"{inp} does not exist.")

    A = ad.read_h5ad(inp)
    if args.cell_type_col not in A.obs.columns:
        raise SystemExit(
            f"{inp} has no {args.cell_type_col!r} column, so the original "
            f"labels were not preserved and this shortcut cannot work.\n"
            f"  present: {sorted(A.obs.columns)}\n"
            f"  Rebuild with scripts/run_blood_reference.qsub instead.")

    ct = A.obs[args.cell_type_col].astype(str).values
    before = (A.obs[args.grouped_col].astype(str).values
              if args.grouped_col in A.obs.columns else None)

    print(f"{inp}: {A.n_obs:,} cells, {len(np.unique(ct)):,} cell types")
    report_label_match(ct, CD4_TERMS)

    after = np.where(np.isin(ct, CD4_TERMS), TARGET, ct)
    n_after = int((after == TARGET).sum())
    if before is None:
        print(f"  no existing {args.grouped_col!r}; writing it fresh "
              f"({n_after:,} cells in the target)")
    else:
        n_before = int((before == TARGET).sum())
        moved = int(((before != TARGET) & (after == TARGET)).sum())
        lost = int(((before == TARGET) & (after != TARGET)).sum())
        print(f"  target cells: {n_before:,} -> {n_after:,}  "
              f"(+{moved:,} newly pooled, -{lost:,} removed)")
        if moved:
            gained = sorted(set(ct[(before != TARGET) & (after == TARGET)]))
            print(f"  newly pooled labels: {gained}")
        if not moved and not lost and not args.allow_no_change:
            raise SystemExit(
                "\nNothing moved. Either this file was already built with the "
                "current CD4_TERMS, or the wrong file or column was given. "
                "Refusing to write a file that is identical to its input; pass "
                "--allow-no-change to override.")

    A.obs[args.grouped_col] = after
    # Say in the file itself where it came from, so a reference that is one
    # column different from another is not indistinguishable from it later.
    A.uns["regrouped_from"] = str(inp)
    A.uns["regrouped_target_terms"] = list(CD4_TERMS)
    A.write_h5ad(args.out)
    print(f"\nwrote {args.out}")
    print("  the target now includes regulatory T cells, so scores from this "
          "reference are NOT comparable with scores from the old one.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
