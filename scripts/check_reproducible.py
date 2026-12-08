"""Are two scoring runs identical, and how far are they from an older one?

    python scripts/check_reproducible.py RUN_A RUN_B [--against OLD_RUN]

RUN_A and RUN_B are output directories of `analysis/06_composition.py` made
with the same inputs and parameters under different tags. They must agree
exactly -- not to three decimals, exactly -- in the summary table, the per-fold
table and the per-cell table. Anything else means there is still an unpinned
draw somewhere (trap 17).

`--against` then reports how far the reproducible pair sits from a run made
before the embedding was seeded, column by column, so the size of the old
wobble is on record rather than remembered.

Exit status 0 only if A and B are identical. numpy and pandas only.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FINGERPRINT = ["n_ref_cells", "n_ref_types", "embedder", "downsampled_to"]


def find(run: Path, suffix: str) -> Path | None:
    hits = [p for p in sorted(run.glob("composition_*"))
            if p.name.endswith(suffix) or p.name.endswith(suffix + ".gz")]
    return hits[0] if hits else None


def load(run: Path, suffix: str, key: list[str]) -> pd.DataFrame | None:
    p = find(run, suffix)
    if p is None:
        return None
    df = pd.read_csv(p)
    return df.sort_values([k for k in key if k in df.columns]).reset_index(drop=True)


def compare(a: pd.DataFrame, b: pd.DataFrame, name: str) -> tuple[bool, float]:
    if list(a.columns) != list(b.columns) or len(a) != len(b):
        print(f"  {name:<10} DIFFERENT SHAPE: {a.shape} vs {b.shape}")
        return False, np.inf
    worst, same = 0.0, True
    for c in a.columns:
        if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
            x, y = a[c].to_numpy(float), b[c].to_numpy(float)
            eq = (x == y) | (np.isnan(x) & np.isnan(y))
            if not eq.all():
                same = False
                worst = max(worst, float(np.nanmax(np.abs(x - y))))
        elif not (a[c].astype(str) == b[c].astype(str)).all():
            same = False
            worst = np.inf
    print(f"  {name:<10} {'identical' if same else f'DIFFERENT, largest numeric gap {worst:.3g}'}"
          f"  ({len(a):,} rows x {a.shape[1]} columns)")
    return same, worst


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_a"); ap.add_argument("run_b")
    ap.add_argument("--against", default=None)
    args = ap.parse_args()
    A, B = Path(args.run_a), Path(args.run_b)
    tables = [("summary", ".csv", ["population"]), ("folds", "_folds.csv", ["fold", "population"]),
              ("cells", "_cells.csv", ["cell_id", "population"])]
    # the summary suffix would also match the other two; pick by exclusion
    def summary(run):
        hits = [p for p in sorted(run.glob("composition_*.csv"))
                if not p.name.endswith(("_folds.csv", "_cells.csv"))]
        return pd.read_csv(hits[0]).sort_values("population").reset_index(drop=True) if hits else None

    print(f"{A}  vs  {B}")
    ok = True
    sa, sb = summary(A), summary(B)
    if sa is None or sb is None:
        raise SystemExit("no composition_<tag>.csv in one of the runs")
    fp = [c for c in FINGERPRINT if c in sa.columns and c in sb.columns]
    mismatch = [c for c in fp if str(sa[c].iloc[0]) != str(sb[c].iloc[0])]
    if mismatch:
        raise SystemExit("these are two different analyses, not two runs of one: "
                         + ", ".join(f"{c} {sa[c].iloc[0]} vs {sb[c].iloc[0]}" for c in mismatch))
    ok &= compare(sa, sb, "summary")[0]
    for name, suffix, key in tables[1:]:
        ta, tb = load(A, suffix, key), load(B, suffix, key)
        if ta is None or tb is None:
            print(f"  {name:<10} not present in both runs; skipped")
            continue
        ok &= compare(ta, tb, name)[0]
    print("\nBIT-REPRODUCIBLE" if ok else "\nNOT REPRODUCIBLE: there is still an unpinned draw")

    if args.against:
        O = Path(args.against); so = summary(O)
        if so is None:
            raise SystemExit(f"no summary table in {O}")
        print(f"\n{A}  vs  {O}  (the older run)")
        fp = [c for c in FINGERPRINT if c in sa.columns and c in so.columns]
        drift = [c for c in fp if str(sa[c].iloc[0]) != str(so[c].iloc[0])]
        if drift:
            print("  FINGERPRINT DIFFERS -- these are not the same analysis: "
                  + ", ".join(f"{c} {so[c].iloc[0]} -> {sa[c].iloc[0]}" for c in drift))
        strip = lambda s: s.str.replace(r"_all$", "", regex=True)
        m = sa.assign(k=strip(sa["population"])).merge(
            so.assign(k=strip(so["population"])), on="k", suffixes=("_new", "_old"))
        if len(m) != len(so):
            print(f"  only {len(m)} of {len(so)} populations match by name")
        num = [c for c in sa.columns if pd.api.types.is_numeric_dtype(sa[c]) and c not in FINGERPRINT]
        rows = [(c, float(np.nanmax(np.abs(m[c + "_new"] - m[c + "_old"])))) for c in num
                if c + "_new" in m.columns]
        for c, d in sorted(rows, key=lambda r: -r[1]):
            print(f"  {c:<26} largest change {d:.4f}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
