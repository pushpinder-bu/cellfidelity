"""Put labels from one .h5ad onto the raw counts of another, and check the join.

    python scripts/build_reference_h5ad.py \
        --counts 2022FetalLungIntCounts.h5ad.gz \
        --labels Rawlins.h5ad \
        --cols new_celltype donor stage batch \
        --out reference_data/fetal_lung_he2022/ref_fetal.h5ad

Why this exists. The He 2022 fetal lung atlas is distributed as an annotated
object whose `X` is log-normalised, with the raw integers in a SEPARATE file
that carries no annotation. Neither half can be a fidelity reference on its
own: the pipeline refuses normalised data, because depth matching thins counts
and is meaningless on anything else (trap 10), and a reference with no
cell-type and no donor column has no target and no held-out null (trap 20).

So the two are joined on cell barcode. The join is the risk, so it is checked
rather than assumed:

* The overlap is reported both ways and the run is refused below
  `--min-overlap` (default 0.90 of the labelled cells).
* On a poor overlap it prints barcodes from each side, because the usual cause
  is a suffix convention (`AAACCTGAGACAGGCT-1` against
  `AAACCTGAGACAGGCT-5891STDY8062349`) that is fixable rather than fatal.
* The counts matrix is checked for whole numbers before anything is written.
* Cells with no label are dropped by default: an unlabelled cell cannot be a
  target and cannot be an off-target, so keeping it only inflates the
  denominator silently.

The output is written with the counts as `X` and nothing else, so whatever
reads it cannot pick up a normalised matrix by accident.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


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
    ap.add_argument("--counts", required=True, help="h5ad holding RAW counts")
    ap.add_argument("--labels", required=True, help="h5ad holding the annotation")
    ap.add_argument("--cols", nargs="+", required=True,
                    help="obs columns to take from --labels")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-overlap", type=float, default=0.90)
    ap.add_argument("--keep-unlabelled", action="store_true")
    ap.add_argument("--strip-suffix", action="store_true",
                    help="match on the barcode before the first '-' on BOTH "
                         "sides; only safe if that is unique, which is checked")
    args = ap.parse_args()

    import anndata as ad
    import scipy.sparse as sp
    require_hdf5(args.labels)
    require_hdf5(args.counts)

    L = ad.read_h5ad(args.labels, backed="r")
    missing = [c for c in args.cols if c not in L.obs.columns]
    if missing:
        raise SystemExit(f"--labels has no column(s) {missing}; it has "
                         f"{list(L.obs.columns)}")
    lab = L.obs[args.cols].copy()
    lab.index = L.obs_names.astype(str)
    print(f"labels: {L.n_obs:,} cells, columns {args.cols}")
    # Say what is being left behind. The output is the only thing the scoring
    # run ever sees, so a column omitted here is a column that does not exist
    # as far as the pipeline is concerned -- and the error it eventually gives
    # ("'X' is not in obs") arrives one queue job later. The fetal atlas run
    # lost `broad_celltype` exactly this way.
    left = [c for c in L.obs.columns
            if c not in args.cols
            and (L.obs[c].dtype == object or str(L.obs[c].dtype) == "category"
                 or L.obs[c].nunique() < 200)]
    if left:
        print(f"  NOT carried over ({len(left)}): {left}")
        print("  If the run will group or score on one of these, add it to --cols now.")

    C = ad.read_h5ad(args.counts)
    print(f"counts: {C.n_obs:,} cells x {C.n_vars:,} genes")

    X = C.X
    v = X.data[:200_000] if sp.issparse(X) else np.asarray(X[:50]).ravel()
    if not (np.allclose(v, np.round(v)) and v.max() > 50):
        raise SystemExit(
            f"--counts does not look like raw counts (max {v.max():.1f}, "
            f"integer {np.allclose(v, np.round(v))}). The pipeline cannot "
            "depth-match it (trap 10). Use the file the portal labels 'raw integers'.")
    print(f"  raw counts confirmed (max {v.max():,.0f})")

    ckey = pd.Index(C.obs_names.astype(str))
    lkey = lab.index
    if args.strip_suffix:
        c2 = ckey.str.split("-").str[0]
        l2 = lkey.str.split("-").str[0]
        if c2.duplicated().any() or l2.duplicated().any():
            raise SystemExit("--strip-suffix would make barcodes ambiguous "
                             "(duplicates after stripping); do not use it here")
        ckey, lkey = c2, l2
        lab = lab.copy(); lab.index = lkey

    inter = ckey.intersection(lkey)
    frac_lab = len(inter) / max(len(lkey), 1)
    frac_cnt = len(inter) / max(len(ckey), 1)
    print(f"  barcode overlap: {len(inter):,} cells "
          f"({frac_lab:.1%} of labelled, {frac_cnt:.1%} of counts)")
    if frac_lab < args.min_overlap:
        print("\n  counts barcodes:", list(ckey[:3]))
        print("  labels barcodes:", list(lkey[:3]))
        raise SystemExit(
            f"overlap {frac_lab:.1%} is below --min-overlap {args.min_overlap:.0%}. "
            "If the two sides differ only by a suffix convention, re-run with "
            "--strip-suffix. Do NOT lower the threshold to get past this: a "
            "partial join silently drops reference cells and changes the null.")

    keep = ckey.isin(lab.index)
    if not args.keep_unlabelled:
        C = C[keep].copy()
        ckey = ckey[keep]
        print(f"  dropped {int((~keep).sum()):,} cells with no label")
    joined = lab.reindex(ckey)
    for c in args.cols:
        C.obs[c] = pd.Categorical(joined[c].astype(str).to_numpy()) \
            if joined[c].dtype == object or str(joined[c].dtype) == "category" \
            else joined[c].to_numpy()

    for c in args.cols:
        n = C.obs[c].nunique()
        print(f"  {c}: {n} values" + (f" -> {sorted(map(str, C.obs[c].unique()))[:6]}"
                                      if n <= 40 else ""))

    C.raw = None
    C.layers.clear()
    out = Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
    C.write_h5ad(out)
    print(f"\nwrote {out}: {C.n_obs:,} cells x {C.n_vars:,} genes, raw counts in X")
    print("NEXT: python scripts/check_reference_h5ad.py --h5ad "
          f"{out} --lineage fibroblast")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
