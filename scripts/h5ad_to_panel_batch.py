"""Turn labelled cells of a CELLxGENE-style .h5ad into one more batch of a merged panel.

    # 1. look first: which columns and values does it have?
    python scripts/h5ad_to_panel_batch.py --h5ad X.h5ad --list cell_type disease donor_id development_stage

    # 2. write the batch
    python scripts/h5ad_to_panel_batch.py --h5ad X.h5ad --name sunBPD \
        --keep "cell_type=type II pneumocyte" --keep "disease=normal" \
        --population-cols donor_id development_stage \
        --universe data/merged_panel_ann/gene_universe.tsv \
        --out data/merged_panel_ann/batches/batch_06

What it is for. The panel is scored in batches that share ONE gene list, so
that the reference side of every batch is the same computation. To put real
primary cells of other ages on the same scale -- newborn, infant, child --
they have to arrive as a batch with exactly that gene list. This writes one:
each population is one donor's cells of one author-given type, genes are
placed on the panel's universe by Ensembl id, and a universe gene the file
does not carry is written as zero and counted in the report.

The cells are taken as the authors labelled them. Nothing here decides what
a cell is.

Counts: `raw.X` when the file has `raw`, otherwise `X`; refused if not whole
numbers. Single-nucleus data can be exported like any other, but a nucleus
is not a cell: score a same-protocol adult beside it, or the result cannot
be told apart from the difference between nuclei and cells.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cellfidelity import genespace as gs  # noqa: E402
from cellfidelity.io import stable_seed  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--list", nargs="*", default=None, metavar="COL",
                    help="print the obs columns, and the values of these, then stop")
    ap.add_argument("--name", help="short dataset tag, prefixed to every population and cell id")
    ap.add_argument("--keep", action="append", default=[], metavar="COL=VALUE",
                    help="keep cells whose obs COL equals VALUE (case-insensitive); repeat to combine; "
                         "COL~REGEX matches a pattern instead")
    ap.add_argument("--population-cols", nargs="+", default=["donor_id"])
    ap.add_argument("--id-col", default=None, help="var column of Ensembl ids (default: the var index)")
    ap.add_argument("--universe", help="gene_universe.tsv of the merged panel")
    ap.add_argument("--out")
    ap.add_argument("--min-carried", type=float, default=0.90,
                    help="refuse if the file carries less than this share of the universe's genes. "
                         "Lower it only for a file known to be gene-filtered by its authors, and "
                         "then check the genes it lacks with --compare-zero-fill")
    ap.add_argument("--compare-zero-fill", default=None, metavar="BATCH_DIR",
                    help="another batch on the same universe that DOES carry the genes this file "
                         "lacks: report what share of that batch's counts sits on them. Small means "
                         "the missing genes were dropped for being near zero, and zero is right")
    ap.add_argument("--max-cells", type=int, default=2000, help="per population")
    ap.add_argument("--min-cells", type=int, default=50)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    import anndata as ad
    import scipy.sparse as sp

    A = ad.read_h5ad(args.h5ad, backed="r")
    obs = A.obs
    if args.list is not None:
        print(f"{A.n_obs:,} cells x {A.n_vars:,} genes; raw present: {A.raw is not None}")
        print(f"obs columns: {list(obs.columns)}")
        print(f"var columns: {list(A.var.columns)}; var index, first 4: {list(A.var.index[:4])}")
        for c in args.list:
            if c not in obs.columns:
                print(f"\n{c}: NOT a column"); continue
            vc = obs[c].astype(str).value_counts()
            print(f"\n{c}: {len(vc)} values"); print(vc.head(60).to_string())
        return 0
    for need in ("name", "universe", "out"):
        if not getattr(args, need):
            raise SystemExit(f"--{need} is required unless --list is given")

    m = np.ones(A.n_obs, dtype=bool)
    for k in args.keep:
        sep = "~" if ("~" in k and ("=" not in k or k.index("~") < k.index("="))) else "="
        col, val = k.split(sep, 1)
        if col not in obs.columns:
            raise SystemExit(f"--keep: no obs column {col!r}; have {sorted(obs.columns)}")
        s = obs[col].astype(str)
        hit = (s.str.contains(val, case=False, regex=True) if sep == "~"
               else s.str.lower().eq(val.lower())).to_numpy()
        print(f"keep {col}{sep}{val}: {int(hit.sum()):,} cells")
        if not hit.any():
            raise SystemExit(f"nothing matches. Values of {col}: {sorted(s.unique())[:40]}")
        m &= hit
    for c in args.population_cols:
        if c not in obs.columns:
            raise SystemExit(f"--population-cols: no obs column {c!r}")
    clean = lambda x: re.sub(r"[^A-Za-z0-9.+-]+", "-", str(x)).strip("-")  # noqa: E731
    pop_all = obs[args.population_cols].astype(str).agg(lambda r: "_".join(clean(v) for v in r), axis=1).to_numpy()
    pop_all = np.array([f"{args.name}_{p}" for p in pop_all])

    rows = []
    for p in sorted(set(pop_all[m])):
        idx = np.flatnonzero(m & (pop_all == p))
        if len(idx) < args.min_cells:
            print(f"  skipping {p}: only {len(idx)} cells"); continue
        rng = np.random.default_rng([args.seed, stable_seed(p)])
        rows.append(rng.choice(idx, min(args.max_cells, len(idx)), replace=False))
    if not rows:
        raise SystemExit("no population has enough cells")
    rows = np.sort(np.concatenate(rows))
    sub = A[rows].to_memory()
    src = sub.raw if sub.raw is not None else sub
    X = sp.csr_matrix(src.X)
    probe = X.data[:200000]
    if len(probe) and not np.allclose(probe, np.round(probe)):
        raise SystemExit("counts are not whole numbers" + ("" if sub.raw is not None else " and the file has no raw"))
    var = src.var
    ids = (var[args.id_col] if args.id_col else pd.Series(var.index, index=var.index)).astype(str).to_numpy()
    ids = np.array([i.split(".")[0] for i in ids])

    U = pd.read_csv(args.universe, sep="\t")
    col = pd.Series(np.arange(len(U)), index=U["id"].astype(str))
    s = pd.Series(ids); dup = s.duplicated(keep="first").to_numpy()
    pos = col.reindex(ids).fillna(-1).to_numpy().astype(np.int64)
    pos[dup] = -1
    W = gs.place(X, pos, len(U))
    have = np.zeros(len(U), bool); have[pos[pos >= 0]] = True
    kept = float(W.sum()) / max(float(X.sum()), 1.0)
    print(f"\ngenes: file {len(ids):,}; panel universe {len(U):,}; carried {int(have.sum()):,}; "
          f"written as zero {int((~have).sum()):,}; {kept:.1%} of the file's counts are on universe genes")
    if have.mean() < args.min_carried:
        raise SystemExit(f"only {have.mean():.1%} of the universe's genes are in this file, below "
                         f"--min-carried {args.min_carried:.0%}: a wrong id column, a different "
                         "annotation, or a file its authors filtered by expression. Not written.")

    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    cells = np.array([f"{args.name}:{c}" for c in sub.obs_names.astype(str)])
    sp.save_npz(out / "counts.npz", W.astype(np.int32), compressed=True)
    (out / "features.tsv").write_text("\n".join(U["symbol"].astype(str)) + "\n")
    (out / "barcodes.tsv").write_text("\n".join(cells) + "\n")
    meta = pd.DataFrame({"cell_id": cells, "dataset": args.name, "population": pop_all[rows]})
    for c in dict.fromkeys(args.population_cols + [k.split("~")[0].split("=")[0] for k in args.keep]):
        meta[c] = sub.obs[c].astype(str).to_numpy()
    meta.to_csv(out / "metadata.csv", index=False)
    U.assign(carried_here=have).to_csv(out / "gene_universe.tsv", sep="\t", index=False)
    depth = pd.Series(np.asarray(W.sum(axis=1)).ravel(), index=meta["population"].to_numpy())
    rep = pd.DataFrame({"cells": depth.groupby(level=0).size(), "median_UMI": depth.groupby(level=0).median().round(0)})
    print(f"\n{W.shape[0]:,} cells x {W.shape[1]:,} genes -> {out}")
    print(rep.to_string())
    print(f"\nlowest population median: {rep.median_UMI.min():,.0f} UMI. The panel's depth pin must not be above it.")
    if args.compare_zero_fill:
        other = Path(args.compare_zero_fill)
        ou = pd.read_csv(other / "gene_universe.tsv", sep="\t")
        if list(ou["id"]) != list(U["id"]):
            raise SystemExit(f"{other} is not on the same gene universe")
        lack = ~have & ou["carried_here"].to_numpy()
        Mo = sp.load_npz(other / "counts.npz").tocsr()
        po = pd.read_csv(other / "metadata.csv")["population"].astype(str).to_numpy()
        on = np.asarray(Mo[:, np.flatnonzero(lack)].sum(axis=1)).ravel(); tot = np.asarray(Mo.sum(axis=1)).ravel()
        share = pd.Series(on, index=po).groupby(level=0).sum() / pd.Series(tot, index=po).groupby(level=0).sum()
        print(f"\nzero-fill check against {other}: {int(lack.sum()):,} genes are zero here and carried there.")
        print("share of THAT batch's counts on those genes, by population (%):")
        print((100 * share).round(2).to_string())
        print(f"overall {100 * on.sum() / max(tot.sum(), 1):.2f}%. Under 1%: the genes this file lacks are "
              "near zero where they were measured, and writing them as zero is sound.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
