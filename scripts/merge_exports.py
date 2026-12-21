"""Put several engineered datasets into one export, so they can be scored once.

The problem this exists for
---------------------------
Depth-matched to the same ~4.1-4.3k UMI, against the same HLCA reference and the
same pipeline, two iPSC-derived AT2 datasets from the SAME LAB and the same
differentiation protocol came back fourteenfold apart on the same statistic:

    GSE193716 iAEC2   5.2% of cells above the control floor
    GSE160801 iAT2    67-78%

Protocol does not explain that. What is left is culture age, line, or the
pipeline itself -- and the pipeline is the suspect worth eliminating first,
because of how `harmonise` works. The HLCA reference is restricted to the genes
shared with *whichever engineered dataset is being scored*: 19,892 genes for one
of these runs, 17,649 for the other. A different gene set means different
highly-variable genes, different components, a different null and a different
control floor. **The two runs did not share a scale.** They were never comparable
and nothing in either output said so.

This script removes that difference. Every dataset is intersected to one common
gene set first, so a single run produces one reference, one embedding, one null
and one floor for all of them. Whatever difference survives is about the cells.

If the fourteenfold gap collapses, the finding is about the method and belongs
in the reporting standard: **a fidelity score is not comparable across datasets
unless they were scored together.** If it survives, it is about the cells, and
culture age is the obvious candidate -- GSE193716's iAEC2 are day 7 after
passage of a long-established culture, GSE160801's are day 30 and day 113 of
differentiation.

Either answer is worth more than any single-dataset number.

Usage
-----
    python scripts/merge_exports.py \\
        --exports data/gse193716_export data/sftpc_export \\
        --names GSE193716 GSE160801 \\
        --labels arm genotype+timepoint \\
        --outdir data/merged_iat2

``--annotations`` (one per export) switches from intersecting the exports' own
gene lists to the annotation-aware gene space of ``cellfidelity.genespace``:
the universe is every gene id present in all the annotations, and a gene of
the universe that an object lacks is written as zero. Give each export the
gene list its reads were counted against (``scripts/collect_annotations.py``
finds them), or ``own`` when the export's features.tsv already IS the whole
annotation, as a matrix downloaded from GEO usually is. Without
``--annotations`` nothing changes.

``--labels`` names the metadata column(s) that define populations within each
export; join several with ``+``. The merged export carries a ``population``
column of ``<name>_<label>``, which is what ``analysis/06 --genotype-col
population`` splits on.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.io import load_engineered  # noqa: E402


def _meta_for_merge(name, meta):
    meta = meta.copy()
    # Exports disagree about whether they already carry a cell_id:
    # prepare_gse193716.py writes one, seurat_export.R does not. Keep the
    # original as provenance under a name that cannot collide, because the
    # merged id has to be unique across datasets and the original is not.
    if "cell_id" in meta.columns:
        meta = meta.rename(columns={"cell_id": "source_cell_id"})
    else:
        meta["source_cell_id"] = meta.index.astype(str)
    meta.index = [f"{name}:{i}" for i in meta.index.astype(str)]
    return meta


def _intersect(loaded, min_shared, sp):
    """The original rule: the genes every export happens to carry."""
    # One gene set for everybody, decided BEFORE anything touches the reference.
    shared = set(loaded[0][2])
    for _, _, g, _ in loaded[1:]:
        shared &= set(g)
    shared = np.array(sorted(shared))
    if len(shared) < min_shared:
        raise SystemExit(
            f"only {len(shared):,} genes shared across the exports, below "
            f"--min-shared {min_shared:,}. Scoring on an intersection this "
            "thin trades one incomparability for another.")

    print(f"\nshared gene set: {len(shared):,}")
    mats, metas = [], []
    for name, M, g, meta in loaded:
        idx = pd.Index(g).get_indexer(shared)
        if (idx < 0).any():
            raise SystemExit(f"{name}: gene lookup failed")
        sub = sp.csr_matrix(M)[:, idx]
        kept = float(np.asarray(sub.sum()) / max(float(np.asarray(M.sum())), 1.0))
        print(f"  {name:>12}: {len(g):>6,} -> {len(shared):,} genes, "
              f"{kept:.1%} of counts retained"
              + ("   <-- loses the most" if kept < 0.95 else ""))
        mats.append(sub)
        metas.append(_meta_for_merge(name, meta))
    return shared, mats, metas


MARKERS = ("SFTPC SFTPB SFTPA1 NAPSA LAMP3 NKX2-1 AGER KRT5 TP63 SCGB1A1 SCGB3A2 FOXJ1 "
           "MUC5AC MUC5B AFP ALB TTR CDX2 SERPINA1 PTPRC COL1A1 MKI67").split()


def _read_annotations(names, gene_lists, annotations):
    from cellfidelity import genespace as gs
    anns = []
    for name, g, a in zip(names, gene_lists, annotations):
        if a == "own":
            if len(g) < 30000:
                raise SystemExit(
                    f"{name}: 'own' says features.tsv is the whole annotation, but it has "
                    f"only {len(g):,} genes. That is a filtered object; give it the gene "
                    "list its reads were counted against.")
            anns.append(pd.DataFrame({"id": "", "symbol": g}))
        else:
            anns.append(gs.read_annotation(a))
    return anns


def _genes_only(args) -> int:
    """Report the gene space from names alone. No counts are read."""
    from cellfidelity import genespace as gs

    lists = []
    for path, name, label in zip(args.exports, args.names, args.labels):
        f = Path(path) / "features.tsv"
        if not f.exists():
            raise SystemExit(f"{f} not found")
        lists.append(np.array([l.strip() for l in f.read_text().splitlines() if l.strip()]))
        # A mistyped population column would otherwise surface an hour into the job.
        have = list(pd.read_csv(Path(path) / "metadata.csv", nrows=0).columns)
        missing = [c for c in label.split("+") if c not in have]
        if missing:
            raise SystemExit(f"{name}: --labels names {missing}, which {path} does not "
                             f"have. It has: {sorted(have)}")
    anns = _read_annotations(args.names, lists, args.annotations)
    lookup = gs.name_lookup(anns)
    universe, problems, carried = None, 0, []
    print(f"{'export':>16} {'object genes':>13} {'annotation ids':>15} {'not placed':>11}")
    for name, g, a, how in zip(args.names, lists, anns, args.annotations):
        ids, annotated = gs.resolve(g, a, lookup)
        n_un = int((ids == "").sum())
        share = n_un / max(len(g), 1)
        flag = ""
        if how == "own":
            flag = f"   own list, {1 - share:.0%} of names resolved"
            if share > 0.5:
                flag += "   <-- too few: are these symbols?"; problems += 1
        elif share > args.max_unplaced:
            flag = "   <-- WRONG ANNOTATION for this export"; problems += 1
        print(f"{name:>16} {len(g):>13,} {len(annotated):>15,} {n_un:>11,}{flag}")
        if n_un and how != "own":
            print(f"{'':>16} e.g. {', '.join(np.asarray(g)[ids == ''][:6])}")
        universe = annotated if universe is None else universe & annotated
        carried.append(set(ids) - {""})
    universe = np.array(sorted(universe))
    ref_var = None
    if args.reference_h5ad:
        import anndata as ad
        ref_var = ad.read_h5ad(args.reference_h5ad, backed="r").var
    symbols = gs.canonical_symbols(universe, anns, ref_var, args.reference_gene_col)
    print(f"\ngene universe: {len(universe):,} ids present in every annotation")
    if ref_var is not None:
        in_ref = np.isin(universe, ref_var.index.astype(str))
        print(f"of these, in the reference by id: {int(in_ref.sum()):,} "
              f"(the reference has {len(ref_var):,} genes)")
    plain = set(lists[0])
    for g in lists[1:]:
        plain &= set(g)
    print(f"for comparison, the plain intersection of the object gene lists: {len(plain):,}")
    have = set(symbols)
    print("markers in the universe : " + " ".join(m for m in MARKERS if m in have))
    print("markers NOT in it       : " + (" ".join(m for m in MARKERS if m not in have) or "none"))
    print("markers in the plain intersection: " + " ".join(m for m in MARKERS if m in plain))
    if problems or len(universe) < args.min_shared:
        print(f"\n{problems} problem(s). Do not submit the merge.")
        return 1
    print("\nThe gene space is consistent. The merge can be submitted.")
    return 0


def _annotated(loaded, args, sp):
    """The annotation-aware rule; see cellfidelity.genespace."""
    from cellfidelity import genespace as gs

    anns = _read_annotations([l[0] for l in loaded], [l[2] for l in loaded], args.annotations)
    lookup = gs.name_lookup(anns)

    resolved, universe = [], None
    for (name, M, g, _), a, how in zip(loaded, anns, args.annotations):
        ids, annotated = gs.resolve(g, a, lookup)
        tot = float(M.sum())
        per_gene = np.asarray(M.sum(axis=0)).ravel()
        lost = float(per_gene[ids == ""].sum()) / max(tot, 1.0)
        n_un = int((ids == "").sum())
        if how == "own":
            # A whole annotation given by symbol: names that resolve to no id are
            # genes the other annotations do not have, and simply leave the universe.
            if n_un > 0.5 * len(g):
                raise SystemExit(f"{name}: only {len(g) - n_un:,} of {len(g):,} names in its "
                                 "own gene list resolve to an id. Are these symbols?")
        elif lost > args.max_unplaced:
            worst = np.asarray(g)[ids == ""][np.argsort(-per_gene[ids == ""])[:8]]
            raise SystemExit(
                f"{name}: {n_un:,} of its {len(g):,} genes, carrying {lost:.1%} of its counts, "
                f"are not in the annotation given for it (e.g. {', '.join(worst)}). "
                "That is the wrong annotation for this export.")
        resolved.append(ids)
        universe = annotated if universe is None else universe & annotated
        print(f"{name:>12}: annotation {len(annotated):>6,} ids; "
              f"{n_un} of the object's genes not in it ({lost:.2%} of counts)")
    universe = np.array(sorted(universe))
    if len(universe) < args.min_shared:
        raise SystemExit(f"only {len(universe):,} ids are in every annotation, below "
                         f"--min-shared {args.min_shared:,}")

    ref_var = None
    if args.reference_h5ad:
        import anndata as ad
        ref_var = ad.read_h5ad(args.reference_h5ad, backed="r").var
    symbols = gs.canonical_symbols(universe, anns, ref_var, args.reference_gene_col)
    in_ref = (np.isin(universe, ref_var.index.astype(str)) if ref_var is not None
              else np.zeros(len(universe), bool))

    print(f"\ngene universe: {len(universe):,} ids present in every annotation"
          + (f"; {int(in_ref.sum()):,} of them in the reference" if ref_var is not None else ""))
    col = pd.Series(np.arange(len(universe)), index=universe)
    mats, metas = [], []
    carried = np.zeros(len(universe), dtype=int)
    for (name, M, g, meta), ids in zip(loaded, resolved):
        pos = col.reindex(ids).fillna(-1).to_numpy().astype(np.int64)
        wide = gs.place(M, pos, len(universe))
        have = np.zeros(len(universe), bool)
        have[pos[pos >= 0]] = True
        carried += have
        kept = float(wide.sum()) / max(float(M.sum()), 1.0)
        print(f"  {name:>12}: {int(have.sum()):>6,} genes carried, {int((~have).sum()):>6,} "
              f"written as zero, {kept:.1%} of counts retained"
              + ("   <-- loses the most" if kept < 0.95 else ""))
        mats.append(wide)
        metas.append(_meta_for_merge(name, meta))
    table = pd.DataFrame({"id": universe, "symbol": symbols,
                          "n_exports_carrying": carried, "in_reference": in_ref})
    return symbols, mats, metas, table


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Merge engineered exports onto one gene set")
    ap.add_argument("--exports", nargs="+", required=True)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--labels", nargs="+", required=True,
                    help="per export, the metadata column(s) defining "
                         "populations; join several with '+'")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-shared", type=int, default=8000,
                    help="refuse below this many shared genes; a thin "
                         "intersection is its own confound")
    ap.add_argument("--annotations", nargs="+", default=None,
                    help="per export, the gene list its reads were counted against "
                         "(id<TAB>symbol), or 'own' if features.tsv is the whole annotation")
    ap.add_argument("--reference-h5ad", default=None,
                    help="with --annotations: name genes as this reference does "
                         "(var index = Ensembl id), so the later match is exact")
    ap.add_argument("--reference-gene-col", default="feature_name")
    ap.add_argument("--genes-only", action="store_true",
                    help="with --annotations: read gene names only, report the gene "
                         "space and stop. Light enough for a login node; run it before "
                         "submitting the merge.")
    ap.add_argument("--max-unplaced", type=float, default=0.005,
                    help="refuse if more than this share of an export's counts sits on "
                         "genes its annotation does not name (a wrong annotation)")
    args = ap.parse_args()

    if args.annotations is not None and len(args.annotations) != len(args.exports):
        raise SystemExit("--annotations must have one entry per export")
    if not (len(args.exports) == len(args.names) == len(args.labels)):
        raise SystemExit("--exports, --names and --labels must be the same length")
    if len(set(args.names)) != len(args.names):
        raise SystemExit("--names must be unique")

    if args.genes_only:
        if args.annotations is None:
            raise SystemExit("--genes-only needs --annotations")
        return _genes_only(args)

    import scipy.io as sio
    import scipy.sparse as sp

    loaded = []
    for path, name, label in zip(args.exports, args.names, args.labels):
        M, genes, meta = load_engineered(Path(path))
        cols = label.split("+")
        missing = [c for c in cols if c not in meta.columns]
        if missing:
            raise SystemExit(
                f"{name}: --labels names {missing}, which {path} does not have. "
                f"It has: {sorted(meta.columns)}")
        pop = meta[cols[0]].astype(str)
        for c in cols[1:]:
            pop = pop + "_" + meta[c].astype(str)
        meta = meta.copy()
        meta["dataset"] = name
        meta["population"] = name + "_" + pop
        print(f"{name:>12}: {M.shape[0]:>6,} cells x {M.shape[1]:>6,} genes, "
              f"{meta['population'].nunique()} populations")
        loaded.append((name, M, np.asarray(genes).astype(str), meta))

    if args.annotations is None:
        shared, mats, metas = _intersect(loaded, args.min_shared, sp)
        universe_table = None
    else:
        shared, mats, metas, universe_table = _annotated(loaded, args, sp)

    M = sp.vstack(mats).tocsr()
    meta = pd.concat(metas, axis=0, join="outer")
    meta.insert(0, "cell_id", meta.index.astype(str))
    if meta["cell_id"].duplicated().any():
        dup = meta.loc[meta["cell_id"].duplicated(), "cell_id"].head(3).tolist()
        raise SystemExit(f"duplicate merged cell ids, e.g. {dup}. Barcodes must "
                         "be unique within each export before merging.")

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    # CSR cells x genes, not MatrixMarket text. `load_engineered` reads either,
    # and the merged matrix here is ~128M stored values -- about 2 GB as text,
    # written and re-parsed on every run, against ~250 MB compressed.
    sp.save_npz(out / "counts.npz", M.tocsr(), compressed=True)
    (out / "features.tsv").write_text("\n".join(shared) + "\n")
    (out / "barcodes.tsv").write_text("\n".join(meta["cell_id"]) + "\n")
    meta.to_csv(out / "metadata.csv", index=False)
    if universe_table is not None:
        universe_table.to_csv(out / "gene_universe.tsv", sep="\t", index=False)

    print(f"\n{M.shape[0]:,} cells x {M.shape[1]:,} genes -> {out}")
    print(meta.groupby(["dataset", "population"]).size().to_string())
    print("\nDepth by population -- --downsample auto will thin to the lowest of")
    print("these, or to the reference's median if that is lower still:")
    dep = pd.Series(np.asarray(M.sum(axis=1)).ravel(),
                    index=meta["population"].to_numpy())
    print(dep.groupby(level=0).median().round(0).to_string())
    print("\nNext -- one reference, one embedding, one null, one floor:")
    print(f"  python analysis/06_composition.py --h5ad <HLCA> --engineered {out} \\")
    print("      --lineage AT2 --genotype-col population --downsample auto \\")
    print("      --cell-calls --tag merged --outdir results/merged")
    print("\nThere is no --corrected-label here on purpose: with populations from")
    print("two studies, a paired contrast is only meaningful inside one of them.")
    print("Read the per-population table; take paired contrasts from the")
    print("single-dataset runs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
