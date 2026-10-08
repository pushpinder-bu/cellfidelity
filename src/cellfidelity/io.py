"""Loading and gene harmonisation for cross-source comparisons.

Lifted out of ``analysis/04_isogenic_pair.py`` so that more than one analysis
script can use it. Analysis scripts are named with a leading digit and are
therefore not importable; shared code belongs here.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

__all__ = ["load_engineered", "load_reference", "load_multitype_reference",
           "harmonise", "LINEAGE_PATTERNS"]

#: Label patterns per lineage. HLCA carries both the CELLxGENE CL vocabulary in
#: ``cell_type`` and the authors' curated ``ann_level_*`` hierarchy, and the two
#: disagree on wording, so each entry covers both.
LINEAGE_PATTERNS = {
    "AT2": ["type ii pneumocyte", "alveolar type 2", "at2", "pulmonary alveolar type 2"],
    "AT1": ["type i pneumocyte", "alveolar type 1", "at1"],
    "basal": ["basal"],
    "ciliated": ["ciliated"],
    "endothelial": ["endothelial", "ec capillary", "ec arterial", "ec venous"],
}


def load_engineered(path: Path):
    """Read a directory written by ``scripts/seurat_export.R``."""
    import scipy.io as sio
    import scipy.sparse as sp

    path = Path(path)
    need = ["counts.mtx", "barcodes.tsv", "features.tsv", "metadata.csv"]
    missing = [f for f in need if not (path / f).exists()]
    if missing:
        raise SystemExit(f"{path} is missing {missing}. Run scripts/seurat_export.R first.")

    M = sio.mmread(path / "counts.mtx")          # genes x cells, as Seurat stores it
    M = sp.csr_matrix(M).T.tocsr()               # -> cells x genes
    genes = [l.strip() for l in (path / "features.tsv").read_text().splitlines() if l.strip()]
    cells = [l.strip() for l in (path / "barcodes.tsv").read_text().splitlines() if l.strip()]
    meta = pd.read_csv(path / "metadata.csv")

    if M.shape != (len(cells), len(genes)):
        raise SystemExit(
            f"shape mismatch: counts is {M.shape} but there are {len(cells)} "
            f"barcodes and {len(genes)} features"
        )
    if len(meta) != len(cells):
        raise SystemExit(f"metadata has {len(meta)} rows for {len(cells)} cells")
    meta.index = cells
    return M, np.array(genes), meta


def load_reference(h5ad, cell_type_col, study_col, max_per_study, min_per_study,
                   patterns):
    """One lineage from HLCA, capped per study, thin studies dropped."""
    import anndata as ad
    import scipy.sparse as sp

    adata = ad.read_h5ad(h5ad, backed="r")
    obs = adata.obs
    labels = [c for c in obs[cell_type_col].unique()
              if any(p in str(c).lower() for p in patterns)]
    if not labels:
        raise SystemExit(f"no labels matched {patterns} in {cell_type_col!r}")
    print(f"reference labels: {labels}")

    idx = np.flatnonzero(obs[cell_type_col].isin(labels).values)
    studies = obs[study_col].values[idx]
    per = pd.Series(studies).value_counts()
    thin = sorted(per[per < min_per_study].index)
    if thin:
        print(f"  dropping {len(thin)} thin study(ies): "
              f"{', '.join(f'{t} ({per[t]})' for t in thin)}")
        m = ~np.isin(studies, thin)
        idx, studies = idx[m], studies[m]

    rng = np.random.default_rng(0)
    keep = []
    for s in pd.unique(studies):
        rows = idx[studies == s]
        keep.append(rows if len(rows) <= max_per_study
                    else rng.choice(rows, max_per_study, replace=False))
    keep = np.sort(np.concatenate(keep))

    sub = adata[keep].to_memory()
    M = sub.raw.X if sub.raw is not None else sub.X
    vals = M.data if sp.issparse(M) else np.asarray(M).ravel()
    if not (np.allclose(vals, np.round(vals)) and vals.max() > 50):
        raise SystemExit("reference matrix does not look like raw counts")

    var = sub.raw.var if sub.raw is not None else sub.var
    return sp.csr_matrix(M), var, sub.obs[study_col].astype(str).values


def load_multitype_reference(h5ad, cell_type_col, study_col, target_patterns,
                             max_per_study_target=800, max_per_study_other=100,
                             min_cells_per_type=300, min_studies_per_type=3,
                             exclude_types=()):
    """A reference spanning every annotated primary cell type, for off-target calls.

    **Two caps, because two readouts use this reference.**

    The off-target *vote* is a count among k nearest primary neighbours, so a
    type with ten times the cells wins votes it has not earned. The non-target
    types therefore get an equal, modest cap.

    The *distance*, however, is measured against the target-type cells only, and
    `DESIGN.md` trap 4 records that reference density changes the score and
    flips its sign (+0.51 at 30 cells/study/type, -0.17 at 200). A first version
    of this loader used one equal cap of 150 for everything, which starved the
    target reference about sixfold relative to `analysis/04` and `05` and moved
    `n_spreads` accordingly. So the target type gets its own, much larger cap,
    set to match whatever those scripts used. Equal caps traded a vote bias for
    a density bias; two caps avoid both.

    Types that are thin overall, or present in too few studies to survive the
    leave-two-studies-out folds, are dropped rather than left to produce
    unstable labels. ``exclude_types`` drops named labels outright -- use it for
    heterogeneous grab-bag categories (HLCA ``ann_level_3`` has ``Rare``, which
    pools ionocyte, tuft and neuroendocrine). A grab-bag spread widely through
    expression space acts as an attractor for anything unusual, and with an
    equal cap it is as large as a real type while being far less coherent.

    Returns
    -------
    (counts, var, study, label, target_label)
        ``target_label`` is the label in ``label`` that matched
        ``target_patterns`` -- the name to pass as ``target_label`` to
        :func:`cellfidelity.composition.composition_diagnostics`.
    """
    import anndata as ad
    import scipy.sparse as sp

    adata = ad.read_h5ad(h5ad, backed="r")
    obs = adata.obs
    types = pd.Series(obs[cell_type_col].astype(str).values)
    studies_all = pd.Series(obs[study_col].astype(str).values)

    matches = [t for t in types.unique()
               if any(p in t.lower() for p in target_patterns)]
    if not matches:
        raise SystemExit(f"no label matched {target_patterns} in {cell_type_col!r}")
    if len(matches) > 1:
        raise SystemExit(
            f"{target_patterns} matched several labels: {matches}. The target "
            "must be a single label, or the on-target vote is split between "
            "synonyms and every population looks off-target. Narrow the lineage.")
    target_label = matches[0]

    counts = pd.crosstab(types, studies_all)
    n_cells = counts.sum(axis=1)
    n_studies = (counts > 0).sum(axis=1)
    keep_types = sorted(n_cells[(n_cells >= min_cells_per_type)
                                & (n_studies >= min_studies_per_type)].index)
    excl = {str(t) for t in exclude_types}
    if excl & set(keep_types):
        if target_label in excl:
            raise SystemExit(f"--exclude-types removes the target {target_label!r}")
        print(f"  excluding by request: {sorted(excl & set(keep_types))}")
        keep_types = [t for t in keep_types if t not in excl]
    if target_label not in keep_types:
        raise SystemExit(
            f"target {target_label!r} has {int(n_cells.get(target_label, 0))} cells "
            f"in {int(n_studies.get(target_label, 0))} studies -- below the "
            "thresholds. Lower --min-cells-per-type/--min-studies-per-type or "
            "pick another lineage.")
    dropped = sorted(set(types.unique()) - set(keep_types) - excl)
    print(f"reference types kept: {len(keep_types)} (target: {target_label!r})")
    if dropped:
        print(f"  dropping {len(dropped)} thin/narrow type(s): "
              f"{', '.join(dropped[:8])}{' ...' if len(dropped) > 8 else ''}")

    rng = np.random.default_rng(0)
    keep = []
    for t in keep_types:
        cap = max_per_study_target if t == target_label else max_per_study_other
        for sname in sorted(counts.columns[counts.loc[t] > 0]):
            rows = np.flatnonzero((types == t).values & (studies_all == sname).values)
            keep.append(rows if len(rows) <= cap
                        else rng.choice(rows, cap, replace=False))
    keep = np.sort(np.concatenate(keep))
    n_target = int(((types.values[keep] == target_label)).sum())
    print(f"  reference cells: {len(keep):,} "
          f"({n_target:,} {target_label}, cap {max_per_study_target}/study; "
          f"others cap {max_per_study_other}/study)")

    sub = adata[keep].to_memory()
    M = sub.raw.X if sub.raw is not None else sub.X
    vals = M.data if sp.issparse(M) else np.asarray(M).ravel()
    if not (np.allclose(vals, np.round(vals)) and vals.max() > 50):
        raise SystemExit("reference matrix does not look like raw counts")
    var = sub.raw.var if sub.raw is not None else sub.var
    return (sp.csr_matrix(M), var,
            sub.obs[study_col].astype(str).values,
            sub.obs[cell_type_col].astype(str).values,
            target_label)


def harmonise(ref_M, ref_var, eng_M, eng_genes, ref_gene_col, min_overlap):
    """Put both matrices on a shared gene space, keyed on symbols.

    This is the step that silently ruins cross-source comparisons. HLCA from
    CELLxGENE is indexed by Ensembl ID with symbols in a ``var`` column; a
    Seurat object from a CellRanger pipeline carries symbols as rownames.
    Mapping on the wrong key, or quietly dropping half the library, produces a
    fidelity gap that is an annotation artefact.
    """
    cols = list(ref_var.columns)
    if ref_gene_col and ref_gene_col in cols:
        ref_syms = ref_var[ref_gene_col].astype(str).values
        key = ref_gene_col
    elif "feature_name" in cols:
        ref_syms = ref_var["feature_name"].astype(str).values
        key = "feature_name"
    else:
        ref_syms = ref_var.index.astype(str).values
        key = "var index"
    print(f"reference gene key: {key}  (var columns: {cols})")

    ref_s = pd.Series(np.arange(len(ref_syms)), index=ref_syms)
    dupes = ref_s.index.duplicated(keep=False)
    if dupes.any():
        print(f"  dropping {int(dupes.sum())} reference genes with duplicate symbols")
        ref_s = ref_s[~dupes]

    eng_s = pd.Series(np.arange(len(eng_genes)), index=eng_genes.astype(str))
    edup = eng_s.index.duplicated(keep=False)
    if edup.any():
        print(f"  dropping {int(edup.sum())} engineered genes with duplicate symbols")
        eng_s = eng_s[~edup]

    shared = ref_s.index.intersection(eng_s.index)
    ref_i, eng_i = ref_s[shared].values, eng_s[shared].values

    eng_total = eng_M.sum()
    captured = eng_M[:, eng_i].sum() / eng_total if eng_total else 0.0
    print("\ngene harmonisation")
    print(f"  reference genes : {ref_M.shape[1]:,}")
    print(f"  engineered genes: {eng_M.shape[1]:,}")
    print(f"  shared          : {len(shared):,}")
    print(f"  fraction of engineered counts retained: {captured:.3f}")

    if len(shared) < min_overlap:
        raise SystemExit(
            f"only {len(shared):,} shared genes (need >= {min_overlap:,}). The "
            "two sources are probably keyed differently -- check --ref-gene-col "
            "against the var columns printed above."
        )
    if captured < 0.70:
        raise SystemExit(
            f"shared genes capture only {captured:.1%} of the engineered library. "
            "Scoring on this gene space would measure the annotation mismatch, "
            "not the cells."
        )
    return ref_M[:, ref_i], eng_M[:, eng_i], np.asarray(shared)
