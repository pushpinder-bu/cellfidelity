"""Loading and gene harmonisation for cross-source comparisons.

Lifted out of ``analysis/04_isogenic_pair.py`` so that more than one analysis
script can use it. Analysis scripts are named with a leading digit and are
therefore not importable; shared code belongs here.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

__all__ = ["load_engineered", "load_reference", "load_multitype_reference",
           "harmonise", "downsample_to_common_depth", "stable_seed",
           "as_table", "LINEAGE_PATTERNS", "check_caps"]

#: Label patterns per lineage. HLCA carries both the CELLxGENE CL vocabulary in
#: ``cell_type`` and the authors' curated ``ann_level_*`` hierarchy, and the two
#: disagree on wording, so each entry covers both.
LINEAGE_PATTERNS = {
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

    "AT2": ["type ii pneumocyte", "alveolar type 2", "at2", "pulmonary alveolar type 2"],
    "AT1": ["type i pneumocyte", "alveolar type 1", "at1"],
    "basal": ["basal"],
    "ciliated": ["ciliated"],
    "endothelial": ["endothelial", "ec capillary", "ec arterial", "ec venous"],
    # An entry must resolve to EXACTLY ONE label in the cell-type column it is
    # used with. analysis/06 refuses a multi-label target, and rightly: the
    # on-target vote would be split between the matches and every population
    # would look off-target.
    #
    # This bit the iLM run. The He 2022 fetal atlas splits fibroblasts into
    # nine subtypes in `new_celltype` ("Mid fibro", "Alveolar fibro", "Early
    # fibro", ...), so a ["fibro"] pattern matched all nine. Worse, those
    # subtypes cannot individually carry the analysis: only 2 of 12 donors have
    # >=100 "Early fibro" cells and 5 of 12 have >=100 "Mid fibro", so none of
    # them can supply a leave-one-donor-out null (trap 4). The atlas's
    # `broad_celltype` column carries a single "Fibroblast" label with 31,413
    # cells across 12 of 12 donors, which is above the seven-unit plateau this
    # project measured. So the fibroblast target is written against
    # `broad_celltype`, and iLM is scored with --cell-type-col broad_celltype.
    #
    # "fibroblast" must not also match "Myofibro & SMC", which is a separate
    # broad label, hence the full word rather than the "fibro" stem.
    # Both spellings, so match_labels()'s exact-match rule lands on a single
    # label in each atlas: "Fibroblast" in the He 2022 fetal atlas's
    # `broad_celltype`, "Fibroblasts" in the HLCA's `ann_level_3`. Without the
    # plural the HLCA falls back to substring matching and also catches
    # "Myofibroblasts".
    "fibroblast": ["fibroblast", "fibroblasts"],
    "myofibroblast": ["myofibro & smc"],
    # Tsukui et al. 2020 adult human lung mesenchyme (GSE132771), `subtype`
    # column of data/ref_tsukui.h5ad. USE ONLY WITH ref_tsukui. Against it,
    # exact matching resolves each key to one Tsukui label. Against any other
    # atlas there is no exact match and match_labels falls back to substring
    # matching -- tested: "tsukui_alveolar" on HLCA-style labels resolves to
    # "alveolar type 2", a different cell type. The key name does not protect
    # against that; the check_reference step printing the resolved label does. Only the
    # first five are present in all 6 donors; Fibrotic is in the 3 IPF donors
    # only, so it can be named as an off-target destination but not calibrated.
    "tsukui_alveolar": ["alveolar"],
    "tsukui_adventitial": ["adventitial"],
    "tsukui_pericyte": ["pericyte"],
    "tsukui_vsm": ["vsm"],
    "tsukui_ductal": ["ductal"],
    "tsukui_fibrotic": ["fibrotic"],
    # data/ref_lung_mes.h5ad (fetal + adult mesenchyme), `label` column.
    "lungmes_adult_alveolar": ["adult alveolar"],
}



def check_caps(target: int, other: int, allow_unequal: bool = False) -> None:
    """Refuse a reference whose target type is over-represented.

    The per-study caps decide how much of the reference each cell type gets.
    The long-standing default here was 800 for the target and 100 for every
    other type, which stacks the nearest-neighbour vote about 8:1 toward the
    target. That is not a neutral default: on the one comparison in this
    project with primary and engineered cells in the SAME capture, it erased
    the difference between them entirely -- the mean separation fell from 26
    points at equal caps to 0.5 points, i.e. iPSC-derived cells scored exactly
    as primary-like as primary cells from the same tube.

    Unequal caps are still reachable, because the cap-sensitivity analysis
    needs them, but only on purpose and never by default.
    """
    if target == other:
        return
    if allow_unequal:
        print(f"  WARNING: unequal reference caps (target {target}, other "
              f"{other}). The neighbour vote is biased {target/max(other,1):.1f}:1 "
              "toward the target, which flatters every query population. This "
              "run is only interpretable against another run at the same caps.")
        return
    raise SystemExit(
        f"\nRefusing to build a reference with unequal caps: target {target}, "
        f"other {other}.\n"
        f"  The neighbour vote would be biased {target/max(other,1):.1f}:1 toward "
        "the target, which flatters every query population and has been measured\n"
        "  here to erase a real engineered-vs-primary difference.\n"
        "  Set --max-per-study-other equal to --max-per-study-target, or pass\n"
        "  --allow-unequal-caps if the imbalance is the point (a cap-sensitivity\n"
        "  run). Scores from unequal caps are not comparable with scores from\n"
        "  equal ones.\n")


def match_labels(labels, patterns):
    """Labels a lineage's patterns select, preferring an EXACT match.

    Substring matching alone cannot separate a label from one that contains
    it. In the HLCA, `ann_level_3` carries both ``Fibroblasts`` (20,384 cells,
    10 studies) and ``Myofibroblasts`` (716, 9), and any pattern matching the
    first as a substring matches the second too -- which `analysis/06` then
    refuses, rightly, because the on-target vote would be split between them.

    So: if any pattern equals a label outright, ignoring case and surrounding
    space, only exact matches are returned. Otherwise the previous substring
    behaviour applies, which is what the multi-word CL names rely on
    ("type ii pneumocyte" against "pulmonary alveolar type 2 cell").
    """
    labels = list(labels)
    pats = [p.strip().lower() for p in patterns]
    exact = [c for c in labels if str(c).strip().lower() in pats]
    if exact:
        return exact
    return [c for c in labels if any(p in str(c).lower() for p in pats)]


def load_engineered(path: Path):
    """Read a directory written by ``scripts/seurat_export.R``."""
    import scipy.io as sio
    import scipy.sparse as sp

    path = Path(path)
    # Two matrix formats. `counts.mtx` is MatrixMarket text, genes x cells, as
    # seurat_export.R and merge_exports.py have always written it. `counts.npz`
    # is the same matrix stored as cells x genes CSR; it is an order of
    # magnitude smaller and is what seurat_to_export.py writes, because the
    # immune compendium is 343,976 cells and its .mtx would be ~20 GB of text.
    # Both are read here so every existing export keeps working unchanged.
    npz, mtx = path / "counts.npz", path / "counts.mtx"
    need = ["barcodes.tsv", "features.tsv", "metadata.csv"]
    missing = [f for f in need if not (path / f).exists()]
    if not (npz.exists() or mtx.exists()):
        missing.append("counts.npz or counts.mtx")
    if missing:
        raise SystemExit(f"{path} is missing {missing}. Run scripts/seurat_to_export.py first.")

    if npz.exists():
        M = sp.load_npz(npz).tocsr()             # already cells x genes
    else:
        M = sio.mmread(mtx)                      # genes x cells, as Seurat stores it
        M = sp.csr_matrix(M).T.tocsr()           # -> cells x genes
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
                   patterns, random_state: int = 0):
    """One lineage from HLCA, capped per study, thin studies dropped."""
    import anndata as ad
    import scipy.sparse as sp

    adata = ad.read_h5ad(h5ad, backed="r")
    obs = adata.obs
    labels = match_labels(obs[cell_type_col].unique(), patterns)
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

    # Which cells a capped study contributes is a random draw. The seed is a
    # parameter so that draw can be repeated with another one (seed
    # replicates); 0 reproduces every run made before the parameter existed.
    rng = np.random.default_rng(random_state)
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
                             max_per_study_target=800, max_per_study_other=800,
                             min_cells_per_type=300, min_studies_per_type=3,
                             exclude_types=(), allow_unequal_caps=False,
                             random_state: int = 0):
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
    check_caps(max_per_study_target, max_per_study_other, allow_unequal_caps)
    import anndata as ad
    import scipy.sparse as sp

    adata = ad.read_h5ad(h5ad, backed="r")
    obs = adata.obs
    types = pd.Series(obs[cell_type_col].astype(str).values)
    studies_all = pd.Series(obs[study_col].astype(str).values)

    matches = match_labels(types.unique(), target_patterns)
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

    # Which cells a capped study contributes is a random draw. The seed is a
    # parameter so that draw can be repeated with another one (seed
    # replicates); 0 reproduces every run made before the parameter existed.
    rng = np.random.default_rng(random_state)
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


def stable_seed(name) -> int:
    """A seed derived from a NAME, so it cannot move with call order.

    Python's ``hash()`` is salted per process and must never be used here: a
    run would not reproduce itself tomorrow.
    """
    return int.from_bytes(
        hashlib.blake2b(str(name).encode("utf-8"), digest_size=8).digest(), "big")


def downsample_to_common_depth(matrices: dict, target=None, random_state: int = 0):
    """Binomially thin every matrix to one median library size.

    Why this and not a depth-invariant representation
    -------------------------------------------------
    `RankPCA` was built on the premise that a cell's rank ORDER of genes barely
    moves when the library is sequenced deeper, so a difference surviving rank
    encoding would not be a depth difference. Measured on simulated data where
    two halves of ONE population differ only in depth (binomial thinning to 40%,
    2.5x shallower), with the true gap exactly zero:

        HVGPCA   +2.01 spreads
        RankPCA  +3.65 spreads

    The premise is wrong for sparse counts. Depth does not merely reorder the
    detected genes, it changes WHICH genes are detected -- 1,268 against 1,106 in
    that test -- and a gene that drops out swings from a nonzero rank score to
    exactly 0, a larger perturbation than its log-CP10K going from small to
    zero. Averaging ranks within ties helps a little (3.56 -> 3.11) and does not
    rescue it. **RankPCA is not a depth control and must not be described as
    one.** It remains an alternative representation, nothing more.

    Thinning is the generative model for sequencing less deeply, so it removes
    the difference rather than hoping something ignores it. Same simulation,
    after thinning everything to a common depth:

        HVGPCA   +0.10 spreads
        RankPCA  +0.18 spreads

    The reference is thinned too
    ----------------------------
    Matching the query populations to each other but not to the reference just
    moves the confound: every query would then share a depth gap against the
    reference. Pass the reference in with the queries.

    Parameters
    ----------
    matrices
        ``{name: 2-D count array}``. Raw counts -- thinning normalised data is
        meaningless.
    target
        Target median UMI per cell. ``None`` uses the smallest median across the
        matrices, because thinning up is impossible and pretending otherwise
        would invent counts.

    Returns
    -------
    (dict of thinned arrays, the target used)
    """
    meds = {k: float(np.median(np.asarray(M).sum(axis=1))) for k, M in matrices.items()}
    if target is None:
        target = min(meds.values())
    target = float(target)
    print(f"  downsampling to a common {target:,.0f} UMI/cell:")
    out = {}
    for k, M in matrices.items():
        # One rng PER MATRIX, seeded by name rather than by position in this
        # loop. A single shared rng made every matrix after the first depend on
        # how many preceded it, so adding or removing a population silently
        # re-thinned all the others. Measured 15 Oct 2026: the same 2,853
        # GSE160801 corrected-d113 cells scored a 21.5% band in a run holding
        # seven populations and 0.5% in a run holding five, while two identical
        # runs agreed to within one point. Trap 11, one level down.
        rng = np.random.default_rng([random_state, stable_seed(k)])
        M = np.asarray(M, dtype=np.float64)
        tot = M.sum(axis=1)
        p = np.clip(target / np.maximum(tot, 1.0), 0.0, 1.0)
        Y = np.empty_like(M)
        for i in range(M.shape[0]):
            Y[i] = M[i] if p[i] >= 1.0 else rng.binomial(M[i].astype(np.int64), p[i])
        out[k] = Y
        print(f"    {k:>24}  {meds[k]:>8,.0f} -> {np.median(Y.sum(axis=1)):>8,.0f}"
              + ("   (already at or below target)" if meds[k] <= target else ""))
    return out, target


def as_table(df, **kw) -> str:
    """A markdown table, or a plain one where `tabulate` is not installed.

    `DataFrame.to_markdown` needs tabulate, and it is the LAST thing a report
    writes. A reference-density run finished, printed its coverage table to the
    terminal, and then died on the import while writing that same table to the
    report -- the numbers survived only because they were on screen. That is
    trap 18 wearing a formatting library: presentation must never decide
    whether an hour of work is kept.

    `floatfmt` is accepted and ignored by the fallback.
    """
    try:
        return df.to_markdown(**kw)
    except ImportError:
        return df.to_string(index=bool(kw.get("index", True)))
