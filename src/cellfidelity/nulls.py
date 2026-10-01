"""Leave-one-study-out null construction.

The batch confound cannot be removed, so it is normalised against instead.

For each fold we hold out one reference study, split its cells in half, and use
one half to define "how far from the reference does a genuine primary cell of
this type sit when it comes from a study the reference has never seen". The
other half becomes a positive control that *must* score uniform -- it measures
the noise floor of the test. Every query population is then scored against the
same reference, in the same fold, so nothing is compared across different
reference sizes or compositions.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np
import pandas as pd

from cellfidelity.metrics import empirical_fidelity, knn_distance, uniformity

__all__ = [
    "FoldResult",
    "leave_one_study_out",
    "leave_one_study_out_fitted",
    "summarise_folds",
    "POSITIVE_CONTROL",
]

#: Reserved group name for the held-out primary half. Scores uniform by design.
POSITIVE_CONTROL = "positive_control"


@dataclass
class FoldResult:
    """Fidelity scores for every group, against one leave-one-study-out reference."""

    held_out_study: str
    n_reference_cells: int
    n_reference_studies: int
    n_null_cells: int
    scores: dict[str, np.ndarray] = field(default_factory=dict)

    def summary(self) -> pd.DataFrame:
        rows = []
        for group, s in self.scores.items():
            u = uniformity(s)
            rows.append(
                {
                    "held_out_study": self.held_out_study,
                    "group": group,
                    "n_cells": u.n,
                    "median_fidelity": u.median,
                    "shift": u.shift,
                    "ks_statistic": u.ks_statistic,
                    "p_value": u.p_value,
                }
            )
        return pd.DataFrame(rows)


def leave_one_study_out(
    reference_X: np.ndarray,
    reference_study: np.ndarray,
    groups: Mapping[str, np.ndarray],
    *,
    k: int = 15,
    metric: str = "cosine",
    n_eval: int | None = 500,
    max_null: int = 2000,
    min_study_cells: int = 40,
    random_state: int | None = 0,
) -> list[FoldResult]:
    """Score each query group against a null built from held-out primary studies.

    Parameters
    ----------
    reference_X
        Embeddings of primary cells of the *target* cell type only, shape
        (n_cells, n_dims). Mixing cell types here silently inflates the null
        and will make everything look faithful.
    reference_study
        Study / dataset label per reference cell, length n_cells. This is the
        batch axis the null is built over, so it must be the real provenance
        label (e.g. HLCA ``study``), not a sample or donor id nested within one
        protocol.
    groups
        Mapping of name -> embedding array for each population to score. Include
        at least one population you expect to fail (a different cell type) --
        without it you cannot tell a working metric from a broken one.
    k
        Neighbours for the distance statistic.
    metric
        ``cosine`` for foundation-model embeddings, ``euclidean`` for PCA/scVI.
    n_eval
        Subsample every group to this many cells per fold so that the
        uniformity test has equal power across groups. ``None`` uses all cells.
    max_null
        Cap on null cells per fold, for speed.
    min_study_cells
        Studies with fewer cells than this are kept in the reference but never
        held out, because a tiny null gives a coarse, unstable percentile.

    Returns
    -------
    list[FoldResult]
        One per held-out study.
    """
    reference_X = np.asarray(reference_X, dtype=np.float64)
    reference_study = np.asarray(reference_study)
    if len(reference_X) != len(reference_study):
        raise ValueError("reference_X and reference_study must have equal length")
    if POSITIVE_CONTROL in groups:
        raise ValueError(f"'{POSITIVE_CONTROL}' is a reserved group name")

    rng = np.random.default_rng(random_state)
    studies, counts = np.unique(reference_study, return_counts=True)

    if len(studies) < 3:
        warnings.warn(
            f"only {len(studies)} reference studies. The null describes the spread "
            "of cross-study batch effects, and with few studies it cannot cover "
            "the directions a new protocol might move in. Treat scores as "
            "uncalibrated below ~5 studies; see calibration_curve() in "
            "cellfidelity.validation.",
            stacklevel=2,
        )

    eligible = studies[counts >= min_study_cells]
    if len(eligible) == 0:
        raise ValueError(
            f"no study has >= {min_study_cells} cells; cannot build a null"
        )

    def _subsample(X: np.ndarray, n: int | None) -> np.ndarray:
        if n is None or len(X) <= n:
            return X
        idx = rng.choice(len(X), size=n, replace=False)
        return X[idx]

    folds: list[FoldResult] = []
    for held in eligible:
        in_held = reference_study == held
        ref = reference_X[~in_held]
        held_cells = reference_X[in_held]
        n_ref_studies = len(np.unique(reference_study[~in_held]))

        # Split the held-out study: half defines the null, half is the positive
        # control. They must not overlap or the control is scored against itself.
        order = rng.permutation(len(held_cells))
        cut = len(held_cells) // 2
        null_cells = _subsample(held_cells[order[:cut]], max_null)
        positive_cells = _subsample(held_cells[order[cut:]], n_eval)

        d_null = knn_distance(null_cells, ref, k=k, metric=metric)

        scores: dict[str, np.ndarray] = {
            POSITIVE_CONTROL: empirical_fidelity(
                knn_distance(positive_cells, ref, k=k, metric=metric), d_null
            )
        }
        for name, X in groups.items():
            X = np.asarray(X, dtype=np.float64)
            if len(X) == 0:
                continue
            d = knn_distance(_subsample(X, n_eval), ref, k=k, metric=metric)
            scores[name] = empirical_fidelity(d, d_null)

        folds.append(
            FoldResult(
                held_out_study=str(held),
                n_reference_cells=len(ref),
                n_reference_studies=n_ref_studies,
                n_null_cells=len(null_cells),
                scores=scores,
            )
        )

    return folds


def summarise_folds(folds: list[FoldResult], per_fold: bool = False) -> pd.DataFrame:
    """Aggregate fold results into a reportable table.

    With ``per_fold=False`` (default) returns one row per group with the median
    across folds and the fold-to-fold range, which is the honest headline
    number: fold spread is the real uncertainty here, not the within-fold p-value.
    """
    if not folds:
        raise ValueError("no folds to summarise")
    detail = pd.concat([f.summary() for f in folds], ignore_index=True)
    if per_fold:
        return detail
    agg = (
        detail.groupby("group")
        .agg(
            n_folds=("held_out_study", "nunique"),
            median_fidelity=("median_fidelity", "median"),
            fidelity_min=("median_fidelity", "min"),
            fidelity_max=("median_fidelity", "max"),
            median_ks=("ks_statistic", "median"),
            max_p_value=("p_value", "max"),
        )
        .reset_index()
        .sort_values("median_fidelity", ascending=False, ignore_index=True)
    )
    return agg


def leave_one_study_out_fitted(
    reference_counts: np.ndarray,
    reference_study: np.ndarray,
    group_counts: Mapping[str, np.ndarray],
    embedder_factory,
    **kwargs,
) -> list[FoldResult]:
    """Same protocol, but the representation is refit inside every fold.

    Use this for any embedding that is *learned from the data* -- HVG+PCA, scVI,
    a fine-tuned model. Fitting once on the full reference quietly breaks the
    comparison: the held-out study contributed to the basis and keeps its full
    distance, while the query never did and gets partially projected onto the
    reference manifold. The query then looks closer than genuine primary cells,
    and fidelity is overstated. On synthetic data where the true gap is zero
    this inflates the score from 0.50 to roughly 0.74.

    Refitting per fold on the fold's reference studies alone makes the held-out
    primaries and the query symmetrically unseen, which is the only way the
    percentile means what it claims.

    Frozen pretrained embeddings (UCE, SCimilarity) do not have this problem --
    nothing is fit to either set -- so they can use
    :func:`leave_one_study_out` directly on precomputed vectors. That is a real
    and underrated advantage of the zero-shot models for this task.

    Parameters
    ----------
    embedder_factory
        Zero-argument callable returning a *fresh* embedder each fold. Passing a
        single instance would carry the first fold's basis into the rest.
    """
    reference_counts = np.asarray(reference_counts)
    reference_study = np.asarray(reference_study)
    if POSITIVE_CONTROL in group_counts:
        raise ValueError(f"'{POSITIVE_CONTROL}' is a reserved group name")

    studies, counts = np.unique(reference_study, return_counts=True)
    min_study_cells = kwargs.get("min_study_cells", 40)
    eligible = studies[counts >= min_study_cells]
    if len(eligible) == 0:
        raise ValueError(f"no study has >= {min_study_cells} cells; cannot build a null")

    folds: list[FoldResult] = []
    for held in eligible:
        in_held = reference_study == held
        embedder = embedder_factory()
        embedder.fit(reference_counts[~in_held])

        X_ref = embedder.transform(reference_counts[~in_held])
        X_held = embedder.transform(reference_counts[in_held])
        groups = {
            name: embedder.transform(np.asarray(c)) for name, c in group_counts.items()
        }

        fold_kwargs = dict(kwargs)
        fold_kwargs["metric"] = fold_kwargs.get("metric", embedder.metric)
        # Re-enter the standard path with a single-fold reference: the held-out
        # study is passed as its own "study" so the split logic is shared.
        X = np.vstack([X_ref, X_held])
        study_labels = np.concatenate(
            [np.full(len(X_ref), "__reference__"), np.full(len(X_held), str(held))]
        )
        sub = _single_fold(X, study_labels, str(held), groups, **fold_kwargs)
        folds.append(sub)

    return folds


def _single_fold(
    X: np.ndarray,
    study: np.ndarray,
    held: str,
    groups: Mapping[str, np.ndarray],
    *,
    k: int = 15,
    metric: str = "euclidean",
    n_eval: int | None = 500,
    max_null: int = 2000,
    min_study_cells: int = 40,
    random_state: int | None = 0,
) -> FoldResult:
    """Score one fold whose reference and held-out study are already embedded."""
    rng = np.random.default_rng(random_state)
    in_held = study == held
    ref = X[~in_held]
    held_cells = X[in_held]

    def _sub(A: np.ndarray, n: int | None) -> np.ndarray:
        if n is None or len(A) <= n:
            return A
        return A[rng.choice(len(A), size=n, replace=False)]

    order = rng.permutation(len(held_cells))
    cut = len(held_cells) // 2
    null_cells = _sub(held_cells[order[:cut]], max_null)
    positive_cells = _sub(held_cells[order[cut:]], n_eval)

    d_null = knn_distance(null_cells, ref, k=k, metric=metric)
    scores = {
        POSITIVE_CONTROL: empirical_fidelity(
            knn_distance(positive_cells, ref, k=k, metric=metric), d_null
        )
    }
    for name, G in groups.items():
        G = np.asarray(G, dtype=np.float64)
        if len(G) == 0:
            continue
        scores[name] = empirical_fidelity(
            knn_distance(_sub(G, n_eval), ref, k=k, metric=metric), d_null
        )

    return FoldResult(
        held_out_study=held,
        n_reference_cells=len(ref),
        n_reference_studies=-1,
        n_null_cells=len(null_cells),
        scores=scores,
    )
