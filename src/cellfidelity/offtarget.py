"""Off-target and out-of-distribution detection.

This is the most batch-robust of the three readouts. Asking "does this cell have
*any* good match in the primary reference, and is that match the cell type we
intended" is a coarse question, and coarse questions survive protocol
differences that a fine-grained distance does not. A stray hepatic or neural
population in an iAT2 prep sits outside every lung reference by a margin far
larger than any dissociation artefact.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

__all__ = ["OffTargetResult", "off_target_report"]


@dataclass
class OffTargetResult:
    """Per-population summary of label mismatch and out-of-distribution cells."""

    n_cells: int
    target_label: str
    #: Nearest neighbours vote for the intended cell type.
    frac_on_target: float
    #: Nearest neighbours vote for some other annotated primary cell type.
    frac_off_target: float
    #: No good match anywhere in the reference, regardless of label.
    frac_ood: float
    #: Breakdown of which labels the off-target cells matched to.
    label_counts: pd.Series
    #: Per-cell detail, for plotting and for chasing specific populations.
    per_cell: pd.DataFrame
    #: Mean per-cell fraction of neighbours labelled with the target type.
    #: Continuous, so it survives where an on/off call saturates: it keeps the
    #: difference between a population at 0.47 and one at 0.02, which a strict
    #: rule collapses to "both off-target".
    mean_target_vote: float

    def __str__(self) -> str:  # pragma: no cover - cosmetic
        return (
            f"{self.target_label}: on-target {self.frac_on_target:.1%}, "
            f"off-target {self.frac_off_target:.1%}, OOD {self.frac_ood:.1%} "
            f"(n={self.n_cells})"
        )


def off_target_report(
    X_query: np.ndarray,
    X_reference: np.ndarray,
    reference_labels: np.ndarray,
    target_label: str,
    *,
    d_null: np.ndarray | None = None,
    ood_quantile: float = 0.99,
    k: int = 15,
    metric: str = "cosine",
    vote_threshold: float = 0.5,
    vote_rule: str = "plurality",
) -> OffTargetResult:
    """Classify each query cell against a multi-cell-type primary reference.

    Parameters
    ----------
    X_reference, reference_labels
        A reference spanning *all* plausible cell types, not just the target.
        Restricting it to the target type makes off-target detection impossible
        by construction -- every cell's nearest neighbour is then on-target.
    d_null
        Null distances from :func:`cellfidelity.nulls.leave_one_study_out`. The
        OOD threshold is the ``ood_quantile`` of these, so "no good match" means
        "further from the reference than essentially any genuine primary cell".
        Without it, no OOD call is made and ``frac_ood`` is 0.
    vote_rule
        ``"plurality"`` (default) calls a cell on-target when the target type is
        *the most common* label among its k neighbours. ``"majority"`` requires
        ``vote_threshold`` of them.

        Plurality is the right rule once the reference carries more than a
        handful of types. With 24 types and the target holding a few per cent of
        the reference, a majority rule asks for 8 of 15 neighbours to be the
        target -- so a cell whose single most common neighbour label is the
        target still fails, and on-target fractions collapse to a few per cent
        for reasons that are about the reference's class count rather than about
        the cells. Measured on the SFTPC pair with 24 HLCA types: majority gave
        4.6-22.4% on-target for populations a plurality rule reads very
        differently. Use ``"majority"`` only with a two- or three-class
        reference, or when a deliberately strict call is wanted.
    vote_threshold
        Fraction of the k neighbours that must agree, under ``"majority"`` only.

    Returns
    -------
    OffTargetResult
    """
    X_query = np.asarray(X_query, dtype=np.float64)
    X_reference = np.asarray(X_reference, dtype=np.float64)
    reference_labels = np.asarray(reference_labels).astype(str)
    if len(X_reference) != len(reference_labels):
        raise ValueError("X_reference and reference_labels must have equal length")
    if target_label not in set(reference_labels):
        raise ValueError(
            f"target_label {target_label!r} absent from reference_labels; "
            f"available: {sorted(set(reference_labels))[:10]}"
        )

    k_eff = min(k, len(X_reference))
    nn = NearestNeighbors(n_neighbors=k_eff, metric=metric).fit(X_reference)
    distances, indices = nn.kneighbors(X_query)
    neighbour_labels = reference_labels[indices]

    if vote_rule not in {"plurality", "majority"}:
        raise ValueError(f"vote_rule must be 'plurality' or 'majority', got {vote_rule!r}")

    target_votes = (neighbour_labels == target_label).mean(axis=1)

    # Most common neighbour label, and its count, per query cell.
    def _top(row: np.ndarray) -> tuple[str, int]:
        vals, cnts = np.unique(row, return_counts=True)
        i = int(np.argmax(cnts))
        return str(vals[i]), int(cnts[i])

    top = [_top(r) for r in neighbour_labels]
    majority = np.array([t[0] for t in top])
    top_count = np.array([t[1] for t in top])

    if vote_rule == "majority":
        on_target = target_votes >= vote_threshold
    else:
        # Strict plurality: the target must beat every other label outright.
        # Ties go against the target, so the call stays conservative.
        target_count = (neighbour_labels == target_label).sum(axis=1)
        on_target = (majority == target_label) & (target_count == top_count)

    mean_d = distances.mean(axis=1)
    if d_null is not None and len(d_null) > 0:
        threshold = float(np.quantile(np.asarray(d_null, dtype=np.float64), ood_quantile))
        ood = mean_d > threshold
    else:
        threshold = float("inf")
        ood = np.zeros(len(X_query), dtype=bool)

    # OOD takes precedence: a cell with no good match anywhere should not be
    # counted as a confident match to whatever happens to be least far away.
    on_target = on_target & ~ood
    off_target = ~on_target & ~ood

    per_cell = pd.DataFrame(
        {
            "mean_knn_distance": mean_d,
            "target_vote_fraction": target_votes,
            "majority_label": majority,
            "call": np.where(ood, "ood", np.where(on_target, "on_target", "off_target")),
        }
    )

    label_counts = (
        per_cell.loc[per_cell["call"] == "off_target", "majority_label"]
        .value_counts()
        .rename("n_cells")
    )

    return OffTargetResult(
        n_cells=len(X_query),
        target_label=target_label,
        frac_on_target=float(on_target.mean()),
        mean_target_vote=float(target_votes.mean()),
        frac_off_target=float(off_target.mean()),
        frac_ood=float(ood.mean()),
        label_counts=label_counts,
        per_cell=per_cell,
    )
