"""Distance statistics and calibrated scores.

Everything here is embedding-agnostic: it takes 2-D float arrays of shape
(n_cells, n_dims) and never looks at genes.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats
from sklearn.neighbors import NearestNeighbors

__all__ = ["knn_distance", "empirical_fidelity", "uniformity", "UniformityResult"]


def knn_distance(
    X_query: np.ndarray,
    X_reference: np.ndarray,
    *,
    k: int = 15,
    metric: str = "cosine",
) -> np.ndarray:
    """Mean distance from each query cell to its k nearest reference cells.

    This is the only place a "how far from the reference" number is produced.
    It is deliberately simple: the contribution of this package is the
    calibration applied on top, not a clever distance.

    Parameters
    ----------
    X_query, X_reference
        Embeddings, shape (n_cells, n_dims).
    k
        Number of neighbours. Must not exceed ``len(X_reference)``.
    metric
        Any metric understood by sklearn. Use ``cosine`` for foundation-model
        embeddings (UCE, SCimilarity) and ``euclidean`` for PCA / scVI latents.

    Returns
    -------
    np.ndarray
        Shape (n_query,). Larger means further from the reference.
    """
    X_query = np.asarray(X_query, dtype=np.float64)
    X_reference = np.asarray(X_reference, dtype=np.float64)
    if X_query.ndim != 2 or X_reference.ndim != 2:
        raise ValueError("embeddings must be 2-D (n_cells, n_dims)")
    if X_query.shape[1] != X_reference.shape[1]:
        raise ValueError(
            f"dimension mismatch: query has {X_query.shape[1]}, "
            f"reference has {X_reference.shape[1]}"
        )
    k_eff = min(k, len(X_reference))
    if k_eff < 1:
        raise ValueError("reference is empty")

    nn = NearestNeighbors(n_neighbors=k_eff, metric=metric).fit(X_reference)
    distances, _ = nn.kneighbors(X_query)
    return distances.mean(axis=1)


def empirical_fidelity(d_query: np.ndarray, d_null: np.ndarray) -> np.ndarray:
    """Fraction of null distances at least as large as each query distance.

    Interpretation
    --------------
    1.0  query cell is closer to the reference than every genuine primary cell
         in the null (suspicious -- usually means leakage or a shared batch)
    0.5  query cell is an unremarkable primary cell from an unseen study
    0.0  query cell is further from the reference than every genuine primary

    Add-one smoothing keeps scores strictly inside (0, 1) so that downstream
    uniformity testing is well defined.
    """
    d_query = np.asarray(d_query, dtype=np.float64)
    d_null = np.asarray(d_null, dtype=np.float64)
    if d_null.size == 0:
        raise ValueError("null distribution is empty")
    # searchsorted on the sorted null: count of null >= each query value.
    null_sorted = np.sort(d_null)
    n_ge = len(null_sorted) - np.searchsorted(null_sorted, d_query, side="left")
    return (n_ge + 1.0) / (len(null_sorted) + 2.0)


@dataclass(frozen=True)
class UniformityResult:
    """Departure of a fidelity-score distribution from Uniform(0, 1)."""

    ks_statistic: float
    p_value: float
    median: float
    n: int
    #: Signed so that negative means "shifted toward 0", i.e. worse than primary.
    shift: float

    def __str__(self) -> str:  # pragma: no cover - cosmetic
        return (
            f"median={self.median:.3f} shift={self.shift:+.3f} "
            f"KS={self.ks_statistic:.3f} p={self.p_value:.2e} n={self.n}"
        )


def uniformity(scores: np.ndarray) -> UniformityResult:
    """Test fidelity scores against the Uniform(0, 1) expected for true primaries.

    A population that is indistinguishable from genuine cross-study primary
    cells produces uniform scores. Any systematic departure toward zero is the
    fidelity gap, expressed in units that are already batch-calibrated.
    """
    scores = np.asarray(scores, dtype=np.float64).ravel()
    if scores.size == 0:
        raise ValueError("no scores to test")
    ks = stats.kstest(scores, "uniform")
    median = float(np.median(scores))
    return UniformityResult(
        ks_statistic=float(ks.statistic),
        p_value=float(ks.pvalue),
        median=median,
        n=int(scores.size),
        shift=float(median - 0.5),
    )
