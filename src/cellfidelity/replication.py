"""Study-level nulls: getting the unit of replication right.

Why this module exists
----------------------
Scoring thousands of cells from one engineered line gives a very precise
estimate of a quantity whose uncertainty is not cell-level at all. A single
differentiation carries a single batch draw, and the cell-level fidelity score
is largely a readout of where that one draw happened to land. On synthetic data
with the true gap set to zero, independent lines produced median scores with a
standard deviation of ~0.3, spanning 0.04 to 0.96, and 20-33% of them would have
been called a fidelity gap at any sensible cell-level threshold.

More cells do not help. More studies in the reference do not help. The only
thing that helps is replication at the level that carries the batch draw: the
independent line, or the independent differentiation.

So the null has to be built at the same level. :func:`study_level_null` scores
each genuine primary study *as if it were a foreign population* -- held out of
the reference entirely, exactly like the engineered line -- which yields a
distribution of study-level scores that engineered lines can be compared
against on equal terms.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from cellfidelity.metrics import empirical_fidelity, knn_distance
from cellfidelity.validation import Verdict

__all__ = [
    "study_level_null",
    "score_lines",
    "distance_diagnostics",
    "paired_within_fold",
    "line_level_test",
    "naive_vs_line_level",
]


def study_level_null(
    reference_counts_or_X: np.ndarray,
    reference_study: np.ndarray,
    *,
    embedder_factory=None,
    metric: str = "cosine",
    n_pairs: int = 30,
    k: int = 15,
    n_eval: int = 200,
    random_state: int = 0,
) -> np.ndarray:
    """Median fidelity a real primary study gets when treated as a query.

    For each sampled ordered pair of studies ``(i, j)``, the reference excludes
    *both*: study ``i`` supplies the null distances and study ``j`` is scored as
    a foreign population. Excluding both is what makes the comparison fair --
    leaving ``j`` in the reference would let it be its own nearest neighbour and
    return a meaninglessly high score.

    Parameters
    ----------
    reference_counts_or_X
        Raw counts if ``embedder_factory`` is given, otherwise precomputed
        embeddings (the frozen UCE / SCimilarity path).
    embedder_factory
        Zero-argument callable returning a fresh embedder, refit per pair. Omit
        for frozen pretrained embeddings, which need no refitting.

    Returns
    -------
    np.ndarray
        One median fidelity per sampled pair. This is the distribution an
        engineered line must be compared against.
    """
    A = np.asarray(reference_counts_or_X)
    study = np.asarray(reference_study)
    rng = np.random.default_rng(random_state)
    studies = np.unique(study)
    if len(studies) < 3:
        raise ValueError(
            f"need >= 3 studies to build a study-level null, got {len(studies)}"
        )

    pairs = [(i, j) for i in studies for j in studies if i != j]
    if len(pairs) > n_pairs:
        pairs = [pairs[t] for t in rng.choice(len(pairs), size=n_pairs, replace=False)]

    def _sub(M: np.ndarray, n: int) -> np.ndarray:
        return M if len(M) <= n else M[rng.choice(len(M), size=n, replace=False)]

    scores = []
    for i, j in pairs:
        ref_mask = (study != i) & (study != j)
        if ref_mask.sum() < k:
            continue
        if embedder_factory is not None:
            emb = embedder_factory().fit(A[ref_mask])
            X_ref = emb.transform(A[ref_mask])
            X_null = emb.transform(A[study == i])
            X_qry = emb.transform(A[study == j])
            m = emb.metric
        else:
            X_ref, X_null, X_qry, m = A[ref_mask], A[study == i], A[study == j], metric

        d_null = knn_distance(_sub(X_null, 500), X_ref, k=k, metric=m)
        d_qry = knn_distance(_sub(X_qry, n_eval), X_ref, k=k, metric=m)
        scores.append(float(np.median(empirical_fidelity(d_qry, d_null))))

    return np.asarray(scores)


def line_level_test(
    line_scores: np.ndarray,
    study_null: np.ndarray,
    *,
    alpha: float = 0.05,
) -> Verdict:
    """Do engineered lines score lower than genuine primary studies do?

    ``line_scores`` must contain one value per *independent line or
    differentiation*, not per cell. Passing per-cell scores here will produce a
    confidently tiny p-value that means nothing, because the cells within a line
    are not independent draws of the thing being tested.

    Uses a one-sided Mann-Whitney U, which needs no distributional assumption
    and tolerates the small n that this design inevitably has.
    """
    line_scores = np.asarray(line_scores, dtype=float).ravel()
    study_null = np.asarray(study_null, dtype=float).ravel()

    checks: dict[str, tuple[bool, str]] = {}
    n_lines = len(line_scores)

    enough = n_lines >= 3
    checks["enough independent lines"] = (
        enough,
        f"n={n_lines} (>=3 needed for any power; n=1 is uninterpretable, "
        "see module docstring)",
    )

    if n_lines == 0 or len(study_null) == 0:
        return Verdict(name="line-level fidelity test", passed=False, checks=checks)

    u = stats.mannwhitneyu(line_scores, study_null, alternative="less")
    significant = bool(u.pvalue < alpha)
    # Common-language effect size: P(a random line scores below a random study).
    effect = float(u.statistic / (n_lines * len(study_null)))

    checks["lines score below primary studies"] = (
        significant,
        f"median line {np.median(line_scores):.3f} vs median study "
        f"{np.median(study_null):.3f}; P(line < study) = {1 - effect:.2f}; "
        f"p = {u.pvalue:.3g}",
    )

    table = pd.DataFrame(
        {
            "quantity": ["line_scores", "study_null"],
            "n": [n_lines, len(study_null)],
            "median": [float(np.median(line_scores)), float(np.median(study_null))],
            "p10": [
                float(np.percentile(line_scores, 10)),
                float(np.percentile(study_null, 10)),
            ],
            "p90": [
                float(np.percentile(line_scores, 90)),
                float(np.percentile(study_null, 90)),
            ],
        }
    )
    return Verdict(
        name="line-level fidelity test",
        passed=enough and significant,
        checks=checks,
        table=table,
    )


def score_lines(
    reference_counts_or_X: np.ndarray,
    reference_study: np.ndarray,
    line_data: dict,
    *,
    embedder_factory=None,
    metric: str = "cosine",
    n_repeats: int = 8,
    k: int = 15,
    n_eval: int = 200,
    random_state: int = 0,
) -> dict:
    """Score engineered lines under *exactly* the protocol used for the null.

    :func:`study_level_null` excludes two studies from the reference (one to
    supply null distances, one being scored). A line must therefore also be
    scored against a reference of that same size, or it is compared against a
    denser manifold than the null was and the score is biased -- small, but in
    the direction that matters, and entirely avoidable.

    Returns
    -------
    dict
        Line id -> median fidelity, averaged over ``n_repeats`` random choices
        of which studies to drop.
    """
    A = np.asarray(reference_counts_or_X)
    study = np.asarray(reference_study)
    rng = np.random.default_rng(random_state)
    studies = np.unique(study)
    if len(studies) < 3:
        raise ValueError("need >= 3 reference studies")

    def _sub(M: np.ndarray, n: int) -> np.ndarray:
        return M if len(M) <= n else M[rng.choice(len(M), size=n, replace=False)]

    acc: dict[str, list[float]] = {name: [] for name in line_data}
    for _ in range(n_repeats):
        i, j = rng.choice(studies, size=2, replace=False)
        ref_mask = (study != i) & (study != j)
        if ref_mask.sum() < k:
            continue
        if embedder_factory is not None:
            emb = embedder_factory().fit(A[ref_mask])
            X_ref = emb.transform(A[ref_mask])
            X_null = emb.transform(A[study == i])
            m = emb.metric
            tf = emb.transform
        else:
            X_ref, X_null, m = A[ref_mask], A[study == i], metric
            tf = np.asarray

        d_null = knn_distance(_sub(X_null, 500), X_ref, k=k, metric=m)
        for name, Q in line_data.items():
            d_q = knn_distance(_sub(tf(np.asarray(Q)), n_eval), X_ref, k=k, metric=m)
            acc[name].append(float(np.median(empirical_fidelity(d_q, d_null))))

    return {name: float(np.mean(v)) if v else float("nan") for name, v in acc.items()}


def distance_diagnostics(
    reference_counts_or_X: np.ndarray,
    reference_study: np.ndarray,
    line_data: dict,
    *,
    embedder_factory=None,
    metric: str = "cosine",
    n_repeats: int = 8,
    k: int = 15,
    n_eval: int = 200,
    random_state: int = 0,
    return_folds: bool = False,
):
    """Raw distances behind the fidelity percentile, with their fold dispersion.

    Why this exists
    ---------------
    :func:`empirical_fidelity` is a percentile against the null. A percentile
    has no resolution outside the null's range: once every query cell is
    further from the reference than every null cell, the score is pinned near
    zero and *stays* there however much further the query moves. Two
    populations can then differ enormously and score the same.

    That failure is invisible in the score itself -- 0.02 and 0.04 look like a
    small difference rather than like two values sharing a floor. The only way
    to see it is to look at the distances underneath, which is what this
    returns.

    ``frac_beyond_null`` is the fraction of query cells further from the
    reference than the *largest* null distance; at 1.0 the percentile carries
    no information at all. ``n_spreads`` expresses the gap in units of the
    null's own 10-90% width, and keeps increasing after the percentile has
    stopped moving.

    Those two are not the same question, and the second is usually the live
    one. A population can be nowhere near the null's maximum and still score
    0.015, because the percentile is savagely nonlinear in the tail: the score
    counts null mass, and there is almost none out there. So a modest
    displacement reads as a catastrophic score. Treat the percentile as a
    calibrated yes/no -- "inside the range of genuine primary variation?" --
    and ``n_spreads`` as the magnitude.

    Each repeat holds out two studies exactly as :func:`study_level_null` does:
    one supplies the null distances, one is scored as a held-out primary. That
    held-out study appears as ``primary (held out)`` and is the anchor -- what
    a genuine primary population looks like in these units, on the same folds.

    ``n_spreads_sd`` is the spread of the estimate across folds. Without it a
    difference between two populations cannot be told from the noise in how
    the folds happened to be drawn, so it is reported always.

    Returns
    -------
    pd.DataFrame, or (pd.DataFrame, pd.DataFrame) when ``return_folds``
        Summary with one row per population; optionally the per-fold long
        table behind it, which is what a *paired* comparison needs -- pairing
        two populations within a fold cancels the fold-to-fold variation that
        otherwise swamps a small difference.
    """
    A = np.asarray(reference_counts_or_X)
    study = np.asarray(reference_study)
    rng = np.random.default_rng(random_state)
    studies = np.unique(study)
    if len(studies) < 3:
        raise ValueError("need >= 3 reference studies")

    def _sub(M: np.ndarray, n: int) -> np.ndarray:
        return M if len(M) <= n else M[rng.choice(len(M), size=n, replace=False)]

    rows: list[dict] = []
    scale_ratios: list[float] = []
    for fold in range(n_repeats):
        i, j = rng.choice(studies, size=2, replace=False)
        ref_mask = (study != i) & (study != j)
        if ref_mask.sum() < k:
            continue
        if embedder_factory is not None:
            emb = embedder_factory().fit(A[ref_mask])
            X_ref = emb.transform(A[ref_mask])
            X_null = emb.transform(A[study == i])
            X_held = emb.transform(A[study == j])
            m, tf = emb.metric, emb.transform
        else:
            X_ref, X_null, X_held = A[ref_mask], A[study == i], A[study == j]
            m, tf = metric, np.asarray

        d_null = knn_distance(_sub(X_null, 500), X_ref, k=k, metric=m)
        null_med = float(np.median(d_null))
        null_max = float(np.max(d_null))
        # 10-90% width, not the SD: the null is not symmetric and a single
        # distant null cell should not widen the yardstick.
        spread = float(np.percentile(d_null, 90) - np.percentile(d_null, 10))
        if spread <= 0:
            continue
        # A near-zero spread makes n_spreads meaningless. Measured on UCE
        # embeddings: primary AT2 cells sit so close together that the null's
        # 10-90% width was ~0.0064 against a median of 0.107, and dividing by a
        # tiny denominator that itself varies between folds gave the ANCHOR
        # n_spreads 1.68 +/- 7.19 -- a standard deviation four times the
        # estimate. The unit assumes the null has spread.
        scale_ratios.append(spread / null_med if null_med > 0 else float("inf"))

        queries = {"primary (held out)": _sub(X_held, n_eval)}
        for name, Q in line_data.items():
            queries[name] = _sub(tf(np.asarray(Q)), n_eval)

        for name, Xq in queries.items():
            d_q = knn_distance(Xq, X_ref, k=k, metric=m)
            rows.append({
                "fold": fold,
                "population": name,
                "median_distance": float(np.median(d_q)),
                "null_median_distance": null_med,
                "n_spreads": (float(np.median(d_q)) - null_med) / spread,
                "frac_beyond_null": float(np.mean(d_q > null_max)),
                "fidelity": float(np.median(empirical_fidelity(d_q, d_null))),
            })

    if not rows:
        raise RuntimeError("no usable folds")

    med_ratio = float(np.median(scale_ratios)) if scale_ratios else float("nan")
    if np.isfinite(med_ratio) and med_ratio < 0.10:
        print(
            f"  WARNING: the null's 10-90% width is {med_ratio:.1%} of its "
            "median. n_spreads divides by that width, so its MARGINAL values "
            "and their SDs are not interpretable here -- a denominator this "
            "small amplifies fold-to-fold wobble without bound. Read the "
            "bounded readouts (fidelity, and the composition fractions from "
            "analysis/06) for magnitude. PAIRED within-fold differences remain "
            "usable: both populations share a fold's denominator, so it "
            "cancels in the subtraction."
        )

    folds = pd.DataFrame(rows)
    out = (folds.drop(columns="fold")
                .groupby("population", as_index=False).mean(numeric_only=True))
    sd = (folds.groupby("population")["n_spreads"]
               .std(ddof=1).rename("n_spreads_sd").reset_index())
    out = out.merge(sd, on="population")
    out["n_folds"] = folds.groupby("population")["fold"].nunique().reindex(
        out["population"]).to_numpy()

    # Two distinct failure modes, reported separately because they call for
    # different fixes. Saturation means the percentile is out of range and a
    # different readout is needed. Tail means it is in range but compressed --
    # the score is still a measurement, just a bad magnitude scale.
    out["saturated"] = out["frac_beyond_null"] > 0.99
    out["in_null_tail"] = out["fidelity"] < 0.05
    #: Null 10-90% width as a fraction of its median. Below ~0.10 the n_spreads
    #: scale is degenerate; see the warning above.
    out["null_scale_ratio"] = med_ratio

    # The null-scale guard above watches the DENOMINATOR, and it misses the
    # failure it was written for whenever the denominator is fine and the
    # estimate wobbles anyway. Measured on UCE, Oct 2026: null_scale_ratio was
    # 3.45 -- far from the 0.10 that triggers the warning -- while the ANCHOR
    # came back at 1.68 +/- 7.19 across folds. Nothing fired.
    #
    # The direct test is whether the estimate survives its own spread, so make
    # it a column and say so. A row with unstable=True is not a small number or
    # a large one; it is not a measurement, and it must not be ranked, compared
    # or quoted. Paired within-fold differences are exempt for the usual
    # reason: both populations share a fold's denominator, so it cancels.
    out["unstable"] = out["n_spreads_sd"] > out["n_spreads"].abs()
    if bool(out["unstable"].any()):
        bad = ", ".join(
            f"{r.population} ({r.n_spreads:+.2f} +/- {r.n_spreads_sd:.2f})"
            for r in out[out["unstable"]].itertuples())
        print("  WARNING: the fold-to-fold SD exceeds the estimate itself for: "
              + bad + ". Those marginal n_spreads are unmeasured, not high or "
              "low. Use the paired within-fold differences, or a bounded "
              "readout.")

    # Anchor first, then furthest-to-nearest.
    out["_anchor"] = out["population"] != "primary (held out)"
    out = (out.sort_values(["_anchor", "n_spreads"], ascending=[True, False])
              .drop(columns="_anchor").reset_index(drop=True))
    return (out, folds) if return_folds else out


def paired_within_fold(folds: pd.DataFrame, pairs: dict, column: str = "n_spreads") -> pd.DataFrame:
    """Compare two populations inside each fold, then summarise across folds.

    Folds share the same cells and differ only in which two studies were held
    out, so the fold-to-fold scatter is numerical, not biological. Subtracting
    within a fold removes it and leaves the quantity actually being asked
    about. The same property is why the output carries no p-value: folds are
    re-draws of one dataset, not independent replicates, and a test over them
    would manufacture significance in exactly the way this package exists to
    warn about. ``frac_folds_negative`` describes how stable the measurement
    is, not how much evidence there is.

    Parameters
    ----------
    pairs
        Label -> ``(population_a, population_b)``. The reported difference is
        ``a - b``.
    """
    wide = folds.pivot_table(index="fold", columns="population", values=column)
    out = []
    for label, (a, b) in pairs.items():
        if a not in wide.columns or b not in wide.columns:
            continue
        d = (wide[a] - wide[b]).dropna()
        if d.empty:
            continue
        out.append({
            "comparison": label,
            "a": a,
            "b": b,
            f"mean_diff_{column}": float(d.mean()),
            f"sd_diff_{column}": float(d.std(ddof=1)) if len(d) > 1 else float("nan"),
            "n_folds": int(len(d)),
            "frac_folds_negative": float((d < 0).mean()),
        })
    return pd.DataFrame(out)


def naive_vs_line_level(
    line_scores: dict,
    per_cell_scores: dict,
    study_null: np.ndarray,
    *,
    alpha: float = 0.05,
) -> pd.DataFrame:
    """Quantify how much significance a cell-level test manufactures.

    This is the headline diagnostic of the repo. The same data is tested twice:

    * **naive** -- every engineered cell pooled and compared against the primary
      cells, treating cells as independent. n is in the thousands, so the test
      is enormously powerful and the p-value is usually vanishing.
    * **line-level** -- one score per independent line, compared against the
      study-level null. n is the number of lines, usually 3-6.

    The cells within a line share one differentiation, one batch draw and one
    genetic background. They are not independent replicates of "is this protocol
    faithful", so the naive p-value is answering a question nobody asked: is
    *this particular differentiation* different from the reference. It almost
    always is, whether or not the protocol has a fidelity problem.

    The gap between the two columns is the pseudoreplication. Published
    organoid and iPSC fidelity comparisons overwhelmingly report the naive one.

    Parameters
    ----------
    line_scores
        Line id -> median fidelity, from :func:`score_lines`.
    per_cell_scores
        Line id -> array of per-cell fidelity scores for that line.
    study_null
        Study-level null from :func:`study_level_null`.

    Returns
    -------
    pd.DataFrame
        One row per test with n, p-value and verdict.
    """
    pooled_cells = np.concatenate([np.asarray(v).ravel() for v in per_cell_scores.values()])
    lines = np.asarray(list(line_scores.values()), dtype=float)
    study_null = np.asarray(study_null, dtype=float).ravel()

    # Naive: pretend every cell is an independent draw, compare against the
    # same reference expectation of 0.5 that a genuine primary cell satisfies.
    naive = stats.wilcoxon(pooled_cells - 0.5, alternative="less")
    honest = stats.mannwhitneyu(lines, study_null, alternative="less")

    return pd.DataFrame(
        [
            {
                "test": "naive (cells as replicates)",
                "n": len(pooled_cells),
                "statistic": float(naive.statistic),
                "p_value": float(naive.pvalue),
                "significant": bool(naive.pvalue < alpha),
                "answers": "is this differentiation different from the reference",
            },
            {
                "test": "line-level (lines as replicates)",
                "n": len(lines),
                "statistic": float(honest.statistic),
                "p_value": float(honest.pvalue),
                "significant": bool(honest.pvalue < alpha),
                "answers": "is this protocol less faithful than primary tissue",
            },
        ]
    )
