"""Ground-truth tests on synthetic data where the true gap is known.

These encode the properties the method must have, including the uncomfortable
one: a single engineered line carries a single batch draw, so its cell-level
score is close to uninformative. The tests therefore operate at the level the
method actually supports -- the line -- and assert calibration and power there.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from cellfidelity.embeddings import HVGPCA
from cellfidelity.metrics import empirical_fidelity, knn_distance, uniformity
from cellfidelity.nulls import (
    POSITIVE_CONTROL,
    leave_one_study_out,
    leave_one_study_out_fitted,
    summarise_folds,
)
from cellfidelity.offtarget import off_target_report
from cellfidelity.replication import line_level_test, score_lines, study_level_null
from cellfidelity.simulate import simulate_panel

warnings.filterwarnings("ignore", category=UserWarning)

SMALL = dict(n_studies=8, n_cells_per_study=150, n_genes=400)
MK = lambda: HVGPCA(n_components=20, n_top_genes=250)  # noqa: E731


def _embed_primary(panel, target="AT2"):
    prim = panel.source == "primary"
    emb = MK().fit(panel.counts[prim])
    return emb, emb.transform(panel.counts), prim & (panel.cell_type == target)


# --------------------------------------------------------------------------
# metric primitives
# --------------------------------------------------------------------------

def test_empirical_fidelity_is_bounded_and_monotone():
    null = np.linspace(0.0, 1.0, 101)
    scores = empirical_fidelity(np.array([0.0, 0.5, 1.0, 2.0]), null)
    assert np.all(scores > 0) and np.all(scores < 1)
    assert np.all(np.diff(scores) < 0), "larger distance must mean lower fidelity"


def test_uniformity_flags_a_shifted_distribution():
    rng = np.random.default_rng(0)
    assert uniformity(rng.uniform(size=2000)).p_value > 0.01
    assert uniformity(rng.uniform(size=2000) ** 3).p_value < 1e-6


def test_knn_distance_rejects_dimension_mismatch():
    with pytest.raises(ValueError, match="dimension mismatch"):
        knn_distance(np.zeros((5, 3)), np.zeros((5, 4)))


# --------------------------------------------------------------------------
# null calibration
# --------------------------------------------------------------------------

def test_held_out_primary_cells_score_uniform():
    """The positive control defines the noise floor; it must land on 0.5."""
    panel = simulate_panel(random_state=1, **SMALL)
    emb, X, ref_mask = _embed_primary(panel)
    folds = leave_one_study_out(
        X[ref_mask], panel.study[ref_mask], {}, metric=emb.metric, n_eval=150
    )
    median = summarise_folds(folds).set_index("group").loc[
        POSITIVE_CONTROL, "median_fidelity"
    ]
    assert 0.40 <= median <= 0.60, f"null is miscalibrated: {median:.3f}"


def test_fitting_the_embedding_once_inflates_query_fidelity():
    """Regression test for a silent bias worth keeping a test around.

    Fitting HVG+PCA on the full reference lets the held-out study contribute to
    the basis while the query does not, so the query is partially projected onto
    the reference manifold and looks closer than it is. Refitting per fold fixes
    it. Frozen pretrained embeddings never have the problem.
    """
    panel = simulate_panel(gap_scale=0.0, random_state=2, **SMALL)
    emb, X, ref_mask = _embed_primary(panel)
    eng = panel.source == "engineered"

    once = summarise_folds(
        leave_one_study_out(
            X[ref_mask], panel.study[ref_mask], {"eng": X[eng]},
            metric=emb.metric, n_eval=150,
        )
    ).set_index("group").loc["eng", "median_fidelity"]

    per_fold = summarise_folds(
        leave_one_study_out_fitted(
            panel.counts[ref_mask], panel.study[ref_mask],
            {"eng": panel.counts[eng]}, MK, n_eval=150,
        )
    ).set_index("group").loc["eng", "median_fidelity"]

    assert once > per_fold, (
        f"expected fit-once to inflate fidelity: once={once:.3f} "
        f"per_fold={per_fold:.3f}"
    )


# --------------------------------------------------------------------------
# the property the whole method rests on, tested at the level it holds
# --------------------------------------------------------------------------

def _line_experiment(seed, gap, n_lines=5):
    panel = simulate_panel(
        gap_scale=gap, n_engineered=n_lines * 120, n_lines=n_lines,
        random_state=seed, **SMALL
    )
    prim = panel.source == "primary"
    ref_mask = prim & (panel.cell_type == "AT2")
    ref_counts, ref_study = panel.counts[ref_mask], panel.study[ref_mask]
    null = study_level_null(
        ref_counts, ref_study, embedder_factory=MK,
        n_pairs=12, n_eval=120, random_state=seed,
    )
    lines = {
        str(li): panel.counts[(panel.source == "engineered") & (panel.line == li)]
        for li in np.unique(panel.line[panel.source == "engineered"])
    }
    scores = score_lines(
        ref_counts, ref_study, lines, embedder_factory=MK,
        n_repeats=5, n_eval=120, random_state=seed,
    )
    return np.array(list(scores.values())), null


def test_study_level_null_is_symmetric_about_one_half():
    """Scoring study j against a reference excluding both i and j is exchangeable
    in i and j, so the null must be centred on 0.5 *on average*.

    Not on the median: each pair contributes a near-binary value, because it
    essentially asks which of two single batch draws landed further from the
    reference. The resulting null is bimodal, which is exactly why the
    line-level comparison uses a rank test and why power is limited until the
    reference contains many studies.
    """
    panel = simulate_panel(gap_scale=0.0, n_lines=1, random_state=0, **SMALL)
    prim = panel.source == "primary"
    rm = prim & (panel.cell_type == "AT2")
    null = study_level_null(
        panel.counts[rm], panel.study[rm], embedder_factory=MK,
        n_pairs=24, n_eval=120, random_state=0,
    )
    assert 0.30 <= float(np.mean(null)) <= 0.70, (
        f"study-level null is not symmetric: mean={np.mean(null):.3f}"
    )


def test_batch_only_lines_are_usually_not_called_a_gap():
    """The central claim, at the line level.

    Lines differing from primary cells only by a batch draw must mostly pass.
    This is a calibration check, not a guarantee: with 5 lines against a
    study-level null the test is not exact, and the false-positive rate is a
    number to report rather than to assume.
    """
    flagged = sum(
        line_level_test(*_line_experiment(seed, gap=0.0)).passed for seed in range(5)
    )
    assert flagged <= 1, f"{flagged}/5 batch-only experiments called a gap"


def test_large_gap_is_detected_in_every_replicate():
    for seed in range(3):
        lines, null = _line_experiment(seed, gap=2.0)
        verdict = line_level_test(lines, null)
        assert verdict.passed, verdict.report()


def test_line_scores_decrease_with_true_gap():
    medians = [np.median(_line_experiment(0, gap)[0]) for gap in (0.0, 1.0, 2.0)]
    assert medians[0] > medians[1] > medians[2], medians


def test_single_line_is_rejected_as_uninterpretable():
    """n=1 must not silently produce a confident answer."""
    lines, null = _line_experiment(seed=0, gap=0.0, n_lines=1)
    verdict = line_level_test(lines, null)
    assert not verdict.checks["enough independent lines"][0]
    assert not verdict.passed


# --------------------------------------------------------------------------
# off-target
# --------------------------------------------------------------------------

def test_contamination_is_caught():
    panel = simulate_panel(gap_scale=0.4, contamination=0.25, random_state=5, **SMALL)
    emb, X, ref_mask = _embed_primary(panel)
    prim = panel.source == "primary"
    study = panel.study[ref_mask]
    held = np.unique(study)[0]
    d_null = knn_distance(
        X[ref_mask][study == held], X[ref_mask][study != held], metric=emb.metric
    )
    report = off_target_report(
        X[panel.source == "engineered"], X[prim], panel.cell_type[prim],
        target_label="AT2", d_null=d_null, metric=emb.metric,
    )
    assert 0.15 <= report.frac_off_target + report.frac_ood <= 0.45, str(report)


def test_clean_population_has_few_flagged_cells():
    panel = simulate_panel(gap_scale=0.0, contamination=0.0, random_state=6, **SMALL)
    emb, X, ref_mask = _embed_primary(panel)
    prim = panel.source == "primary"
    report = off_target_report(
        X[panel.source == "engineered"], X[prim], panel.cell_type[prim],
        target_label="AT2", metric=emb.metric,
    )
    assert report.frac_on_target >= 0.90, str(report)


# --------------------------------------------------------------------------
# the headline claim
# --------------------------------------------------------------------------

def test_naive_cell_level_test_manufactures_significance():
    """The repository's central claim, as a regression test.

    With no true biological gap, the cell-level test must declare overwhelming
    significance while the line-level test correctly finds nothing. If this ever
    stops being true, the README's headline is wrong and needs rewriting.
    """
    from cellfidelity.replication import naive_vs_line_level

    panel = simulate_panel(
        gap_scale=0.0, n_lines=5, n_engineered=5 * 200, random_state=0, **SMALL
    )
    prim = panel.source == "primary"
    rm = prim & (panel.cell_type == "AT2")
    ref_counts, ref_study = panel.counts[rm], panel.study[rm]

    null = study_level_null(
        ref_counts, ref_study, embedder_factory=MK, n_pairs=12,
        n_eval=120, random_state=0,
    )
    line_counts = {
        str(li): panel.counts[(panel.source == "engineered") & (panel.line == li)]
        for li in np.unique(panel.line[panel.source == "engineered"])
    }
    medians = score_lines(
        ref_counts, ref_study, line_counts, embedder_factory=MK,
        n_repeats=4, n_eval=120, random_state=0,
    )

    held = np.unique(ref_study)[0]
    keep = ref_study != held
    emb = MK().fit(ref_counts[keep])
    X_ref = emb.transform(ref_counts[keep])
    d_null = knn_distance(emb.transform(ref_counts[~keep]), X_ref, metric=emb.metric)
    per_cell = {
        name: empirical_fidelity(
            knn_distance(emb.transform(c), X_ref, metric=emb.metric), d_null
        )
        for name, c in line_counts.items()
    }

    table = naive_vs_line_level(medians, per_cell, null).set_index("test")
    naive_p = table.loc["naive (cells as replicates)", "p_value"]
    line_p = table.loc["line-level (lines as replicates)", "p_value"]

    assert naive_p < 1e-20, f"naive test should be wildly significant, got {naive_p:.3g}"
    assert line_p > 0.05, f"line-level test should find nothing, got {line_p:.3g}"
