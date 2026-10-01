"""Ground-truth tests. These run in seconds on CPU and gate every change."""

from __future__ import annotations

import numpy as np
import pytest

from cellfidelity.embeddings import HVGPCA
from cellfidelity.metrics import empirical_fidelity, knn_distance, uniformity
from cellfidelity.nulls import POSITIVE_CONTROL, leave_one_study_out, summarise_folds
from cellfidelity.offtarget import off_target_report
from cellfidelity.simulate import simulate_panel
from cellfidelity.validation import v1_kill_switch, v5_depth_robustness


def _embed(panel, target="AT2", n_components=30):
    primary = panel.source == "primary"
    emb = HVGPCA(n_components=n_components, n_top_genes=400).fit(panel.counts[primary])
    X = emb.transform(panel.counts)
    return emb, X, primary & (panel.cell_type == target)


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
# the property the whole method rests on
# --------------------------------------------------------------------------

def test_held_out_primary_cells_score_uniform():
    """The positive control defines the noise floor; it must land on 0.5."""
    panel = simulate_panel(random_state=1)
    emb, X, ref_mask = _embed(panel)
    folds = leave_one_study_out(
        X[ref_mask], panel.study[ref_mask], {}, metric=emb.metric, n_eval=300
    )
    median = summarise_folds(folds).set_index("group").loc[
        POSITIVE_CONTROL, "median_fidelity"
    ]
    assert 0.40 <= median <= 0.60, f"null is miscalibrated: {median:.3f}"


def test_batch_only_difference_is_not_called_a_gap():
    """The central claim. An engineered population whose only difference from
    primary cells is a batch shift drawn like any other study's must score as
    indistinguishable. If this fails, the metric is a batch-effect detector."""
    panel = simulate_panel(gap_scale=0.0, random_state=2)
    emb, X, ref_mask = _embed(panel)
    verdict = v1_kill_switch(
        X[ref_mask],
        panel.study[ref_mask],
        query_X=X[panel.source == "engineered"],
        negative_X=X[(panel.source == "primary") & (panel.cell_type == "basal")],
        metric=emb.metric,
        n_eval=300,
    )
    assert verdict.checks["null is calibrated"][0]
    assert verdict.checks["metric has power"][0]
    assert not verdict.checks["gap detected above batch floor"][0], (
        "cried wolf on a pure batch effect:\n" + verdict.report()
    )


def test_real_gap_is_detected():
    panel = simulate_panel(gap_scale=1.6, random_state=3)
    emb, X, ref_mask = _embed(panel)
    verdict = v1_kill_switch(
        X[ref_mask],
        panel.study[ref_mask],
        query_X=X[panel.source == "engineered"],
        negative_X=X[(panel.source == "primary") & (panel.cell_type == "basal")],
        metric=emb.metric,
        n_eval=300,
    )
    assert verdict.passed, verdict.report()


def test_gap_score_is_monotone_in_true_gap():
    """Bigger simulated gap must mean lower fidelity, not merely 'different'."""
    medians = []
    for gap in (0.0, 0.8, 1.6, 2.4):
        panel = simulate_panel(gap_scale=gap, random_state=4)
        emb, X, ref_mask = _embed(panel)
        folds = leave_one_study_out(
            X[ref_mask],
            panel.study[ref_mask],
            {"engineered": X[panel.source == "engineered"]},
            metric=emb.metric,
            n_eval=300,
        )
        medians.append(
            summarise_folds(folds).set_index("group").loc["engineered", "median_fidelity"]
        )
    assert all(a >= b - 0.02 for a, b in zip(medians, medians[1:])), medians


# --------------------------------------------------------------------------
# off-target and depth
# --------------------------------------------------------------------------

def test_contamination_is_caught():
    panel = simulate_panel(gap_scale=0.4, contamination=0.25, random_state=5)
    emb, X, ref_mask = _embed(panel)
    primary = panel.source == "primary"
    study = panel.study[ref_mask]
    held = np.unique(study)[0]
    d_null = knn_distance(
        X[ref_mask][study == held], X[ref_mask][study != held], metric=emb.metric
    )
    report = off_target_report(
        X[panel.source == "engineered"],
        X[primary],
        panel.cell_type[primary],
        target_label="AT2",
        d_null=d_null,
        metric=emb.metric,
    )
    flagged = report.frac_off_target + report.frac_ood
    assert 0.15 <= flagged <= 0.45, str(report)


def test_clean_population_has_few_flagged_cells():
    panel = simulate_panel(gap_scale=0.0, contamination=0.0, random_state=6)
    emb, X, ref_mask = _embed(panel)
    primary = panel.source == "primary"
    report = off_target_report(
        X[panel.source == "engineered"],
        X[primary],
        panel.cell_type[primary],
        target_label="AT2",
        metric=emb.metric,
    )
    assert report.frac_on_target >= 0.90, str(report)


@pytest.mark.slow
def test_depth_robustness_runs_and_reports():
    panel = simulate_panel(n_studies=4, n_cells_per_study=150, random_state=8)
    primary = panel.source == "primary"
    ref_mask = primary & (panel.cell_type == "AT2")
    verdict = v5_depth_robustness(
        panel.counts[ref_mask],
        panel.study[ref_mask],
        panel.counts[panel.source == "engineered"],
        HVGPCA(n_components=20, n_top_genes=300),
        fractions=(1.0, 0.5, 0.2),
        n_eval=150,
    )
    assert verdict.table is not None and len(verdict.table) == 3
