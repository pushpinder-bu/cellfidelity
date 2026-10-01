"""End-to-end demonstration on synthetic data with a known answer.

    python -m cellfidelity.demo

Runs three scenarios through the full pipeline. The first is the one that
matters: an engineered population that differs from primary cells only by a
batch effect must *not* be flagged as having a fidelity gap.
"""

from __future__ import annotations

import numpy as np

from cellfidelity.embeddings import HVGPCA
from cellfidelity.nulls import leave_one_study_out, summarise_folds
from cellfidelity.offtarget import off_target_report
from cellfidelity.simulate import simulate_panel
from cellfidelity.validation import v1_kill_switch


def _prepare(panel, target="AT2"):
    """Fit the embedder on primary cells only, then project everything."""
    primary = panel.source == "primary"
    embedder = HVGPCA(n_components=30, n_top_genes=400).fit(panel.counts[primary])
    X = embedder.transform(panel.counts)
    ref_mask = primary & (panel.cell_type == target)
    return embedder, X, ref_mask


def scenario(title: str, *, gap_scale: float, contamination: float = 0.0) -> None:
    print("=" * 72)
    print(f"{title}   (true gap_scale={gap_scale}, contamination={contamination:.0%})")
    print("=" * 72)

    panel = simulate_panel(
        gap_scale=gap_scale, contamination=contamination, random_state=7
    )
    embedder, X, ref_mask = _prepare(panel)

    verdict = v1_kill_switch(
        reference_X=X[ref_mask],
        reference_study=panel.study[ref_mask],
        query_X=X[panel.source == "engineered"],
        negative_X=X[(panel.source == "primary") & (panel.cell_type == "basal")],
        query_name="engineered_AT2",
        negative_name="primary_basal",
        metric=embedder.metric,
        n_eval=300,
    )
    print(verdict.report())
    print()
    print(verdict.table.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    if contamination > 0:
        primary = panel.source == "primary"
        folds = leave_one_study_out(
            X[ref_mask], panel.study[ref_mask], {}, metric=embedder.metric
        )
        # Reuse one fold's null distances as the OOD threshold source.
        from cellfidelity.metrics import knn_distance

        held = folds[0].held_out_study
        ref_sub = X[ref_mask][panel.study[ref_mask] != held]
        null_cells = X[ref_mask][panel.study[ref_mask] == held]
        d_null = knn_distance(null_cells, ref_sub, metric=embedder.metric)

        report = off_target_report(
            X_query=X[panel.source == "engineered"],
            X_reference=X[primary],
            reference_labels=panel.cell_type[primary],
            target_label="AT2",
            d_null=d_null,
            metric=embedder.metric,
        )
        print()
        print("off-target report:", report)
    print()


def main() -> None:
    np.set_printoptions(precision=3, suppress=True)
    scenario(
        "1. Batch difference only - the metric must NOT cry wolf",
        gap_scale=0.0,
    )
    scenario(
        "2. Real fidelity gap on top of batch - must be detected",
        gap_scale=1.6,
    )
    scenario(
        "3. Off-target contamination - must be caught as OOD",
        gap_scale=0.4,
        contamination=0.2,
    )


if __name__ == "__main__":
    main()
