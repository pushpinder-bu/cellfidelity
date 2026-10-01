"""Headline result: cell-level fidelity tests manufacture significance.

Synthetic data where the engineered lines have NO biological gap -- they differ
from primary cells only by a batch draw, exactly as a real differentiation does.
A correct test should find nothing. The naive cell-level test finds overwhelming
significance anyway, because it treats the thousands of cells within a line as
independent replicates of a question that is answered at the line level.

    python analysis/01_pseudoreplication.py
"""

from __future__ import annotations

import warnings

import numpy as np

from cellfidelity.embeddings import HVGPCA
from cellfidelity.metrics import empirical_fidelity, knn_distance
from cellfidelity.replication import (
    line_level_test,
    naive_vs_line_level,
    score_lines,
    study_level_null,
)
from cellfidelity.simulate import simulate_panel

warnings.filterwarnings("ignore", category=UserWarning)

MK = lambda: HVGPCA(n_components=20, n_top_genes=250)  # noqa: E731


def run(gap_scale: float, n_lines: int = 5, seed: int = 0):
    panel = simulate_panel(
        gap_scale=gap_scale, n_lines=n_lines, n_engineered=n_lines * 400,
        n_studies=8, n_cells_per_study=150, n_genes=400, random_state=seed,
    )
    prim = panel.source == "primary"
    ref_mask = prim & (panel.cell_type == "AT2")
    ref_counts, ref_study = panel.counts[ref_mask], panel.study[ref_mask]

    null = study_level_null(
        ref_counts, ref_study, embedder_factory=MK, n_pairs=16,
        n_eval=120, random_state=seed,
    )

    line_ids = np.unique(panel.line[panel.source == "engineered"])
    line_counts = {
        str(li): panel.counts[(panel.source == "engineered") & (panel.line == li)]
        for li in line_ids
    }
    medians = score_lines(
        ref_counts, ref_study, line_counts, embedder_factory=MK,
        n_repeats=5, n_eval=120, random_state=seed,
    )

    # Per-cell scores, scored against one fold, as a naive analysis would do.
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

    print(f"\n{'=' * 78}")
    print(f"TRUE GAP = {gap_scale} x batch effect   ({n_lines} lines, "
          f"{sum(len(v) for v in per_cell.values())} engineered cells)")
    print("=" * 78)
    print("  per-line fidelity: " + ", ".join(f"{k}={v:.3f}" for k, v in medians.items()))
    print(f"  study-level null:  mean {np.mean(null):.3f} over {len(null)} study pairs\n")
    table = naive_vs_line_level(medians, per_cell, null)
    print(table.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print()
    print(line_level_test(np.array(list(medians.values())), null).report())


if __name__ == "__main__":
    run(gap_scale=0.0)   # no real gap: only the naive test should fire
    run(gap_scale=2.0)   # real gap: both should fire
