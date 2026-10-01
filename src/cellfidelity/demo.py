"""End-to-end demonstration on synthetic data with a known answer.

    python -m cellfidelity.demo

Three scenarios. The first is the one that matters: engineered lines differing
from primary cells only by a batch effect must NOT be called a fidelity gap.
"""

from __future__ import annotations

import warnings

import numpy as np

from cellfidelity.embeddings import HVGPCA
from cellfidelity.metrics import empirical_fidelity, knn_distance
from cellfidelity.offtarget import off_target_report
from cellfidelity.replication import line_level_test, score_lines, study_level_null
from cellfidelity.simulate import simulate_panel

warnings.filterwarnings("ignore", category=UserWarning)

PANEL = dict(n_studies=8, n_cells_per_study=150, n_genes=400)
MK = lambda: HVGPCA(n_components=20, n_top_genes=250)  # noqa: E731


def scenario(title: str, *, gap_scale: float, contamination: float = 0.0, n_lines: int = 5):
    print("=" * 74)
    print(f"{title}")
    print(f"  true gap = {gap_scale} x batch effect, contamination = {contamination:.0%}, "
          f"{n_lines} independent lines")
    print("=" * 74)

    panel = simulate_panel(
        gap_scale=gap_scale, contamination=contamination,
        n_lines=n_lines, n_engineered=n_lines * 120, random_state=7, **PANEL
    )
    prim = panel.source == "primary"
    ref_mask = prim & (panel.cell_type == "AT2")
    ref_counts, ref_study = panel.counts[ref_mask], panel.study[ref_mask]

    null = study_level_null(
        ref_counts, ref_study, embedder_factory=MK, n_pairs=16, n_eval=120
    )
    lines = {
        str(li): panel.counts[(panel.source == "engineered") & (panel.line == li)]
        for li in np.unique(panel.line[panel.source == "engineered"])
    }
    scores = score_lines(
        ref_counts, ref_study, lines, embedder_factory=MK, n_repeats=5, n_eval=120
    )

    print("  per-line fidelity: " + ", ".join(f"{k}={v:.3f}" for k, v in scores.items()))
    print(f"  primary study-level null: mean {np.mean(null):.3f}, "
          f"n={len(null)} study pairs")
    print()
    print(line_level_test(np.array(list(scores.values())), null).report())

    if contamination > 0:
        emb = MK().fit(ref_counts)
        X_ref_all = emb.transform(panel.counts[prim])
        held = np.unique(ref_study)[0]
        d_null = knn_distance(
            emb.transform(ref_counts[ref_study == held]),
            emb.transform(ref_counts[ref_study != held]),
            metric=emb.metric,
        )
        report = off_target_report(
            emb.transform(panel.counts[panel.source == "engineered"]),
            X_ref_all, panel.cell_type[prim], target_label="AT2",
            d_null=d_null, metric=emb.metric,
        )
        print(f"\n  off-target: {report}")
    print()


def main() -> None:
    scenario("1. Batch difference only -- the metric must NOT cry wolf", gap_scale=0.0)
    scenario("2. Gap as large as a typical batch effect -- the hard case", gap_scale=1.0)
    scenario("3. Large gap plus off-target contamination", gap_scale=2.0, contamination=0.2)


if __name__ == "__main__":
    main()
