"""Can a crossed line x cell-type design separate batch from fidelity gap?

Five lines, each differentiated to five target cell types. Every line carries
one shared batch draw. Two of the five types have a real fidelity gap; three are
made faithfully. A correct analysis recovers exactly that.

    python analysis/02_crossed_design.py
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

from cellfidelity.design import crossed_fidelity_model
from cellfidelity.embeddings import HVGPCA
from cellfidelity.replication import score_lines, study_level_null
from cellfidelity.simulate import simulate_crossed_panel

warnings.filterwarnings("ignore", category=UserWarning)

MK = lambda: HVGPCA(n_components=20, n_top_genes=250)  # noqa: E731

TRUE_GAPS = {
    "AT2": 0.0,      # faithfully made
    "AT1": 2.0,      # real gap
    "basal": 0.0,    # faithfully made
    "endo": 1.5,     # real gap
    "mac": 0.0,      # faithfully made
}


def main() -> None:
    panel = simulate_crossed_panel(type_gaps=TRUE_GAPS, n_lines=5, random_state=0)
    prim = panel.source == "primary"
    eng = panel.source == "engineered"

    rows = []
    for t in TRUE_GAPS:
        ref = prim & (panel.cell_type == t)
        ref_counts, ref_study = panel.counts[ref], panel.study[ref]
        lines = {
            str(li): panel.counts[eng & (panel.cell_type == t) & (panel.line == li)]
            for li in np.unique(panel.line[eng])
        }
        scored = score_lines(
            ref_counts, ref_study, lines, embedder_factory=MK,
            n_repeats=4, n_eval=120, random_state=0,
        )
        for line, val in scored.items():
            rows.append({"line": line, "cell_type": t, "fidelity": val})

    scores = pd.DataFrame(rows)
    print("calibrated fidelity, line x cell type")
    print(scores.pivot_table(index="line", columns="cell_type", values="fidelity")
          .to_string(float_format=lambda v: f"{v:.3f}"))
    print()

    result = crossed_fidelity_model(scores)
    print(result.report())
    print()
    print("truth:", {k: v for k, v in TRUE_GAPS.items()})
    detected = set(result.type_effects.index[result.type_effects["gap_supported"]])
    expected = {k for k, v in TRUE_GAPS.items() if v > 0}
    print(f"detected gaps: {sorted(detected)}   expected: {sorted(expected)}")
    print("RECOVERED CORRECTLY" if detected == expected else "MISMATCH")




def power_curve() -> None:
    """How many lines are needed to detect a gap of each size?"""
    from cellfidelity.design import crossed_fidelity_model

    print("\n" + "=" * 70)
    print("POWER: lines needed to detect each gap")
    print("=" * 70)
    for n_lines in (5, 8, 12):
        panel = simulate_crossed_panel(
            type_gaps=TRUE_GAPS, n_lines=n_lines, random_state=1
        )
        prim = panel.source == "primary"; eng = panel.source == "engineered"
        rows = []
        for t in TRUE_GAPS:
            ref = prim & (panel.cell_type == t)
            lines = {
                str(li): panel.counts[eng & (panel.cell_type == t) & (panel.line == li)]
                for li in np.unique(panel.line[eng])
            }
            scored = score_lines(
                panel.counts[ref], panel.study[ref], lines, embedder_factory=MK,
                n_repeats=3, n_eval=100, random_state=1,
            )
            rows += [{"line": k, "cell_type": t, "fidelity": v} for k, v in scored.items()]
        res = crossed_fidelity_model(pd.DataFrame(rows))
        det = set(res.type_effects.index[res.type_effects["gap_supported"]])
        exp = {k for k, v in TRUE_GAPS.items() if v > 0}
        print(f"  {n_lines:>2} lines: se={res.type_effects['se'].iloc[0]:.3f}  "
              f"ICC_line={res.icc_line:.2f}  detected={sorted(det)}  "
              f"{'OK' if det == exp else 'missing ' + str(sorted(exp - det))}")


if __name__ == "__main__":
    main()
    power_curve()
