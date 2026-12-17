"""The discrete call and the continuous coordinate must not contradict.

A per-fold OOD call is a threshold on ``null_percentile``.  If the per-cell
summary of that column is a mean while the per-cell call is a mode, the two
can disagree, and the cell is reported OOD *and* inside the gate at the same
time.  Measured on results/merged_donor_auto before the fix: all 1,556 OOD
cells and 74 others, 8.3% of the run.
"""
import numpy as np
import pandas as pd
import pytest

from cellfidelity.composition import _consensus_cells

OOD_Q = 0.99


def _folds(rows):
    """rows: (population, cell_index, [per-fold null_percentile, ...])"""
    rec = []
    for pop, idx, pcts in rows:
        for f, p in enumerate(pcts):
            rec.append({
                "population": pop, "cell_index": idx, "fold": f,
                "null_percentile": p,
                "call": "ood" if p > OOD_Q else "on_target",
                "target_vote": 0.8, "knn_distance": 1.0,
                "majority_label": "AT2",
            })
    return pd.DataFrame(rec)


def test_median_keeps_percentile_and_call_consistent():
    # OOD in 5 of 8 folds.  mean = 0.666 (under the line), median = 0.995.
    pcts = [0.995, 0.995, 0.995, 0.995, 0.995, 0.10, 0.10, 0.10]
    assert np.mean(pcts) < OOD_Q < np.median(pcts)   # the trap, stated
    out = _consensus_cells(_folds([("eng", 0, pcts)]))
    row = out.iloc[0]
    assert row["consensus"] == "ood"
    assert row["null_percentile"] > OOD_Q, (
        "a cell called OOD must not also sit inside the gate")


def test_plurality_ood_is_demoted_not_promoted():
    # OOD in exactly 4 of 8 -- a plurality against two other calls, but not a
    # majority, so it is not an OOD cell.
    rec = []
    for f in range(8):
        if f < 4:
            p, call = 0.995, "ood"
        elif f < 6:
            p, call = 0.10, "on_target"
        else:
            p, call = 0.10, "off_target"
        rec.append({"population": "eng", "cell_index": 0, "fold": f,
                    "null_percentile": p, "call": call, "target_vote": 0.5,
                    "knn_distance": 1.0, "majority_label": "basal"})
    out = _consensus_cells(pd.DataFrame(rec))
    row = out.iloc[0]
    assert row["frac_ood"] == pytest.approx(0.5)
    assert row["consensus"] != "ood", "0.5 is not a strict majority"
    assert row["consensus"] == "on_target"
    assert row["consensus_frac"] == pytest.approx(0.25)


@pytest.mark.parametrize("n_ood", range(9))
def test_invariant_holds_for_every_split(n_ood):
    """consensus == 'ood'  <=>  null_percentile > the OOD quantile."""
    pcts = [0.995] * n_ood + [0.10] * (8 - n_ood)
    out = _consensus_cells(_folds([("eng", 0, pcts)]))
    row = out.iloc[0]
    assert (row["consensus"] == "ood") == (row["null_percentile"] > OOD_Q), (
        f"{n_ood}/8 folds OOD: consensus={row['consensus']!r} but "
        f"null_percentile={row['null_percentile']}")


def test_stable_cells_are_unaffected():
    # 8 of 8 agree -- nothing to reconcile, and the old code was right here.
    out = _consensus_cells(_folds([("ctrl", 0, [0.10] * 8),
                                   ("ctrl", 1, [0.995] * 8)]))
    assert list(out["consensus"]) == ["on_target", "ood"]
    assert out["consensus_frac"].eq(1.0).all()
