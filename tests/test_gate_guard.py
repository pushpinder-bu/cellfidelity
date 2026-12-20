"""Code checks for the gate guard in analysis/09_identity_map.py.

The guard decides whether `pct_in_gate` may be quoted as a headline. It exists
because of two measured failures: the iCD4 blood run, where a control that
recovered only 81% of its own label produced a gate that read 97-98% for every
population including ones that were 99.6% out-of-distribution; and the iLM/IPF
run, where the calibrated readout moved 80 points across reference
compositions while the control sat at 82.7-93.5%.

These test the rule, not the biology. The real runs are checked separately in
test_gate_guard_on_real_summaries.
"""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))

import importlib.util

_spec = importlib.util.spec_from_file_location(
    "identity_map",
    Path(__file__).resolve().parents[1] / "analysis" / "09_identity_map.py")
identity_map = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(identity_map)

ANCHOR = identity_map.ANCHOR
gate_verdict = identity_map.gate_verdict


def frame(rows):
    return pd.DataFrame(rows)


def row(pop, in_gate, on_target, ood=1.0):
    return {"population": pop, "pct_in_gate": in_gate,
            "pct_on_target": on_target, "pct_ood": ood}


def test_tight_control_and_sane_populations_pass():
    s = frame([row(ANCHOR, 95.0, 96.1), row("iAT1_D3", 31.0, 40.0, ood=5.0)])
    v = gate_verdict(s)
    assert v.status == "ok"
    assert bool(v) is True


def test_loose_control_is_refused():
    """The iCD4 case: control recovers 81% of its own label."""
    s = frame([row(ANCHOR, 94.9, 81.0, ood=3.7)])
    v = gate_verdict(s)
    assert v.status == "refuse"
    assert bool(v) is False
    assert any("81.0" in r for r in v.reasons)


def test_in_gate_and_ood_at_once_is_refused_even_with_a_tight_control():
    """The coherence check is independent of the control threshold.

    A population cannot be both indistinguishable from held-out primary and
    further from the reference than almost every primary cell.
    """
    s = frame([row(ANCHOR, 95.0, 96.1),
               row("iCD4_Day71", 97.6, 0.3, ood=99.6)])
    v = gate_verdict(s)
    assert v.status == "refuse"
    assert v.incoherent == ["iCD4_Day71"]


def test_borderline_control_gets_a_caveat_not_a_refusal():
    s = frame([row(ANCHOR, 95.0, 87.0), row("iLM", 20.0, 25.0, ood=10.0)])
    v = gate_verdict(s)
    assert v.status == "caveat"
    assert bool(v) is True


def test_missing_control_row_is_refused():
    s = frame([row("iLM", 20.0, 25.0)])
    assert gate_verdict(s).status == "refuse"


def test_thresholds_are_overridable_and_the_default_is_not_mutated():
    s = frame([row(ANCHOR, 95.0, 87.0)])
    assert gate_verdict(s).status == "caveat"
    assert gate_verdict(s, thresholds={"control_on_target_caveat": 80.0}).status == "ok"
    assert identity_map.GATE_THRESHOLDS["control_on_target_caveat"] == 90.0


def test_missing_ood_column_does_not_crash_and_is_disclosed():
    s = pd.DataFrame([{"population": ANCHOR, "pct_in_gate": 95.0,
                       "pct_on_target": 96.1}])
    v = gate_verdict(s)
    assert v.status == "ok"
    assert any("pct_ood" in r for r in v.reasons)


@pytest.mark.parametrize("on_target,expected",
                         [(84.9, "refuse"), (85.1, "caveat"),
                          (89.9, "caveat"), (90.1, "ok")])
def test_threshold_boundaries(on_target, expected):
    s = frame([row(ANCHOR, 95.0, on_target)])
    assert gate_verdict(s).status == expected
