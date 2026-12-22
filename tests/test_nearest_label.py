"""The two pieces of analysis/nearest_label.py that decide what its table means."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

_p = Path(__file__).resolve().parents[1] / "analysis" / "nearest_label.py"
_spec = importlib.util.spec_from_file_location("nearest_label", _p)
nl = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nl)


def test_reference_sample_respects_both_caps_and_is_reproducible():
    label = np.array(["big"] * 5000 + ["small"] * 120 + ["tiny"] * 20)
    donor = np.array((["a"] * 3000 + ["b"] * 1500 + ["c"] * 500) + ["a"] * 100 + ["b"] * 20 + ["a"] * 20)
    obs = pd.DataFrame(index=np.arange(len(label)))
    rows = nl.sample_reference(obs, label, donor, per_donor=200, per_label=450, min_cells=80, seed=0)
    got = pd.Series(label[rows]).value_counts().to_dict()
    assert got == {"big": 450, "small": 120}                      # capped; kept whole; dropped
    assert pd.crosstab(label[rows], donor[rows]).loc["big"].max() <= 200
    again = nl.sample_reference(obs, label, donor, per_donor=200, per_label=450, min_cells=80, seed=0)
    assert np.array_equal(rows, again)


def test_a_label_draw_does_not_depend_on_the_other_labels():
    label = np.array(["x"] * 900 + ["y"] * 900)
    donor = np.array(["a"] * 1800)
    obs = pd.DataFrame(index=np.arange(1800))
    both = nl.sample_reference(obs, label, donor, 200, 600, 10, 0)
    only_x = nl.sample_reference(obs, label[:900], donor[:900], 200, 600, 10, 0)
    assert np.array_equal(both[label[both] == "x"], only_x)


def test_vote_shares_and_distance():
    ref = np.array([[0.0, 0.0]] * 6 + [[10.0, 10.0]] * 6)
    lab = np.array(["near"] * 6 + ["far"] * 6)
    V, d = nl.vote(ref, lab, ["far", "near"], np.array([[0.1, 0.0], [9.9, 10.0], [5.0, 5.0]]), k=6)
    assert V.sum(axis=1).tolist() == [1.0, 1.0, 1.0]
    assert V[0].tolist() == [0.0, 1.0] and V[1].tolist() == [1.0, 0.0]
    assert d[2] > 10 * d[0]           # the midpoint cell is labelled too, but from far away
