"""The frozen-embedding path: row-order safety, and scoring without a fit.

The dangerous failure here is silent. A .npy and a cell list that disagree on
row order produce a fidelity score that is confidently, completely wrong and
looks entirely normal. Every test below exists to make that loud.
"""

import numpy as np
import pandas as pd
import pytest

from cellfidelity.composition import ANCHOR, composition_diagnostics
from cellfidelity.embeddings import Precomputed
from cellfidelity.replication import distance_diagnostics


def _write(tmp_path, X, ids):
    npy, idf = tmp_path / "emb.npy", tmp_path / "emb_ids.txt"
    np.save(npy, X)
    idf.write_text("\n".join(ids) + "\n")
    return npy, idf


def test_lookup_is_keyed_by_id_not_by_row_order(tmp_path):
    """Shuffling the file's rows must not change what a cell id returns."""
    rng = np.random.default_rng(0)
    ids = [f"c{i}" for i in range(50)]
    X = rng.normal(size=(50, 8))

    npy, idf = _write(tmp_path, X, ids)
    straight = Precomputed("m", npy, idf).lookup(ids)
    assert np.allclose(straight, X)

    # same data, rows permuted, id file permuted the same way
    perm = rng.permutation(50)
    sub = tmp_path / "permuted"
    sub.mkdir()
    npy2, idf2 = _write(sub, X[perm], [ids[i] for i in perm])
    shuffled = Precomputed("m", npy2, idf2).lookup(ids)
    assert np.allclose(shuffled, X), "lookup must follow ids, not row position"


def test_length_mismatch_refuses_to_guess(tmp_path):
    rng = np.random.default_rng(1)
    X = rng.normal(size=(10, 4))
    npy, idf = _write(tmp_path, X, [f"c{i}" for i in range(9)])
    with pytest.raises(ValueError, match="Refusing to guess"):
        Precomputed("m", npy, idf).lookup(["c0"])


def test_missing_id_raises_rather_than_dropping(tmp_path):
    rng = np.random.default_rng(2)
    ids = [f"c{i}" for i in range(10)]
    npy, idf = _write(tmp_path, rng.normal(size=(10, 4)), ids)
    with pytest.raises(KeyError, match="absent"):
        Precomputed("m", npy, idf).lookup(ids + ["nope"])


def _toy_embedding(rng, n_per=160, dim=8):
    centres = {"AT2": np.zeros(dim), "AT1": np.r_[12.0, np.zeros(dim - 1)],
               "Basal": np.r_[0.0, 12.0, np.zeros(dim - 2)]}
    X, study, label = [], [], []
    for s in range(5):
        shift = rng.normal(scale=0.3, size=dim)
        for t, c in centres.items():
            X.append(rng.normal(size=(n_per, dim)) + c + shift)
            study += [f"s{s}"] * n_per
            label += [t] * n_per
    return np.vstack(X), np.array(study), np.array(label)


def test_both_diagnostics_run_on_precomputed_embeddings():
    """With embedder_factory=None nothing is fit, and the anchor still passes.

    This is the whole point of the frozen path: the same leave-two-studies-out
    fold structure, with no basis learned on the reference. If the anchor stops
    behaving, the frozen path is wired wrong, not the model.
    """
    rng = np.random.default_rng(3)
    X, study, label = _toy_embedding(rng)
    dim = X.shape[1]
    lines = {"near": rng.normal(size=(300, dim)),
             "far": rng.normal(size=(300, dim)) + np.r_[0, 0, 3.0, np.zeros(dim - 3)]}

    dyn = distance_diagnostics(X[label == "AT2"], study[label == "AT2"], lines,
                               embedder_factory=None, metric="euclidean",
                               n_repeats=4, n_eval=200)
    r = dyn.set_index("population")
    assert abs(r.loc[ANCHOR, "n_spreads"]) < 1.0
    assert r.loc["far", "n_spreads"] > r.loc["near", "n_spreads"]

    comp = composition_diagnostics(X, study, label, "AT2", lines,
                                   embedder_factory=None, metric="euclidean",
                                   n_repeats=4, n_eval=200,
                                   min_target_per_study=50)
    c = comp.set_index("population")
    assert c.loc[ANCHOR, "frac_on_target"] > 0.8
    assert c.loc["near", "frac_on_target"] > c.loc["far", "frac_on_target"]
