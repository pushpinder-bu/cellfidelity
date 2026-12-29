"""All-pairs folds: the answer must not depend on which studies were drawn.

Seed replicates (28 Dec 2026) showed that eight random (null study, control
study) pairs out of 42 were the main source of run-to-run spread, and that the
share of cells with no match is set almost entirely by which study supplies
the null. ``fold_scheme="all_pairs"`` uses every ordered pair once.
"""

import itertools

import numpy as np
import pytest

from cellfidelity.composition import ANCHOR, composition_diagnostics


def _reference(rng, n_per=120, dim=8, n_studies=5):
    centres = {"AT2": np.zeros(dim), "AT1": np.r_[12.0, np.zeros(dim - 1)],
               "Basal": np.r_[0.0, 12.0, np.zeros(dim - 2)]}
    X, study, label = [], [], []
    for s in range(n_studies):
        shift = rng.normal(scale=0.3, size=dim)
        width = 1.0 + 0.4 * s                      # studies differ in spread
        for t, c in centres.items():
            X.append(rng.normal(scale=width, size=(n_per, dim)) + c + shift)
            study += [f"s{s}"] * n_per
            label += [t] * n_per
    return np.vstack(X), np.array(study), np.array(label)


def _run(X, study, label, q, **kw):
    return composition_diagnostics(X, study, label, "AT2", {"q": q}, metric="euclidean",
                                   return_folds=True, **kw)


def test_every_ordered_pair_is_used_exactly_once():
    rng = np.random.default_rng(1)
    X, study, label = _reference(rng)
    q = rng.normal(size=(90, X.shape[1])) + 1.5
    summary, folds = _run(X, study, label, q, fold_scheme="all_pairs", n_eval=200, n_null=200)
    got = set(zip(folds.null_study, folds.control_study))
    want = {(a, b) for a, b in itertools.permutations([f"s{i}" for i in range(5)], 2)}
    assert got == want                              # 5 studies -> 20 ordered pairs
    assert folds.groupby("population").fold.nunique().eq(20).all()
    assert summary.n_folds.eq(20).all() and summary.fold_scheme.eq("all_pairs").all()
    assert {"mean_target_vote_sd", "frac_on_target_sd", "frac_ood_sd"} <= set(summary.columns)


def test_all_pairs_does_not_depend_on_the_seed_or_on_n_repeats():
    """Populations here are smaller than n_eval and n_null, so nothing is
    subsampled and the seed has nothing left to move."""
    rng = np.random.default_rng(2)
    X, study, label = _reference(rng)
    q = rng.normal(size=(90, X.shape[1])) + 1.5
    kw = dict(fold_scheme="all_pairs", n_eval=200, n_null=200)
    a, _ = _run(X, study, label, q, random_state=0, n_repeats=8, **kw)
    b, _ = _run(X, study, label, q, random_state=7, n_repeats=3, **kw)
    cols = ["frac_on_target", "frac_ood", "mean_target_vote", "n_spreads_all"]
    assert np.allclose(a.set_index("population")[cols], b.set_index("population")[cols])
    # the random scheme, by contrast, moves with the seed
    c, _ = _run(X, study, label, q, random_state=0, n_eval=200, n_null=200)
    d, _ = _run(X, study, label, q, random_state=7, n_eval=200, n_null=200)
    assert not np.allclose(c.set_index("population")[cols], d.set_index("population")[cols])


def test_the_two_orderings_of_a_pair_share_a_reference():
    """Same reference, so a query's vote is identical in (i, j) and (j, i);
    only the null, and with it the no-match call, may differ."""
    rng = np.random.default_rng(3)
    X, study, label = _reference(rng)
    q = rng.normal(size=(90, X.shape[1])) + 1.5
    _, folds = _run(X, study, label, q, fold_scheme="all_pairs", n_eval=200, n_null=200)
    f = folds[folds.population == "q"].copy()
    f["pair"] = [frozenset(p) for p in zip(f.null_study, f.control_study)]
    g = f.groupby("pair")
    assert g.size().eq(2).all()
    assert np.allclose(g.mean_target_vote.max(), g.mean_target_vote.min())
    assert (g.frac_ood.max() - g.frac_ood.min()).max() > 0      # the null matters


def test_random_remains_the_default_and_is_unchanged():
    rng = np.random.default_rng(4)
    X, study, label = _reference(rng)
    q = rng.normal(size=(300, X.shape[1]))
    a, fa = _run(X, study, label, q, n_repeats=5, n_eval=100)
    b, fb = _run(X, study, label, q, n_repeats=5, n_eval=100, fold_scheme="random")
    assert fa.fold.nunique() == 5 and a.fold_scheme.eq("random").all()
    assert np.allclose(fa.mean_target_vote, fb.mean_target_vote)
    assert list(fa.null_study) == list(fb.null_study)


def test_an_unknown_scheme_is_refused():
    rng = np.random.default_rng(5)
    X, study, label = _reference(rng)
    with pytest.raises(ValueError):
        _run(X, study, label, rng.normal(size=(50, X.shape[1])), fold_scheme="exhaustive")


@pytest.mark.parametrize("name", ["run_fidelity_panel.qsub", "run_fidelity_iat1.qsub",
                                  "run_fidelity_ilm.qsub"])
def test_job_wrappers_pass_the_fold_scheme_to_its_own_folder(name):
    from pathlib import Path
    text = (Path(__file__).resolve().parents[1] / "scripts" / name).read_text()
    assert '--folds "$FOLDS"' in text and "FOLDS=${FOLDS:-random}" in text
    assert "_allpairs" in text


def test_one_embedding_fit_per_unordered_pair():
    """With a fitted representation, (i, j) and (j, i) reuse one fit: 5 studies
    give 20 folds and 10 fits, and the reuse must not change any vote."""
    from cellfidelity.embeddings import HVGPCA
    rng = np.random.default_rng(6)
    g, n_per = 120, 60
    lam = {"AT2": np.r_[np.full(20, 30.0), np.full(g - 20, 2.0)],
           "AT1": np.r_[np.full(20, 2.0), np.full(20, 30.0), np.full(g - 40, 2.0)],
           "Basal": np.r_[np.full(40, 2.0), np.full(20, 30.0), np.full(g - 60, 2.0)]}
    X, study, label = [], [], []
    for s in range(5):
        for t, l in lam.items():
            X.append(rng.poisson(l * (1 + 0.05 * s), size=(n_per, g))); study += [f"s{s}"] * n_per; label += [t] * n_per
    X = np.vstack(X).astype(float); study, label = np.array(study), np.array(label)
    q = rng.poisson(lam["AT2"] * 0.7 + lam["Basal"] * 0.3, size=(80, g)).astype(float)
    fits = []

    class Counting(HVGPCA):
        def fit(self, counts):
            fits.append(1)
            return super().fit(counts)

    _, folds = composition_diagnostics(
        X, study, label, "AT2", {"q": q}, embedder_factory=lambda: Counting(n_components=5, n_top_genes=60),
        fold_scheme="all_pairs", n_eval=200, n_null=200, min_target_per_study=20, return_folds=True)
    assert folds.fold.nunique() == 20 and len(fits) == 10
    f = folds[folds.population == "q"].copy()
    f["pair"] = [frozenset(p) for p in zip(f.null_study, f.control_study)]
    assert np.allclose(f.groupby("pair").mean_target_vote.max(), f.groupby("pair").mean_target_vote.min())
