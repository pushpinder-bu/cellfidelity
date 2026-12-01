"""Preserved co-expression must earn its place beside the distance readout.

Four properties decide that, and all four are checked here on synthetic data
with a known answer -- the same discipline that found traps 1-9 before any
real data was involved.
"""

import numpy as np

from cellfidelity.coexpression import (coexpression_network, equalise,
                                       preserved_auroc, rank_genes)

N_MOD, PER_MOD = 8, 12
G = N_MOD * PER_MOD
MODULE = np.repeat(np.arange(N_MOD), PER_MOD)


def _counts(rng, n_cells, module=MODULE, depth=1.0, gene_scale=None, w=1.1):
    """Cells whose genes co-express because they share a latent module.

    ``w`` is how strongly the module drives its genes. It is a parameter and
    not a constant because the size confound only exists when the structure is
    weak -- at w = 1.1 preservation is 0.99 from fifty cells upward.
    """
    A = rng.normal(size=(n_cells, N_MOD))
    rate = np.exp(0.5 + w * A[:, module]) * depth
    if gene_scale is not None:
        rate = rate * gene_scale
    return rng.poisson(rate).astype(float)


def test_ranking_handles_ties_the_way_spearman_requires():
    """Counts are mostly zeros. Without average ties the zeros acquire an
    arbitrary order and the correlation is noise dressed as structure."""
    rng = np.random.default_rng(0)
    X = rng.integers(0, 3, size=(50, 6)).astype(float)
    R = rank_genes(X)
    for j in range(X.shape[1]):
        for v in np.unique(X[:, j]):
            assert len(np.unique(R[X[:, j] == v, j])) == 1


def test_the_same_generating_process_preserves_its_own_co_expression():
    rng = np.random.default_rng(1)
    ref = coexpression_network(_counts(rng, 3000))
    qry = coexpression_network(_counts(rng, 3000))
    assert preserved_auroc(qry, ref, k=10) > 0.90


def test_shuffling_which_genes_share_a_module_destroys_preservation():
    """0.5 is 'no relationship', not 'half right'."""
    rng = np.random.default_rng(2)
    ref = coexpression_network(_counts(rng, 3000))
    shuffled = MODULE[rng.permutation(G)]
    qry = coexpression_network(_counts(rng, 3000, module=shuffled))
    assert 0.40 < preserved_auroc(qry, ref, k=10) < 0.60


def test_a_batch_effect_barely_moves_it():
    """The claim that justifies building this at all: a per-gene efficiency
    shift, which moves every distance-based score, leaves the co-expression
    ranking nearly untouched."""
    rng = np.random.default_rng(3)
    ref = coexpression_network(_counts(rng, 3000))
    clean = preserved_auroc(coexpression_network(_counts(rng, 3000)), ref)
    scale = np.exp(rng.normal(scale=0.6, size=G))      # 3-4x spread per gene
    batched = preserved_auroc(
        coexpression_network(_counts(rng, 3000, gene_scale=scale)), ref)
    assert abs(clean - batched) < 0.05


def test_depth_barely_moves_it():
    rng = np.random.default_rng(4)
    ref = coexpression_network(_counts(rng, 3000))
    full = preserved_auroc(coexpression_network(_counts(rng, 3000)), ref)
    shallow = preserved_auroc(
        coexpression_network(_counts(rng, 3000, depth=0.35)), ref)
    assert full - shallow < 0.12      # some loss is real; it must not dominate


def test_the_size_confound_is_a_floor_effect_not_a_slope():
    """Werner & Gillis report r = 0.562 between dataset size and preservation.

    Measured against a known answer it is not a slope: preservation climbs
    steeply out of the noise and then saturates. That distinction decides the
    fix -- a slope would license regressing size out, a floor says refuse to
    score below the knee. Weak modules, because strong ones never show it.
    """
    rng = np.random.default_rng(5)
    weak = dict(w=0.35)
    ref = coexpression_network(_counts(rng, 6000, **weak))
    a = [preserved_auroc(coexpression_network(_counts(rng, n, **weak)), ref)
         for n in (100, 100, 100)]
    b = [preserved_auroc(coexpression_network(_counts(rng, n, **weak)), ref)
         for n in (1000, 2000, 4000)]
    assert np.mean(a) < 0.92, "the confound must be visible in the noisy regime"
    assert np.mean(b) > 0.98, "and absent once there are enough cells"
    assert max(b) - min(b) < 0.02, "flat above the knee, i.e. a floor not a slope"


def test_equalise_refuses_to_drag_everything_below_the_knee():
    """A floor of 250 with a 40-cell population is not a comparison."""
    rng = np.random.default_rng(8)
    pops = {"big": _counts(rng, 3000), "tiny": _counts(rng, 40)}
    try:
        equalise(pops, min_cells=250)
    except ValueError as e:
        assert "tiny" in str(e) and "40" in str(e)
    else:
        raise AssertionError("equalise should refuse")


def test_equalise_is_seeded_by_name_not_by_position():
    """Trap 12's rule, carried into this module: which cells a population
    keeps must not depend on how many populations share the call."""
    rng = np.random.default_rng(6)
    pops = {n: _counts(rng, 400 + 50 * i) for i, n in enumerate("abcd")}
    key = lambda s: int.from_bytes(s.encode(), "big")           # noqa: E731
    alone, _ = equalise({"c": pops["c"]}, n_cells=200, seed_by_name=key)
    crowd, _ = equalise(pops, n_cells=200, seed_by_name=key)
    assert np.array_equal(alone["c"], crowd["c"])
