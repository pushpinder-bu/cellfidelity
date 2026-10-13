"""RankPCA must do the one thing it exists for: survive a change in depth."""

import numpy as np

from cellfidelity.embeddings import HVGPCA, RankPCA


def _counts(rng, n=400, g=600):
    """A plausible count matrix: a few programs, overdispersed, mostly zero."""
    programs = rng.gamma(1.0, 1.0, size=(3, g))
    loads = rng.gamma(2.0, 1.0, size=(n, 3))
    rate = loads @ programs
    rate *= 3000.0 / rate.sum(axis=1, keepdims=True)
    return rng.poisson(rate).astype(np.float64)


def _thin(rng, counts, keep=0.5):
    """Binomial thinning -- a shallower library of the same cells.

    Not a rescaling. Scaling every count by a constant is undone by CP10K;
    thinning also removes low-abundance genes from detection, which is the part
    CP10K cannot fix and the part that differs between the two SFTPC arms.
    """
    return rng.binomial(counts.astype(int), keep).astype(np.float64)


def test_rankpca_is_less_disturbed_by_depth_than_hvgpca():
    rng = np.random.default_rng(0)
    ref = _counts(rng)
    deep = _counts(rng, n=200)
    shallow = _thin(rng, deep, keep=0.5)

    def displacement(embedder):
        e = embedder.fit(ref)
        a, b = e.transform(deep), e.transform(shallow)
        moved = np.linalg.norm(a - b, axis=1)          # same cells, less depth
        spread = np.linalg.norm(a - a.mean(0), axis=1)  # the population's own scale
        return float(np.median(moved) / np.median(spread))

    rank = displacement(RankPCA(n_components=20, n_top_genes=300, k_top=300))
    hvg = displacement(HVGPCA(n_components=20, n_top_genes=300))
    assert rank < hvg, (rank, hvg)


def test_rankpca_ignores_genes_the_cell_does_not_express():
    """Absent genes must score zero regardless of how the tie-break sorted them.

    Ranking all genes would put a large arbitrary tie block of undetected genes
    in the middle of every cell vector, and the representation would be mostly
    noise about which zero sorted first.
    """
    rng = np.random.default_rng(1)
    counts = np.zeros((2, 50))
    counts[0, :5] = [10, 9, 8, 7, 6]
    counts[1, :5] = [10, 9, 8, 7, 6]
    counts[1, 40] = 1          # one extra detected gene in cell 2

    e = RankPCA(k_top=50)
    score = e._rank_score(counts)
    assert (score[:, 5:40] == 0).all()
    assert (score[0, 40] == 0) and (score[1, 40] > 0)
    assert score[0, 0] > score[0, 4] > 0      # ordering preserved among expressed


def test_rankpca_still_separates_real_biology():
    """Depth invariance is worthless if it also flattens cell types."""
    rng = np.random.default_rng(2)
    ref = _counts(rng)
    a = _counts(rng, n=150)
    b = _counts(rng, n=150)
    b[:, :100] *= 8.0                     # a distinct program in population b

    e = RankPCA(n_components=20, n_top_genes=300, k_top=300).fit(ref)
    Xa, Xb = e.transform(a), e.transform(b)
    between = np.linalg.norm(Xa.mean(0) - Xb.mean(0))
    within = np.median(np.linalg.norm(Xa - Xa.mean(0), axis=1))
    assert between > within, (between, within)
