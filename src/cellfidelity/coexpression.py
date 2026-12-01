"""Preserved co-expression: does a gene keep its partners outside the body?

Why this readout exists alongside the distance-based one
--------------------------------------------------------
Every score in `composition.py` is a distance in an embedding, and distance
inherits the whole trap list -- reference density flips its sign (trap 3), the
gene set decides the scale (trap 11), depth has to be thinned out of it
(trap 10). **Correlation structure is not a distance.** Whether *SFTPC* keeps
the same top partners is a property of the query alone; no shared embedding,
no integration, no reference-density term. A batch effect that shifts every
gene's mean leaves the co-expression ranking almost untouched.

Prior art, and what is actually left
------------------------------------
Werner & Gillis (*PLoS Biol* 2024) published exactly this for **neural**
organoids: per-cell-type preserved-co-expression AUROC against a primary
reference, with the reference distribution built leave-one-dataset-out across
36 primary datasets. **The measurement and the null are theirs** -- see
`REFERENCES.md`. Do not re-propose either.

Two things they left. The organ: theirs is neural, lung is open. And a
confound they report and do not remove -- **r = 0.562 between dataset size and
performance**. A co-expression estimate from few cells is noisy, and a noisy
network preserves less by construction, so a small dataset scores badly for a
reason that has nothing to do with its biology.

Measured here on synthetic data with a known answer, that confound is **a floor
effect, not a linear relationship.** With weak co-expression structure the AUROC
runs 0.82 at 50 cells, 0.87 at 100, 0.96 at 250, 0.99 at 500 and is flat from
1,000 cells upward; with strong structure it never appears at all. A single
correlation coefficient across datasets of varying size is what a knee looks
like when a straight line is fitted through it, and it licenses the wrong fix.
**Regressing size out is wrong. Refusing to score below the knee is right** --
and where the knee sits depends on how strong the structure actually is, so it
has to be measured on the data in hand rather than assumed. `equalise` takes a
floor for that reason, and `analysis/20` sweeps the curve before trusting any
score on it.

The decomposition is the point
------------------------------
A single preservation number is as manipulable as a single similarity number
(Seok 2013 vs Takao 2015, `STRATEGY.md`). Scores are therefore reported **per
gene set** -- identity program, stress, cycle, metabolism, housekeeping -- so
the claim is "this system preserves its AT2 program and loses its metabolic
one", not "this system scores 0.71".
"""

from __future__ import annotations

import numpy as np

__all__ = ["rank_genes", "coexpression_network", "preserved_auroc",
           "equalise"]


def rank_genes(X: np.ndarray) -> np.ndarray:
    """Rank each gene's expression across cells. X is cells x genes.

    Ranking is what makes this Spearman rather than Pearson, and it is also
    what makes the result robust to the monotone distortions that separate one
    platform from another. Ties take their average rank, so a gene detected in
    few cells does not acquire a spurious ordering among its zeros.
    """
    X = np.asarray(X, dtype=np.float64)
    n, G = X.shape
    order = X.argsort(axis=0, kind="stable")
    S = np.take_along_axis(X, order, axis=0)
    idx = np.arange(n, dtype=np.float64)[:, None]

    # Average rank within each run of equal values, without a Python loop:
    # a run's average rank is (first + last) / 2, and both ends are available
    # by accumulating the run boundaries forwards and backwards.
    starts = np.empty((n, G), dtype=bool)
    starts[0] = True
    starts[1:] = S[1:] != S[:-1]
    first = np.maximum.accumulate(np.where(starts, idx, 0.0), axis=0)

    ends = np.empty((n, G), dtype=bool)
    ends[-1] = True
    ends[:-1] = S[1:] != S[:-1]
    last = np.minimum.accumulate(np.where(ends, idx, n - 1.0)[::-1], axis=0)[::-1]

    ranks = np.empty((n, G), dtype=np.float64)
    np.put_along_axis(ranks, order, (first + last) / 2.0, axis=0)
    return ranks


def coexpression_network(X: np.ndarray) -> np.ndarray:
    """Gene x gene Spearman correlation, with the diagonal removed.

    Returns NaN for any gene with no variance -- a gene detected in zero or
    every cell has no co-expression to preserve, and silently returning 0
    would let it count as a correct prediction of "unrelated to everything".
    """
    R = rank_genes(X)
    R = R - R.mean(axis=0, keepdims=True)
    sd = R.std(axis=0)
    dead = sd == 0
    sd[dead] = 1.0
    R /= sd
    C = (R.T @ R) / R.shape[0]
    C[dead, :] = np.nan
    C[:, dead] = np.nan
    np.fill_diagonal(C, np.nan)
    return C


def preserved_auroc(query: np.ndarray, reference: np.ndarray,
                    gene_idx: np.ndarray | None = None,
                    k: int = 10, per_gene: bool = False):
    """Mean AUROC over genes: do the reference's top-k partners rank highly
    in the query's own co-expression?

    For each gene, the reference's `k` strongest partners are the positives
    and every other gene is a negative; the query's correlations supply the
    ranking. 1.0 means the query reproduces the reference's neighbourhoods
    exactly; **0.5 means no relationship, not "half right"** -- the same
    reading as a null-calibrated percentile, and for the same reason.

    The positives come from the reference and the ranking from the query, never
    the reverse: a query that simply has noisier correlations must not be able
    to score well by defining its own easy targets.

    ``per_gene`` returns ``(aurocs, gene_indices)`` instead of the mean. The
    indices matter: genes with too few valid partners are skipped, so the
    arrays from two populations are not aligned by position and a paired
    comparison across populations needs the gene identity, not the order.

    Use it for any small gene set -- a mean over five or seven genes carries a
    standard deviation large enough that quoting it to three decimals is a
    fiction -- and for any claim about a *difference* between populations,
    where the paired per-gene comparison is the honest test and a difference
    of two means with a pooled spread is not.
    """
    G = reference.shape[0]
    idx = np.arange(G) if gene_idx is None else np.asarray(gene_idx)
    aurocs, used = [], []
    for g in idx:
        ref_row, q_row = reference[g], query[g]
        ok = ~(np.isnan(ref_row) | np.isnan(q_row))
        ok[g] = False
        if ok.sum() < k + 5:
            continue
        cand = np.flatnonzero(ok)
        top = cand[np.argsort(ref_row[cand])[::-1][:k]]
        pos = np.zeros(cand.size, dtype=bool)
        pos[np.isin(cand, top)] = True
        if pos.sum() == 0 or pos.all():
            continue
        # AUROC via the rank-sum identity; ties get average ranks
        r = _avg_rank(q_row[cand])
        n1, n0 = pos.sum(), (~pos).sum()
        aurocs.append((r[pos].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))
        used.append(int(g))
    if per_gene:
        return np.asarray(aurocs, dtype=float), np.asarray(used, dtype=int)
    return float(np.mean(aurocs)) if aurocs else float("nan")


def _avg_rank(v: np.ndarray) -> np.ndarray:
    order = v.argsort(kind="stable")
    r = np.empty(v.size, dtype=np.float64)
    s = v[order]
    start = 0
    for i in range(1, v.size + 1):
        if i == v.size or s[i] != s[start]:
            r[order[start:i]] = (start + i + 1) / 2.0
            start = i
    return r


def equalise(pops: dict[str, np.ndarray], n_cells: int | None = None,
             random_state: int = 0, seed_by_name=None,
             min_cells: int | None = None):
    """Subsample every population to the same number of cells.

    This is the control Werner & Gillis report the need for and do not apply:
    they measure r = 0.562 between dataset size and preservation. A network
    estimated from 200 cells is noisier than one from 5,000, and a noisier
    network preserves less whatever the biology, so **any comparison across
    populations of different size is confounded unless this runs first.**

    Seeded by population *name* rather than by position in a shared stream --
    the same discipline trap 12 forced on the rest of the library. Pass
    ``seed_by_name`` (normally ``io.stable_seed``) to make that real.
    """
    if n_cells is None:
        n_cells = min(len(M) for M in pops.values())
    binding = sorted(pops, key=lambda k: len(pops[k]))[0]
    print(f"  equalising to {n_cells} cells; floor set by {binding!r} "
          f"({len(pops[binding])} cells)")
    if min_cells is not None and n_cells < min_cells:
        small = {k: len(v) for k, v in pops.items() if len(v) < min_cells}
        raise ValueError(
            f"equalising would put every population at {n_cells} cells, below "
            f"the floor of {min_cells}. Below the knee of the saturation curve "
            f"a network is mostly sampling noise and preserves less whatever "
            f"the biology, so this is not a comparison -- it is a measurement "
            f"of who had fewer cells. Drop {small} or lower the floor "
            f"deliberately.")
    out = {}
    for name, M in pops.items():
        if len(M) <= n_cells:
            out[name] = np.asarray(M)
            continue
        key = seed_by_name(name) if seed_by_name else abs(hash(name)) % (2**31)
        rng = np.random.default_rng([random_state, 31, int(key)])
        out[name] = np.asarray(M)[rng.choice(len(M), n_cells, replace=False)]
    return out, int(n_cells)
