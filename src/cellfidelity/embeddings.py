"""Embedding adapters.

The whole argument of this repo is that a fidelity result must replicate across
representations. If the ranking is identical in HVG+PCA space, the foundation
model contributed nothing and the README should say so.

UCE and SCimilarity are inference-only on GPU and are run on the cluster, not
here; their output arrives as .npy and is loaded by :class:`Precomputed`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Protocol, runtime_checkable

import numpy as np

__all__ = ["Embedder", "HVGPCA", "RankPCA", "Precomputed", "SCTOPAdapter"]


@runtime_checkable
class Embedder(Protocol):
    """Anything that turns a raw count matrix into a cell embedding."""

    name: str
    #: Distance metric that is appropriate for this representation.
    metric: str

    def transform(self, counts: np.ndarray) -> np.ndarray: ...


class HVGPCA:
    """CP10K -> log1p -> top-variance genes -> z-score -> PCA.

    The mandatory baseline. Deliberately the dumbest reasonable pipeline: if a
    foundation model cannot beat this at separating real biology from protocol,
    that is the finding.

    Note the fit/transform asymmetry: gene selection, scaling and the PCA
    rotation are learned on the reference only, then applied unchanged to query
    cells. Fitting on the concatenation would let the query influence its own
    representation and quietly flatter the score.
    """

    name = "hvg_pca"
    metric = "euclidean"

    def __init__(self, n_components: int = 50, n_top_genes: int = 2000, target_sum: float = 1e4):
        self.n_components = n_components
        self.n_top_genes = n_top_genes
        self.target_sum = target_sum
        self._gene_idx: np.ndarray | None = None
        self._mean: np.ndarray | None = None
        self._std: np.ndarray | None = None
        self._pca = None

    def _normalise(self, counts: np.ndarray) -> np.ndarray:
        counts = np.asarray(counts, dtype=np.float64)
        totals = counts.sum(axis=1, keepdims=True)
        totals[totals == 0] = 1.0
        return np.log1p(counts / totals * self.target_sum)

    def fit(self, counts: np.ndarray) -> "HVGPCA":
        from sklearn.decomposition import PCA

        logx = self._normalise(counts)
        variances = logx.var(axis=0)
        n_top = min(self.n_top_genes, logx.shape[1])
        self._gene_idx = np.argsort(variances)[::-1][:n_top]
        sub = logx[:, self._gene_idx]
        self._mean = sub.mean(axis=0)
        std = sub.std(axis=0)
        std[std == 0] = 1.0
        self._std = std
        # random_state is not optional here. sklearn's svd_solver='auto'
        # chooses the RANDOMIZED solver on matrices this size, and without a
        # seed it draws from the global numpy RNG -- so two runs with identical
        # inputs, identical population names and identical fold seeds still
        # produced different embeddings. Measured: 0.003 on n_spreads between
        # two otherwise identical runs (17 Nov). Small against a fold SD near
        # 0.2, but it is the same failure as trap 12 -- a draw nobody pinned.
        self._pca = PCA(n_components=min(self.n_components, *sub.shape),
                        random_state=0).fit(
            (sub - self._mean) / self._std
        )
        return self

    def transform(self, counts: np.ndarray) -> np.ndarray:
        if self._pca is None:
            raise RuntimeError("call fit() on the reference before transform()")
        logx = self._normalise(counts)
        sub = logx[:, self._gene_idx]
        return self._pca.transform((sub - self._mean) / self._std)

    def fit_transform(self, counts: np.ndarray) -> np.ndarray:
        return self.fit(counts).transform(counts)


class RankPCA:
    """Rank-of-gene-within-cell, then PCA. A depth-invariant baseline.

    Why
    ---
    Every readout in this project is computed on CP10K + log1p counts, and CP10K
    equalises library *size* but not *detection*: a deeper library finds more
    genes at low abundance, which changes the shape of a cell's profile in ways
    total-count scaling does not undo. In GSE160801 the two arms differ by 33%
    in median UMI, and that confound has been argued down (the effect holds
    while the depth difference flips sign between timepoints) without being
    ruled out.

    A cell's *rank order* of genes is far less sensitive to that. This is the
    representation behind Cell2Sentence (van Dijk lab) -- a cell as its genes
    listed highest-expressed first -- taken on its own, without the language
    model. The interesting property there is the rank encoding, which is cheap,
    has no pretrained weights and therefore no atlas-leakage question, no
    anisotropic hidden space to degenerate the null scale, and no truncation
    beyond the one chosen here.

    How
    ---
    Within each cell, genes are ranked by expression and the top ``k_top`` get a
    linearly decaying score; everything else, and every gene the cell does not
    express at all, gets zero. Then the HVG+PCA treatment: top-variance genes,
    z-score, PCA fit on the reference only.

    The zero handling is the part that matters. Most genes are absent from any
    given cell, so ranking *all* genes puts a huge arbitrary tie block in the
    middle of the vector and the representation becomes mostly noise about which
    undetected gene happened to sort first. Scoring only expressed genes keeps
    the encoding about what the cell is doing.

    Known limitation: ties among equally-expressed genes are broken arbitrarily
    by the sort. At low counts many genes share a value, so the tail of the
    top-``k_top`` list carries some arbitrariness. Raising ``k_top`` past the
    typical number of detected genes buys nothing and adds that noise.
    """

    name = "rank_pca"
    metric = "euclidean"

    def __init__(self, n_components: int = 30, n_top_genes: int = 2000,
                 k_top: int = 1000):
        self.n_components = n_components
        self.n_top_genes = n_top_genes
        self.k_top = k_top
        self._gene_idx: np.ndarray | None = None
        self._mean: np.ndarray | None = None
        self._std: np.ndarray | None = None
        self._pca = None

    def _rank_score(self, counts: np.ndarray) -> np.ndarray:
        counts = np.asarray(counts, dtype=np.float64)
        n, g = counts.shape
        k = min(self.k_top, g)
        # Descending sort -> position 0 is the highest-expressed gene.
        order = np.argsort(-counts, axis=1)
        pos = np.empty((n, g), dtype=np.int32)
        np.put_along_axis(pos, order, np.arange(g, dtype=np.int32)[None, :], axis=1)
        score = np.maximum(0.0, float(k) - pos)
        # A gene the cell does not express has no rank worth recording, however
        # the tie-break happened to sort it.
        score[counts <= 0] = 0.0
        return score / float(k)

    def fit(self, counts: np.ndarray) -> "RankPCA":
        from sklearn.decomposition import PCA

        X = self._rank_score(counts)
        variances = X.var(axis=0)
        n_top = min(self.n_top_genes, X.shape[1])
        self._gene_idx = np.argsort(variances)[::-1][:n_top]
        sub = X[:, self._gene_idx]
        self._mean = sub.mean(axis=0)
        std = sub.std(axis=0)
        std[std == 0] = 1.0
        self._std = std
        # random_state is not optional here. sklearn's svd_solver='auto'
        # chooses the RANDOMIZED solver on matrices this size, and without a
        # seed it draws from the global numpy RNG -- so two runs with identical
        # inputs, identical population names and identical fold seeds still
        # produced different embeddings. Measured: 0.003 on n_spreads between
        # two otherwise identical runs (17 Nov). Small against a fold SD near
        # 0.2, but it is the same failure as trap 12 -- a draw nobody pinned.
        self._pca = PCA(n_components=min(self.n_components, *sub.shape),
                        random_state=0).fit(
            (sub - self._mean) / self._std
        )
        return self

    def transform(self, counts: np.ndarray) -> np.ndarray:
        if self._pca is None:
            raise RuntimeError("call fit() on the reference before transform()")
        sub = self._rank_score(counts)[:, self._gene_idx]
        return self._pca.transform((sub - self._mean) / self._std)

    def fit_transform(self, counts: np.ndarray) -> np.ndarray:
        return self.fit(counts).transform(counts)


class Precomputed:
    """Embeddings generated elsewhere (UCE / SCimilarity / scVI on the cluster).

    Stored as a .npy of shape (n_cells, n_dims) whose row order matches a cell-id
    file written at the same time. The id file is not optional: silently
    mismatched row order is the single easiest way to produce a confident,
    completely wrong fidelity score.
    """

    def __init__(self, name: str, path: str | Path, ids_path: str | Path, metric: str = "cosine"):
        self.name = name
        self.metric = metric
        self.path = Path(path)
        self.ids_path = Path(ids_path)
        self._X: np.ndarray | None = None
        self._index: dict[str, int] | None = None

    def _load(self) -> None:
        if self._X is not None:
            return
        X = np.load(self.path)
        ids = [line.strip() for line in self.ids_path.read_text().splitlines() if line.strip()]
        if len(ids) != len(X):
            raise ValueError(
                f"{self.path.name} has {len(X)} rows but {self.ids_path.name} has "
                f"{len(ids)} ids. Refusing to guess the alignment."
            )
        self._X, self._index = X, {c: i for i, c in enumerate(ids)}

    def lookup(self, cell_ids) -> np.ndarray:
        """Fetch embeddings by cell id, erroring loudly on anything missing."""
        self._load()
        assert self._index is not None and self._X is not None
        missing = [c for c in cell_ids if c not in self._index]
        if missing:
            raise KeyError(
                f"{len(missing)} cell ids absent from {self.path.name}, "
                f"e.g. {missing[:3]}"
            )
        return self._X[[self._index[c] for c in cell_ids]]

    def transform(self, counts: np.ndarray) -> np.ndarray:  # pragma: no cover
        raise NotImplementedError("Precomputed embeddings are fetched with lookup()")


class SCTOPAdapter:
    """Adapter slot for scTOP (Yampolskaya et al., Development 2023).

    Not yet implemented. Recorded here because it is a first-class scorer in
    this repo's design, not an afterthought.

    scTOP projects a cell onto a basis built from reference cell-type pseudobulk
    profiles and returns a per-type identity score. It is parameter-free, needs
    no training and no GPU, and Souza & Mehta (arXiv:2602.16696) report it
    outperforming TranscriptFormer on cross-species and human cell-type
    annotation at four to six orders of magnitude less inference compute.

    It matters here for three reasons:

    * it is immune to the atlas-leakage risk that affects UCE and SCimilarity,
      since nothing is pretrained;
    * it is the closest published thing to what this repo scores, so if the
      calibrated percentile adds nothing on top of scTOP, that is worth knowing
      before building further;
    * it comes from Pankaj Mehta's group at Boston University, which makes it
      the cheapest expert review available for this project.

    Implementation note: scTOP needs a reference *basis* of cell-type pseudobulk
    profiles rather than a cell-level reference, so it does not fit the
    fit/transform shape of :class:`HVGPCA`. Expect to build the basis from the
    fold's reference studies and project both null and query cells onto it,
    keeping the same per-fold discipline.

    Reference: https://doi.org/10.1242/dev.201873
    """

    name = "sctop"
    metric = "euclidean"

    def fit(self, counts: np.ndarray):  # pragma: no cover
        raise NotImplementedError(
            "scTOP adapter not implemented. See the class docstring; the "
            "reference implementation is at https://doi.org/10.1242/dev.201873"
        )

    def transform(self, counts: np.ndarray) -> np.ndarray:  # pragma: no cover
        raise NotImplementedError("scTOP adapter not implemented")
