"""Code checks for analysis/gene_class_check.py.

These test that the script does what it says -- classes are named correctly,
removed genes never become HVGs, real populations are still recovered. They
cannot say whether the sink hypothesis is true; only the real run can.
"""
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
gcc = pytest.importorskip("gene_class_check")


@pytest.mark.parametrize("g,want", [
    ("MT-ND1", "mito"), ("MT-ATP8", "mito"),
    ("RPL17", "ribo"), ("RPLP0", "ribo"), ("RPS4X", "ribo"), ("RPS27A", "ribo"),
    ("RPS6KA1", None),            # a kinase, not a ribosomal protein
    ("HIST1H4C", "histone"), ("H4C3", "histone"), ("H2AFZ", "histone"),
    ("H19", None),                # imprinted lncRNA, not a histone
    ("TOP2A", "cell_cycle"), ("MKI67", "cell_cycle"), ("HMGB2", "cell_cycle"),
    ("GAPDH", "stress"), ("MT2A", "stress"), ("MT1X", "stress"), ("FOS", "stress"),
    ("MTOR", None), ("ACTA2", None), ("POSTN", None), ("DLK1", None), ("NME2", None),
])
def test_gene_class(g, want):
    assert gcc.gene_class(g) == want


def _synthetic(seed=0, n=150):
    """Two real populations defined by their own genes, plus generic genes that
    vary hugely but carry no population identity."""
    rng = np.random.default_rng(seed)
    genes = ([f"A{i}" for i in range(30)] + [f"B{i}" for i in range(30)]
             + [f"RPL{i}" for i in range(1, 41)] + [f"BG{i}" for i in range(100)])
    G = len(genes)
    base = np.full(G, 2.0)
    blocks, labels = [], []
    for lab, prog in (("adult A", slice(0, 30)), ("fetal B", slice(30, 60))):
        mu = base.copy(); mu[prog] = 25.0
        mu = np.tile(mu, (n, 1))
        mu[:, 60:100] *= rng.lognormal(0, 1.5, size=(n, 1))   # generic, per cell
        blocks.append(rng.poisson(mu)); labels += [lab] * n
    X = sp.csr_matrix(np.vstack(blocks))
    return X, np.array(labels), np.array(genes)


def test_removed_genes_never_become_hvgs():
    X, y, genes = _synthetic()
    keep = np.array([gcc.gene_class(g) is None for g in genes])
    _, hvg_full = gcc.fit_hvgpca(X, np.ones(len(genes), bool), n_hvg=50, n_pcs=5)
    _, hvg_cut = gcc.fit_hvgpca(X, keep, n_hvg=50, n_pcs=5)
    assert any(genes[i].startswith("RPL") for i in hvg_full)   # they are variable
    assert not any(genes[i].startswith("RPL") for i in hvg_cut)


def test_populations_recovered_in_every_condition():
    X, y, genes = _synthetic()
    cls = np.array([gcc.gene_class(g) for g in genes], dtype=object)
    tr = np.arange(len(y)) % 3 != 0
    groups = {"__null__": X[~tr], "heldout": X[~tr]}
    for drop in gcc.CONDITIONS.values():
        keep = ~np.isin(cls, list(drop))
        res, thr, _ = gcc.run_condition(X[tr], y[tr], groups, keep, k=10)
        call, dist = res["heldout"]
        assert (call == y[~tr]).mean() > 0.95
        assert (dist > thr).mean() <= 0.02     # 99th-percentile cut on itself
