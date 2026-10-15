"""Thinning must be a property of a matrix, not of the list it arrived in.

The bug this guards against: ``downsample_to_common_depth`` drew from one rng
consumed in dict order, so a matrix's thinning depended on how many matrices
preceded it. Adding or removing a population silently re-thinned every
population after it. Measured on real data 15 Oct 2026 -- the same 2,853
GSE160801 corrected-d113 cells scored a 21.5% band in a run holding seven
populations and 0.5% in a run holding five.
"""

import numpy as np

from cellfidelity.io import downsample_to_common_depth, stable_seed


def test_thinning_a_matrix_does_not_depend_on_its_company():
    rng = np.random.default_rng(0)
    ref = rng.poisson(9.0, size=(40, 60)).astype(float)
    A = rng.poisson(3.0, size=(40, 60)).astype(float) * 4
    extra = rng.poisson(5.0, size=(40, 60)).astype(float) * 3

    # `A` is second in one call and third in the other. Under a shared rng the
    # two draws differ; under per-name seeding they cannot.
    alone, t1 = downsample_to_common_depth({"ref": ref, "A": A}, target=50.0)
    crowd, t2 = downsample_to_common_depth(
        {"ref": ref, "extra": extra, "A": A}, target=50.0)

    assert t1 == t2
    assert np.array_equal(alone["A"], crowd["A"])
    assert np.array_equal(alone["ref"], crowd["ref"])


def test_thinning_still_thins():
    """Guard the guard: identical output would also pass the test above."""
    rng = np.random.default_rng(1)
    M = rng.poisson(40.0, size=(50, 80)).astype(float)
    out, target = downsample_to_common_depth({"M": M}, target=200.0)
    assert np.median(out["M"].sum(axis=1)) < np.median(M.sum(axis=1))
    assert abs(np.median(out["M"].sum(axis=1)) - 200.0) < 40.0
    assert (out["M"] <= M).all()          # thinning only ever removes counts


def test_stable_seed_is_stable_across_processes():
    """Python's hash() is salted per run; this must not be."""
    assert stable_seed("AT2") == stable_seed("AT2")
    assert stable_seed("AT2") != stable_seed("AT1")
    assert stable_seed("GSE160801_corrected_d113") == 15830664298978242580
