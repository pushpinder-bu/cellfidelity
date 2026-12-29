"""Seed replicates: one seed moves every random draw of a run, and seed 0 is
the run as it was before the seed existed.

Run-to-run noise had never been measured for any headline number, because no
entry point let the draws be repeated with another seed. Three draws make up a
run: which cells a capped reference study contributes, the depth thinning, and
the fold / null / evaluation subsamples. ``--seed`` reaches all three.
"""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from cellfidelity.composition import ANCHOR, composition_diagnostics
from cellfidelity.io import downsample_to_common_depth

ROOT = Path(__file__).resolve().parents[1]


def _reference(rng, n_per=160, dim=8):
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


def _tiny_h5ad(path, n_per=30):
    ad = pytest.importorskip("anndata")
    import pandas as pd
    import scipy.sparse as sp
    rng = np.random.default_rng(3)
    types, studies, rows = [], [], []
    for t_i, t in enumerate(("AT2", "AT1", "Basal")):
        for s in ("s0", "s1", "s2"):
            lam = np.full(20, 2.0)
            lam[t_i] = 120.0                      # raw counts, max well above 50
            rows.append(rng.poisson(lam, size=(n_per, 20)))
            types += [t] * n_per
            studies += [s] * n_per
    X = sp.csr_matrix(np.vstack(rows).astype(np.float32))
    obs = pd.DataFrame({"ct": types, "study": studies},
                       index=[f"c{i}" for i in range(X.shape[0])])
    var = pd.DataFrame(index=[f"g{i}" for i in range(20)])
    ad.AnnData(X=X, obs=obs, var=var).write_h5ad(path)
    return path


def _load(path, cap, **kw):
    from cellfidelity.io import load_multitype_reference
    M, _var, study, label, target = load_multitype_reference(
        str(path), "ct", "study", ["AT2"], cap, cap,
        min_cells_per_type=30, min_studies_per_type=3, **kw)
    return M.toarray(), study, label, target


def test_reference_draw_follows_the_seed(tmp_path):
    p = _tiny_h5ad(tmp_path / "ref.h5ad")
    default = _load(p, 10)
    zero = _load(p, 10, random_state=0)
    again = _load(p, 10, random_state=0)
    one = _load(p, 10, random_state=1)
    # seed 0 is the run as it was before the parameter existed
    assert np.array_equal(default[0], zero[0])
    assert np.array_equal(zero[0], again[0])
    # another seed keeps the caps and the labels but draws other cells
    assert one[0].shape == zero[0].shape
    assert list(one[2]) == list(zero[2]) and list(one[1]) == list(zero[1])
    assert not np.array_equal(one[0], zero[0])


def test_an_uncapped_reference_does_not_depend_on_the_seed(tmp_path):
    """Nothing is drawn when every study fits under the cap."""
    p = _tiny_h5ad(tmp_path / "ref.h5ad")
    assert np.array_equal(_load(p, 30, random_state=0)[0],
                          _load(p, 30, random_state=5)[0])


def test_thinning_follows_the_seed():
    rng = np.random.default_rng(0)
    M = rng.poisson(5.0, size=(40, 300)).astype(float)
    a, _ = downsample_to_common_depth({"m": M.copy()}, target=600)
    b, _ = downsample_to_common_depth({"m": M.copy()}, target=600, random_state=0)
    c, _ = downsample_to_common_depth({"m": M.copy()}, target=600, random_state=1)
    assert np.array_equal(a["m"], b["m"])
    assert not np.array_equal(b["m"], c["m"])
    # same depth either way: a replicate differs in the draw, not in the pin
    assert np.median(b["m"].sum(1)) == pytest.approx(np.median(c["m"].sum(1)), rel=0.05)


def test_scores_repeat_within_a_seed_and_move_a_little_between_seeds():
    rng = np.random.default_rng(13)
    X, study, label = _reference(rng)
    q = rng.normal(size=(500, X.shape[1]))
    kw = dict(metric="euclidean", n_repeats=5, n_eval=200)
    cols = ["frac_on_target", "frac_ood", "n_spreads_all"]

    def run(**extra):
        df = composition_diagnostics(X, study, label, "AT2", {"q": q}, **kw, **extra)
        return df.set_index("population")[cols]

    default, zero, again, one = run(), run(random_state=0), run(random_state=0), run(random_state=1)
    assert np.array_equal(default.values, zero.values)
    assert np.array_equal(zero.values, again.values)
    assert not np.array_equal(zero.values, one.values)
    # a replicate is the same measurement: the control stays the control
    assert one.loc[ANCHOR, "frac_on_target"] == pytest.approx(
        zero.loc[ANCHOR, "frac_on_target"], abs=0.1)
    assert one.loc["q", "frac_on_target"] == pytest.approx(
        zero.loc["q", "frac_on_target"], abs=0.1)


def test_the_scoring_script_takes_a_seed():
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    out = subprocess.run([sys.executable, str(ROOT / "analysis" / "06_composition.py"),
                          "--help"], capture_output=True, text=True, env=env)
    assert out.returncode == 0, out.stderr[-500:]
    assert "--seed" in out.stdout


@pytest.mark.parametrize("name", ["run_fidelity_panel.qsub", "run_fidelity_iat1.qsub",
                                  "run_fidelity_ilm.qsub"])
def test_job_wrappers_pass_the_seed_and_keep_seed_0_results_safe(name):
    text = (ROOT / "scripts" / name).read_text()
    assert '--seed "$SEED"' in text
    assert "SEED=${SEED:-0}" in text
    # a seed other than 0 must land in its own folder
    assert "_seed$SEED" in text


def test_thinning_reference_and_queries_apart_is_the_same_computation():
    """The split seeds thin the reference and the queries in two calls. With
    one target and one seed that must equal the single call it replaces."""
    rng = np.random.default_rng(1)
    ref = rng.poisson(6.0, size=(30, 200)).astype(float)
    q = rng.poisson(9.0, size=(25, 200)).astype(float)
    one, used = downsample_to_common_depth({"reference": ref.copy(), "q": q.copy()}, target=700)
    r2, _ = downsample_to_common_depth({"reference": ref.copy()}, target=700)
    q2, _ = downsample_to_common_depth({"q": q.copy()}, target=700)
    assert np.array_equal(one["reference"], r2["reference"]) and np.array_equal(one["q"], q2["q"])
    # and a second seed for the reference leaves the query draw alone
    r3, _ = downsample_to_common_depth({"reference": ref.copy()}, target=700, random_state=1)
    assert not np.array_equal(r3["reference"], r2["reference"])


def test_the_scoring_script_takes_one_seed_per_draw():
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    out = subprocess.run([sys.executable, str(ROOT / "analysis" / "06_composition.py"),
                          "--help"], capture_output=True, text=True, env=env)
    for opt in ("--seed-reference", "--seed-thin-reference", "--seed-thin-query"):
        assert opt in out.stdout
    text = (ROOT / "scripts" / "run_fidelity_panel.qsub").read_text()
    for var, sfx in (("SEED_REF", "_ref$SEED_REF"), ("SEED_THIN_REF", "_thinref$SEED_THIN_REF"),
                     ("SEED_THIN_QUERY", "_thinq$SEED_THIN_QUERY")):
        assert var in text and sfx in text
