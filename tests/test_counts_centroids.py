"""Centroids from counts (scripts/counts_centroids.py) and the primary row
(analysis/25_direction_primary_row.py)."""
import sys
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
for p in ("scripts", "analysis", "src"):
    sys.path.insert(0, str(ROOT / p))
cc = import_module("counts_centroids")
d13 = import_module("13_direction_test")
d25 = import_module("25_direction_primary_row")


def test_thinning_leaves_shallow_cells_alone_and_cuts_deep_ones():
    rng = np.random.default_rng(1)
    M = sp.csr_matrix(rng.poisson(2.0, size=(40, 300)) * np.r_[np.ones(20), np.full(20, 10)][:, None])
    tot = np.asarray(M.sum(axis=1)).ravel()
    T = cc.thin_rows(M, 1000, np.random.default_rng(0))
    after = np.asarray(T.sum(axis=1)).ravel()
    shallow = tot <= 1000
    assert shallow.sum() == 20 and (~shallow).sum() == 20
    assert (T[np.flatnonzero(shallow)] != M[np.flatnonzero(shallow)]).nnz == 0      # untouched
    assert np.all(np.abs(after[~shallow] - 1000) < 150)                           # near the target
    assert (T > M).nnz == 0                                                        # never adds a count
    again = cc.thin_rows(M, 1000, np.random.default_rng(0))
    assert (T != again).nnz == 0                                                   # same seed, same draw


def _write_export(d: Path, M, genes, pops):
    d.mkdir(parents=True)
    sp.save_npz(d / "counts.npz", sp.csr_matrix(M))
    (d / "features.tsv").write_text("\n".join(genes) + "\n")
    (d / "barcodes.tsv").write_text("\n".join(f"c{i}" for i in range(M.shape[0])) + "\n")
    pd.DataFrame({"population": pops}).to_csv(d / "metadata.csv", index=False)


def _args(**kw):
    base = dict(h5ad=None, export=None, groups="celltype+donor", group_col="population",
                downsample=None, min_cells=20, block=70, seed=0, outdir=None)
    base.update(kw); return SimpleNamespace(**base)


def test_export_centroids_are_the_mean_of_log1p_cp10k(tmp_path):
    rng = np.random.default_rng(2)
    M = rng.poisson(1.5, size=(90, 50))
    genes = [f"g{i}" for i in range(49)] + ["g0"]            # g0 twice: both copies must go
    pops = np.array(["a"] * 40 + ["b"] * 40 + ["tiny"] * 10)
    _write_export(tmp_path / "exp", M, genes, pops)
    cc.from_export(_args(export=str(tmp_path / "exp"), outdir=str(tmp_path / "out")))
    C, G = d13.load_centroids(tmp_path / "out", "population")
    assert list(C.columns) == ["a", "b"] and "tiny" not in C.columns and "g0" not in C.index
    keep = [i for i, g in enumerate(genes) if g != "g0"]
    norm = np.log1p(M / M.sum(axis=1, keepdims=True) * 1e4)   # depth is the whole library
    np.testing.assert_allclose(C["a"].to_numpy(), norm[pops == "a"][:, keep].mean(axis=0), rtol=1e-9)
    assert G.set_index("group").loc["b", "n_cells"] == 40


def test_auto_depth_pins_every_population_to_the_shallowest(tmp_path):
    rng = np.random.default_rng(3)
    M = np.vstack([rng.poisson(1.0, size=(40, 400)), rng.poisson(5.0, size=(40, 400))])
    _write_export(tmp_path / "exp", M, [f"g{i}" for i in range(400)], ["lo"] * 40 + ["hi"] * 40)
    cc.from_export(_args(export=str(tmp_path / "exp"), outdir=str(tmp_path / "out"), downsample="auto"))
    G = pd.read_csv(tmp_path / "out" / "groups_population.csv").set_index("group")
    assert G.loc["hi", "median_umi_before"] > 4 * G.loc["lo", "median_umi_before"]
    assert abs(G.loc["hi", "median_umi_after"] - G.loc["lo", "median_umi_before"]) < 25
    assert abs(G.loc["lo", "median_umi_after"] - G.loc["lo", "median_umi_before"]) < 25


def test_h5ad_centroids_use_raw_counts_symbols_and_drop_thin_groups(tmp_path):
    ad = pytest.importorskip("anndata")
    rng = np.random.default_rng(4)
    X = rng.poisson(2.0, size=(150, 30)).astype(np.float32)
    obs = pd.DataFrame({"celltype": ["AT2"] * 60 + ["AT1"] * 60 + ["AT1"] * 30,
                        "donor": ["d1"] * 120 + ["d2"] * 25 + ["d3"] * 5},
                       index=[f"c{i}" for i in range(150)])
    var = pd.DataFrame({"feature_name": [f"SYM{i}" for i in range(30)]}, index=[f"ENSG{i}" for i in range(30)])
    a = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=var)
    a.raw = a.copy()
    a.X = sp.csr_matrix(np.log1p(X))                           # .X is normalised; .raw has the counts
    a.write_h5ad(tmp_path / "atlas.h5ad")
    cc.from_h5ad(_args(h5ad=str(tmp_path / "atlas.h5ad"), outdir=str(tmp_path / "out")))
    C, G = d13.load_centroids(tmp_path / "out", "celltype_donor")
    assert sorted(C.columns) == ["AT1|d1", "AT1|d2", "AT2|d1"]  # AT1|d3 has 5 cells
    assert C.index[0] == "SYM0"
    norm = np.log1p(X / X.sum(axis=1, keepdims=True) * 1e4)
    np.testing.assert_allclose(C["AT1|d2"].to_numpy(), norm[120:145].mean(axis=0), rtol=1e-5)
    assert set(G.columns) >= {"group", "n_cells", "celltype", "donor"}
    with pytest.raises(SystemExit, match="Columns present"):
        cc.from_h5ad(_args(h5ad=str(tmp_path / "atlas.h5ad"), groups="celltype+nope", outdir=str(tmp_path / "o2")))


def _atlas(n_donors=8, n_genes=400, seed=5):
    """Centroids with a planted AT1 programme and a different Basal one."""
    rng = np.random.default_rng(seed)
    at1, basal = np.zeros(n_genes), np.zeros(n_genes)
    at1[:60] = 2.0; basal[200:260] = 2.0
    cols, groups = {}, []
    for d in range(n_donors):
        base = rng.normal(0, 1, n_genes)                       # donor effect, cancels within donor
        for t, shift in (("AT2", 0), ("AT1", at1), ("Basal", basal), ("Other", rng.normal(0, 1, n_genes))):
            cols[f"{t}|d{d}"] = base + shift + rng.normal(0, 0.3, n_genes)
            groups.append(dict(group=f"{t}|d{d}", n_cells=50, celltype=t, donor=f"d{d}"))
    return pd.DataFrame(cols), pd.DataFrame(groups), at1, basal


def test_primary_row_recovers_a_planted_programme_and_rejects_the_wrong_one():
    P, Pg, _, _ = _atlas()
    df = d25.primary_row(P, Pg, "AT2", "AT1", "donor", "celltype")
    s = d25.summarise(df, "cosine_specific"); s = s[s.gene_space == "all_shared"].set_index("destination")
    assert s.loc["AT1", "n_donors"] == 8
    assert s.loc["AT1", "median"] > 0.8
    assert s.loc["Basal", "median"] < 0.2
    assert s.loc["Basal", "target_higher_share"] == 1.0
    assert df.n_donors_in_arrow.eq(7).all()                    # the held-out donor is not in its own arrow


def test_engineered_movement_along_the_planted_programme_scores_on_that_arrow():
    P, Pg, at1, basal = _atlas()
    axes, _, _ = d13.build_axes(P, Pg, "AT2", "donor", "celltype")
    rng = np.random.default_rng(6)
    start = rng.normal(0, 1, len(at1))
    moves = {"right": 0.5 * at1 + rng.normal(0, 0.2, len(at1)), "wrong": 0.5 * basal + rng.normal(0, 0.2, len(at1))}
    tab = d13.axis_table(axes, moves, d13.gene_spaces(axes))
    t = tab[tab.gene_space == "all_shared"].pivot(index="movement", columns="axis", values="cosine_specific")
    assert t.loc["right"].idxmax() == "AT1" and t.loc["wrong"].idxmax() == "Basal"


def test_profile_scores_one_real_destination_on_every_arrow_and_keeps_excluded_donors_out():
    P, Pg, _, _ = _atlas()
    pf = d25.profile(P, Pg, "AT2", "AT1", "donor", "celltype", arrow_exclude=("d0", "d1"))
    a = pf[pf.gene_space == "all_shared"]
    assert set(a.arrow) == {"AT1", "Basal", "Other"} and a.donor.nunique() == 8
    own = a[a.is_own].set_index("donor")
    assert (own.cosine_specific > 0.7).all()                                   # real AT1 lines up with the AT1 arrow
    assert (own.cosine_specific > a[a.arrow == "Basal"].set_index("donor").cosine_specific + 0.5).all()   # and far less with an unrelated one
    assert not own.loc["d0", "in_arrows"] and own.loc["d5", "in_arrows"]
    assert own.loc["d0", "n_donors_in_arrow"] == 6                             # d0, d1 excluded: all six others build the arrow
    assert own.loc["d5", "n_donors_in_arrow"] == 5                             # d5 held out of its own arrow
