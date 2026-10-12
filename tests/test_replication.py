

def test_distance_diagnostics_flags_a_saturated_population():
    """A population far outside the null must be flagged, not just scored low.

    Two queries are built: one drawn from the same distribution as the
    reference, one displaced far enough that every cell sits beyond every null
    cell. The percentile cannot tell the second from a merely-distant
    population -- that is the whole point -- so the diagnostic has to report
    frac_beyond_null and n_spreads, and it must rank the far one above the near
    one even though both scores are on the floor.
    """
    import numpy as np

    from cellfidelity.replication import distance_diagnostics

    rng = np.random.default_rng(0)
    n_per, dim = 200, 10
    X = rng.normal(size=(5 * n_per, dim))
    study = np.repeat([f"s{i}" for i in range(5)], n_per)

    near = rng.normal(size=(n_per, dim))                 # same distribution
    far = rng.normal(size=(n_per, dim)) + 40.0           # far outside the null

    df = distance_diagnostics(X, study, {"near": near, "far": far},
                              metric="euclidean", n_repeats=4, n_eval=100)

    row = df.set_index("population")
    assert bool(row.loc["far", "saturated"])
    assert not bool(row.loc["near", "saturated"])
    assert row.loc["far", "frac_beyond_null"] > 0.99
    # The anchor is measured on the same folds and must not look displaced.
    assert abs(row.loc["primary (held out)", "n_spreads"]) < 1.0
    # n_spreads must still separate what the percentile has flattened.
    assert row.loc["far", "n_spreads"] > row.loc["near", "n_spreads"]


def test_a_degenerate_null_scale_is_flagged(capsys):
    """A near-zero null width makes n_spreads meaningless; say so.

    Measured on UCE embeddings: primary AT2 cells sit so close together that the
    null's 10-90% width was ~6% of its median, and dividing by it gave the
    ANCHOR n_spreads 1.68 +/- 7.19 -- an SD four times the estimate. The number
    looks like a measurement and is not one, so the degeneracy has to be
    reported rather than left for the reader to infer from a large SD.
    """
    import numpy as np

    from cellfidelity.replication import distance_diagnostics

    rng = np.random.default_rng(0)
    n_per, dim = 150, 6
    # Each study is a tight cluster, and the clusters sit far apart. Every
    # null cell is then at nearly the same large distance from the reference
    # (made of the other studies), so the null's median is big while its
    # 10-90% width is almost nothing -- exactly the UCE geometry.
    centres = rng.normal(size=(5, dim))
    centres /= np.linalg.norm(centres, axis=1, keepdims=True)
    centres *= 50.0
    X = np.vstack([rng.normal(scale=1e-3, size=(n_per, dim)) + c for c in centres])
    study = np.repeat([f"s{i}" for i in range(5)], n_per)
    q = {"q": rng.normal(scale=1e-3, size=(120, dim)) + centres[0]}

    df = distance_diagnostics(X, study, q, metric="euclidean",
                              n_repeats=4, n_eval=100)
    assert "null_scale_ratio" in df.columns
    assert df["null_scale_ratio"].iloc[0] < 0.10, df["null_scale_ratio"].iloc[0]
    assert "not interpretable" in capsys.readouterr().out
