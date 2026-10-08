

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
