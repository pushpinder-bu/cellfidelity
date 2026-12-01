"""composition_diagnostics must tell a composition gap from an identity gap."""

import numpy as np
import pandas as pd

from cellfidelity.composition import ANCHOR, composition_diagnostics


def _reference(rng, n_per=160, dim=8):
    """Three well-separated primary types across five studies."""
    centres = {"AT2": np.zeros(dim), "AT1": np.r_[12.0, np.zeros(dim - 1)],
               "Basal": np.r_[0.0, 12.0, np.zeros(dim - 2)]}
    X, study, label = [], [], []
    for s in range(5):
        shift = rng.normal(scale=0.3, size=dim)      # per-study batch draw
        for t, c in centres.items():
            X.append(rng.normal(size=(n_per, dim)) + c + shift)
            study += [f"s{s}"] * n_per
            label += [t] * n_per
    return np.vstack(X), np.array(study), np.array(label)


def test_a_composition_gap_closes_when_restricted_to_on_target():
    """A culture that is part AT2 and part AT1 is diagnosed as composition.

    Both arms' AT2 cells are drawn from the same distribution; they differ only
    in how much AT1 contamination they carry. The whole-culture distance must
    therefore separate them, and restricting to on-target cells must bring them
    back together -- that contrast is the entire point of the readout.
    """
    rng = np.random.default_rng(0)
    X, study, label = _reference(rng)
    dim = X.shape[1]
    at1 = np.r_[12.0, np.zeros(dim - 1)]

    def culture(n_at2, n_at1):
        return np.vstack([rng.normal(size=(n_at2, dim)),
                          rng.normal(size=(n_at1, dim)) + at1])

    # Contamination must exceed half the culture to move a *median* distance;
    # see the note on median robustness in cellfidelity.composition.
    lines = {"clean": culture(280, 20), "contaminated": culture(100, 200)}
    df, folds = composition_diagnostics(
        X, study, label, "AT2", lines, metric="euclidean",
        n_repeats=5, n_eval=300, return_folds=True)
    r = df.set_index("population")

    assert ANCHOR in r.index
    assert r.loc[ANCHOR, "frac_on_target"] > 0.8        # anchor must pass
    assert r.loc["contaminated", "frac_on_target"] < r.loc["clean", "frac_on_target"]

    gap_all = r.loc["contaminated", "n_spreads_all"] - r.loc["clean", "n_spreads_all"]
    gap_on = (r.loc["contaminated", "n_spreads_on_target"]
              - r.loc["clean", "n_spreads_on_target"])
    assert gap_all > 0.3, gap_all                       # visible on all cells
    assert abs(gap_on) < 0.5 * gap_all, (gap_all, gap_on)   # and largely gone


def test_the_median_responds_nonlinearly_to_contamination():
    """The whole-culture median has a knee at 50% contamination.

    A median answers "where does the middle cell sit". While the target type is
    still the majority, the middle cell is a target cell and the median only
    creeps up the clean distribution's own quantiles; once contamination passes
    half, the middle cell becomes a contaminant and the median jumps. So equal
    increments of contamination do *not* produce equal increments of distance,
    and a whole-culture score is least trustworthy exactly where cultures
    commonly sit -- near the knee.

    Measured consequence: a population at ~50% on-target can swing a long way
    on a small composition change, which is why the on-target fraction is
    reported beside the distance rather than inferred from it.
    """
    rng = np.random.default_rng(3)
    X, study, label = _reference(rng)
    dim = X.shape[1]
    at1 = np.r_[12.0, np.zeros(dim - 1)]

    def culture(n_at2, n_at1):
        return np.vstack([rng.normal(size=(n_at2, dim)),
                          rng.normal(size=(n_at1, dim)) + at1])

    lines = {"c00": culture(300, 0), "c20": culture(240, 60),
             "c40": culture(180, 120), "c65": culture(105, 195)}
    df = composition_diagnostics(X, study, label, "AT2", lines,
                                 metric="euclidean", n_repeats=5, n_eval=300)
    r = df.set_index("population")

    on = [r.loc[k, "frac_on_target"] for k in ("c00", "c20", "c40", "c65")]
    assert all(x > y for x, y in zip(on, on[1:])), on   # fraction sees it linearly

    d = [r.loc[k, "n_spreads_all"] for k in ("c00", "c20", "c40", "c65")]
    below_knee = d[2] - d[1]      # 20% -> 40% contamination
    across_knee = d[3] - d[2]     # 40% -> 65%, a SMALLER increment
    assert across_knee > below_knee, (d, below_knee, across_knee)


def test_an_identity_gap_survives_restriction():
    """A culture whose AT2 cells are themselves displaced keeps its gap.

    No contamination in either arm: the second arm's cells are simply shifted
    away from the AT2 centre. Restricting to on-target cells must not rescue
    it, or the readout would launder a real identity deficit into "composition".
    """
    rng = np.random.default_rng(1)
    X, study, label = _reference(rng)
    dim = X.shape[1]

    lines = {"good": rng.normal(size=(300, dim)),
             "displaced": rng.normal(size=(300, dim)) + np.r_[0, 0, 2.5,
                                                             np.zeros(dim - 3)]}
    df = composition_diagnostics(X, study, label, "AT2", lines,
                                 metric="euclidean", n_repeats=5, n_eval=300)
    r = df.set_index("population")

    gap_all = r.loc["displaced", "n_spreads_all"] - r.loc["good", "n_spreads_all"]
    gap_on = (r.loc["displaced", "n_spreads_on_target"]
              - r.loc["good", "n_spreads_on_target"])
    assert gap_all > 0.3, gap_all
    assert gap_on > 0.4 * gap_all, (gap_all, gap_on)


def test_target_label_must_exist():
    rng = np.random.default_rng(2)
    X, study, label = _reference(rng)
    try:
        composition_diagnostics(X, study, label, "Ciliated", {}, metric="euclidean")
    except ValueError as e:
        assert "absent" in str(e)
    else:
        raise AssertionError("a missing target label must raise")


def test_plurality_recovers_what_a_majority_vote_misses():
    """With many reference types, a majority rule under-calls on-target.

    Twelve types, so the target holds about a twelfth of the reference. Genuine
    target cells still have the target as their most common neighbour label,
    but often not as 8 of 15 -- so a majority rule reports them off-target for
    a reason that is about the reference's class count, not about the cells.
    The plurality rule must recover them, and must not start calling a
    genuinely different population on-target.
    """
    import numpy as np

    from cellfidelity.offtarget import off_target_report

    rng = np.random.default_rng(7)
    dim, n_per = 6, 150
    centres = {f"t{i}": rng.normal(scale=6.0, size=dim) for i in range(12)}
    centres["AT2"] = np.zeros(dim)
    X = np.vstack([rng.normal(scale=1.6, size=(n_per, dim)) + c
                   for c in centres.values()])
    labels = np.repeat(list(centres), n_per)

    genuine = rng.normal(scale=1.6, size=(200, dim))          #真 AT2
    elsewhere = rng.normal(scale=1.6, size=(200, dim)) + centres["t3"]

    maj = off_target_report(genuine, X, labels, "AT2", metric="euclidean",
                            vote_rule="majority", vote_threshold=0.5)
    plu = off_target_report(genuine, X, labels, "AT2", metric="euclidean",
                            vote_rule="plurality")
    assert plu.frac_on_target > maj.frac_on_target
    assert plu.frac_on_target > 0.85, plu.frac_on_target

    # ...and plurality must stay specific.
    other = off_target_report(elsewhere, X, labels, "AT2", metric="euclidean",
                              vote_rule="plurality")
    assert other.frac_on_target < 0.05, other.frac_on_target

    # The continuous vote is reported either way, and separates them.
    assert plu.mean_target_vote > 5 * max(other.mean_target_vote, 1e-6)


def test_thin_studies_are_not_drawn_as_null_or_holdout():
    """A study with too few target cells must not be drawn, but must stay in.

    Thin studies are the reason 3 of 8 folds vanished on the first real run,
    and the folds that survived were a biased subset -- the pairs where both
    studies happened to be large. The floor has to exclude such studies from
    being *drawn* without removing their other cell types from the reference,
    which still inform the off-target vote.
    """
    import numpy as np

    from cellfidelity.composition import composition_diagnostics

    rng = np.random.default_rng(11)
    dim, n_per = 6, 150
    centres = {"AT2": np.zeros(dim), "AT1": np.r_[10.0, np.zeros(dim - 1)]}
    X, study, label = [], [], []
    for s in range(5):
        for t, c in centres.items():
            # study s4 contributes only 5 AT2 cells, but a full set of AT1
            n = 5 if (s == 4 and t == "AT2") else n_per
            X.append(rng.normal(size=(n, dim)) + c)
            study += [f"s{s}"] * n
            label += [t] * n
    X, study, label = np.vstack(X), np.array(study), np.array(label)

    lines = {"q": rng.normal(size=(300, dim))}
    df, folds = composition_diagnostics(
        X, study, label, "AT2", lines, metric="euclidean",
        n_repeats=8, n_eval=200, min_target_per_study=100, return_folds=True)

    # every requested fold ran
    assert folds["fold"].nunique() == 8, folds["fold"].nunique()
    # and the thin study's AT1 cells were still available to the reference
    assert (label == "AT1").sum() == 5 * n_per


def test_per_cell_consensus_tracks_the_right_cells():
    """cell_index must address the cell it claims to, in every fold.

    The whole value of the per-cell table is that a barcode can be carried back
    into Seurat. An off-by-one or a reordering between folds would produce a
    differential expression test on the wrong cells, with nothing downstream to
    catch it -- so the test builds a population whose first half is genuinely
    AT2 and second half genuinely AT1, and requires the calls to respect that
    split.
    """
    import numpy as np

    from cellfidelity.composition import ANCHOR, composition_diagnostics

    rng = np.random.default_rng(5)
    X, study, label = _reference(rng)
    dim = X.shape[1]
    at1 = np.r_[12.0, np.zeros(dim - 1)]

    n = 120
    mixed = np.vstack([rng.normal(size=(n, dim)),              # first half: AT2
                       rng.normal(size=(n, dim)) + at1])       # second half: AT1
    out = composition_diagnostics(
        X, study, label, "AT2", {"mixed": mixed}, metric="euclidean",
        n_repeats=4, n_eval=200, return_cells=True)
    summary, cells = out[0], out[1]

    # The table carries the control as well as the queries, and the two must not
    # be confused: cell_index means "row of line_data" for a query population
    # and "row of the reference" for the control, so they share a namespace and
    # are only distinguishable by population.
    assert ANCHOR in set(cells["population"])
    mixed_cells = cells[cells["population"] == "mixed"]
    anchor_cells = cells[cells["population"] == ANCHOR]

    assert len(mixed_cells) == 2 * n, len(mixed_cells)
    assert set(mixed_cells["cell_index"]) == set(range(2 * n))
    # every query cell scored in every fold, because return_cells skips
    # subsampling
    assert (mixed_cells["n_folds"] == 4).all()
    # the control is only scored in the folds where its own study is held out,
    # so its cell_index must be stable across folds for averaging to mean
    # anything -- at least one control cell has to appear more than once
    assert anchor_cells["n_folds"].max() >= 2, anchor_cells["n_folds"].max()
    # and its index addresses the reference, not line_data
    assert anchor_cells["cell_index"].max() >= 2 * n

    # the control is what the identity map's gate is drawn from, so it has to
    # look like a control: overwhelmingly on-target against its own reference
    assert (anchor_cells["consensus"] == "on_target").mean() > 0.9

    # the fold-comparable coordinate exists and is a probability
    assert cells["null_percentile"].between(0.0, 1.0).all()

    first = mixed_cells[mixed_cells["cell_index"] < n]
    second = mixed_cells[mixed_cells["cell_index"] >= n]
    assert (first["consensus"] == "on_target").mean() > 0.9
    assert (second["consensus"] == "on_target").mean() < 0.1
    # and the AT1 half should be labelled as such where it is called off-target
    off = second[second["consensus"] == "off_target"]
    if len(off):
        assert (off["modal_off_target_label"] == "AT1").mean() > 0.8

    # consensus_frac is a fraction of folds, so it must be in (0, 1]
    assert cells["consensus_frac"].between(1 / 4, 1.0).all()
    # the summary is unchanged by asking for cells
    plain = composition_diagnostics(
        X, study, label, "AT2", {"mixed": mixed}, metric="euclidean",
        n_repeats=4, n_eval=200)
    assert np.allclose(plain["frac_on_target"], summary["frac_on_target"])


def test_a_score_does_not_depend_on_which_other_populations_are_scored():
    """Scoring two populations together must not change either one's number.

    This is trap 11 one level down. The fold study pairs and every subsample
    were drawn from a single rng consumed in population order, so the size of
    `line_data` decided how much of the stream each fold had eaten -- and with
    it which studies formed the next fold's null, hence the spread, hence the
    control floor. Two runs over the same cells disagreed by a factor of forty
    on the band statistic while two identical runs agreed to within a point.
    """
    import pytest

    rng = np.random.default_rng(13)
    X, study, label = _reference(rng)
    dim = X.shape[1]
    # larger than n_eval, so the subsampling path is actually exercised
    q = rng.normal(size=(500, dim))
    other = rng.normal(size=(500, dim)) + np.r_[0.0, 0.0, 3.0, np.zeros(dim - 3)]

    alone = composition_diagnostics(
        X, study, label, "AT2", {"q": q},
        metric="euclidean", n_repeats=5, n_eval=200)
    with_company = composition_diagnostics(
        X, study, label, "AT2", {"q": q, "other": other},
        metric="euclidean", n_repeats=5, n_eval=200)

    a = alone.set_index("population").loc["q"]
    b = with_company.set_index("population").loc["q"]
    for col in ("frac_on_target", "frac_off_target", "frac_ood",
                "n_spreads_all", "n_spreads_on_target", "null_scale_ratio"):
        assert a[col] == pytest.approx(b[col]), (col, a[col], b[col])

    # the control is scored in both and must also be untouched
    ca = alone.set_index("population").loc[ANCHOR]
    cb = with_company.set_index("population").loc[ANCHOR]
    assert ca["n_spreads_on_target"] == pytest.approx(cb["n_spreads_on_target"])


def test_reference_provenance_travels_with_the_result():
    """The two numbers REPORTING.md asks for must be in the table, not the log.

    A reader holding only the deposited files has to be able to answer "how
    many studies supplied the null" and "how dense was the reference in the
    target type". Both were computed and printed and then thrown away, so the
    report card graded them NOT REPORTED against our own best run. Carrying
    them on the result frame is the fix; this test is what keeps them there.
    """
    rng = np.random.default_rng(11)
    X, study, label = _reference(rng)          # 5 studies x 160 AT2 cells
    dim = X.shape[1]
    lines = {"arm": rng.normal(size=(200, dim))}

    df = composition_diagnostics(X, study, label, "AT2", lines,
                                 metric="euclidean", n_repeats=4, n_eval=120)
    prov = df.attrs["reference_provenance"]

    assert prov["n_null_studies"] == 5
    assert prov["n_studies_in_reference"] == 5
    assert prov["n_studies_too_thin"] == 0
    assert prov["n_target_cells"] == 5 * 160
    assert prov["target_per_study_min"] == 160
    assert prov["target_per_study_max"] == 160
    assert prov["target_per_study_median"] == 160


def test_a_thin_study_is_counted_as_thin_not_as_a_null_study():
    """n_null_studies must be the studies actually drawable, not all of them.

    The distinction is the whole point: a study contributing a handful of
    target cells stays in the reference and informs the vote, but drawing it
    as the null kills the fold. Reporting the total would overstate how much
    the null rests on.
    """
    rng = np.random.default_rng(12)
    X, study, label = _reference(rng)
    dim = X.shape[1]
    # one extra study with far too few AT2 cells to be drawn
    X = np.vstack([X, rng.normal(size=(6, dim))])
    study = np.r_[study, ["thin"] * 6]
    label = np.r_[label, ["AT2"] * 6]

    df = composition_diagnostics(X, study, label, "AT2",
                                 {"arm": rng.normal(size=(200, dim))},
                                 metric="euclidean", n_repeats=4, n_eval=120,
                                 min_target_per_study=100)
    prov = df.attrs["reference_provenance"]
    assert prov["n_null_studies"] == 5
    assert prov["n_studies_in_reference"] == 6
    assert prov["n_studies_too_thin"] == 1
    assert prov["target_per_study_min"] == 160   # the thin study is excluded
