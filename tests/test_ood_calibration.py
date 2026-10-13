"""The no-match rule is calibrated on one cell type and applied to all of them.

These tests ask whether `ood_type_calibration` can tell a type the threshold is
fair to from one it is not. If it cannot, the check is decorative and the OOD
fractions in the composition report keep an unexamined assumption underneath
them.
"""

import numpy as np

from cellfidelity.ood_calibration import ood_type_calibration


def _reference(rng, n_per=200, dim=8, scattered_sd=4.0):
    """Four primary types across six studies; one of them deliberately diffuse.

    `Tight` types get unit variance around their centre. `Scattered` gets
    ``scattered_sd`` times that, which is the thing under test: a type whose
    cells are genuinely more spread out, with no error in their annotation and
    nothing wrong with the cells.
    """
    centres = {"AT2": np.zeros(dim),
               "AT1": np.r_[14.0, np.zeros(dim - 1)],
               "Basal": np.r_[0.0, 14.0, np.zeros(dim - 2)],
               "Scattered": np.r_[0.0, 0.0, 14.0, np.zeros(dim - 3)]}
    X, study, label = [], [], []
    for s in range(6):
        shift = rng.normal(scale=0.3, size=dim)
        for t, c in centres.items():
            sd = scattered_sd if t == "Scattered" else 1.0
            X.append(rng.normal(scale=sd, size=(n_per, dim)) + c + shift)
            study += [f"s{s}"] * n_per
            label += [t] * n_per
    return np.vstack(X), np.array(study), np.array(label)


def test_the_target_type_comes_out_at_the_nominal_rate():
    """The positive control. If this fails nothing else in the table is readable.

    Held-out primary cells of the target type are, by construction, the
    population the threshold was calibrated to exclude 1% of. They are scored
    from the *second* held-out study, never the null study, so the number is a
    measurement rather than a tautology -- which is exactly why it can fail.
    """
    rng = np.random.default_rng(0)
    X, study, label = _reference(rng)
    df = ood_type_calibration(X, study, label, "AT2", metric="euclidean",
                              n_repeats=6, n_eval=300, random_state=0)
    target = df[df["is_target"]]
    assert len(target) == 1
    rate = float(target["frac_ood"].iloc[0])
    assert rate < 0.06, f"target OOD rate {rate:.1%} is far above nominal 1%"


def test_a_diffuse_type_is_flagged_and_a_tight_one_is_not():
    """The whole point: separate "unmatched" from "heterogeneous".

    `Scattered` cells are real, correctly labelled, and present in the
    reference. They are simply more spread out, so their distance to their own
    neighbours is larger -- and under a threshold calibrated on a tight type
    they are called "no match". A check that cannot see this cannot defend the
    OOD fraction reported for an engineered population.
    """
    rng = np.random.default_rng(1)
    X, study, label = _reference(rng)
    df = ood_type_calibration(X, study, label, "AT2", metric="euclidean",
                              n_repeats=6, n_eval=300, random_state=0)
    rate = dict(zip(df["cell_type"], df["frac_ood"]))

    assert rate["Scattered"] > 0.05, rate
    assert rate["Scattered"] > 5 * max(rate["AT1"], rate["Basal"]), rate
    # the well-behaved types stay near nominal, or the check is just reporting
    # that everything looks unmatched
    assert rate["AT1"] < 0.05 and rate["Basal"] < 0.05, rate


def test_labels_are_recalled_and_the_on_target_gate_is_specific():
    """Two claims the composition report makes implicitly, measured explicitly.

    `off-target: X` is only a name if a real X is labelled X. And the on-target
    fraction quoted for an engineered population is only about the target type
    if real cells of other types do not pass the gate.
    """
    rng = np.random.default_rng(2)
    X, study, label = _reference(rng, scattered_sd=1.0)   # all types tight
    df = ood_type_calibration(X, study, label, "AT2", metric="euclidean",
                              n_repeats=6, n_eval=300, random_state=0)

    other = df[~df["is_target"]]
    assert (other["label_recall"] > 0.8).all(), other[["cell_type", "label_recall"]]
    assert (other["frac_called_target"] < 0.05).all(), \
        other[["cell_type", "frac_called_target"]]
    # and the target's own on-target rate is high, which is what makes the
    # others' being low meaningful rather than a gate that rejects everything
    assert float(df.loc[df["is_target"], "frac_called_target"].iloc[0]) > 0.8


def test_the_null_study_is_never_scored_against_its_own_threshold():
    """Guard against the tautology the design note warns about.

    If the target type's query cells came from the null study, the target rate
    would be pinned at nominal whatever the data did, and the positive control
    above would prove nothing. One study's AT2 cells are pushed far away; the
    target's OOD rate must then be high in the folds where that study is the
    *held-out* one and unremarkable where it is the *null*. Averaging over
    folds hides this, so the per-fold table is what is checked.
    """
    rng = np.random.default_rng(3)
    X, study, label = _reference(rng)
    moved = X.copy()
    m = (study == "s5") & (label == "AT2")
    moved[m] = moved[m] + 30.0

    _, folds = ood_type_calibration(moved, study, label, "AT2",
                                    metric="euclidean", n_repeats=24,
                                    n_eval=300, random_state=7,
                                    return_folds=True)
    tgt = folds[folds["is_target"]]
    assert (tgt["null_study"] != tgt["held_study"]).all()

    as_held = tgt.loc[tgt["held_study"] == "s5", "frac_ood"]
    as_null = tgt.loc[tgt["null_study"] == "s5", "frac_ood"]
    assert len(as_held) and len(as_null), (len(as_held), len(as_null))
    # Held out: its displaced cells are the queries, so they are unmatched.
    assert as_held.min() > 0.5, as_held.tolist()
    # The null: its cells define the threshold and are never queried, so the
    # queries are some other study's ordinary AT2 cells.
    assert as_null.max() < 0.5, as_null.tolist()
