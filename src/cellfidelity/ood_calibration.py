"""Is the out-of-distribution rule type-neutral, or does it punish heterogeneity?

The question
------------
`composition.composition_diagnostics` calls a query cell **OOD** when its mean
distance to the multi-type primary reference exceeds the 99th percentile of the
distances achieved by genuine primary cells *of the target type* from a held-out
study. That threshold is calibrated, per fold, against real cells -- which is
what makes "no match" mean something rather than being a chosen number.

But the null is built from one cell type and the rule is applied to every cell.
If primary basal cells are intrinsically more scattered in this reference than
primary AT2 cells are, then a genuinely basal-like engineered cell clears the
AT2-calibrated line not because it matches nothing, but because basal cells are
heterogeneous. The readout would then say *matches nothing* where the truth is
*matches something variable*, and the OOD fraction would be partly a statement
about the reference's internal structure rather than about the engineered cells.

Measured instance that makes this worth checking: in the SFTPC I73T run,
25-34% of engineered cells were OOD and the off-target cells that were *not*
OOD went overwhelmingly to `Basal`. If `Basal` is the type the threshold is
unfair to, some unknown part of that 25-34% is misattributed.

The test
--------
Take held-out primary cells -- real cells, correct labels, from studies the
reference has never seen -- of **every** annotated type, and push them through
the identical rule with the threshold fixed by the target type's null, exactly
as the composition diagnostic does it. Then per type:

``frac_ood``
    How often a real primary cell of type T is called "matches nothing".
    Nominally ``1 - ood_quantile`` for the target type, by construction. Any
    other type materially above that is a type the threshold is unfair to.

``label_recall``
    Among the non-OOD cells of type T, how often the plurality neighbour label
    *is* T. This asks a different and equally load-bearing question: when the
    composition report says `off-target: Basal`, is that a name worth trusting?
    A low recall means off-target labels are a direction, not an identification.

``frac_called_target``
    How often a real primary cell of type T is called **on-target** for the
    target type. This is the false-positive rate of the on-target gate, and it
    is the one number here that flatters nobody: the on-target fraction
    reported for an engineered population includes whatever this rate lets
    through.

Two details that decide whether the answer means anything
---------------------------------------------------------
**Where the query cells come from.** Both held-out studies supply query cells
for the non-target types. Neither study is in the reference, so neither is
circular for a type other than the target. For the target type itself only the
*second* held-out study is used, because the first one **is** the null --
scoring the null against its own threshold would return the nominal rate by
construction and prove nothing.

**The folds mirror, rather than replay, the composition run.** Study pairs are
drawn the same way with the same floors, but the random draws are this
function's own. The question is about the distribution of per-type OOD rates
under this rule, not about reproducing one run's fold assignments, and binding
the two together would make each harder to read.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from cellfidelity.metrics import knn_distance
from cellfidelity.offtarget import off_target_report

__all__ = ["ood_type_calibration"]


def ood_type_calibration(
    reference_counts_or_X: np.ndarray,
    reference_study: np.ndarray,
    reference_label: np.ndarray,
    target_label: str,
    *,
    embedder_factory=None,
    metric: str = "cosine",
    n_repeats: int = 8,
    k: int = 15,
    n_null: int = 500,
    n_eval: int = 800,
    ood_quantile: float = 0.99,
    vote_threshold: float = 0.5,
    vote_rule: str = "plurality",
    min_target_per_study: int = 100,
    min_query_cells: int = 30,
    random_state: int = 0,
    return_folds: bool = False,
):
    """Per-type OOD rate and label recall for held-out primary cells.

    Every parameter that changes the rule is shared with
    :func:`cellfidelity.composition.composition_diagnostics` and must be passed
    the same value, or this is a calibration of a different rule than the one
    being calibrated. ``ood_quantile``, ``k``, ``metric``, ``vote_rule`` and the
    reference construction are the ones that matter.

    Returns
    -------
    pd.DataFrame
        One row per cell type, optionally followed by the per-fold table.
    """
    A = np.asarray(reference_counts_or_X)
    study = np.asarray(reference_study)
    label = np.asarray(reference_label).astype(str)
    if not (len(A) == len(study) == len(label)):
        raise ValueError("reference arrays must have equal length")
    if target_label not in set(label):
        raise ValueError(f"target_label {target_label!r} absent from reference_label")

    rng = np.random.default_rng(random_state)

    per_study = pd.Series(study[label == target_label]).value_counts()
    studies = np.asarray(sorted(per_study[per_study >= min_target_per_study].index))
    if len(studies) < 3:
        raise ValueError(
            f"need >= 3 studies with >= {min_target_per_study} {target_label!r} "
            f"cells, got {len(studies)}")
    print(f"  {len(studies)} studies usable for folds; "
          f"{len(np.unique(label))} cell types to check")

    def _sub(M: np.ndarray, n: int) -> np.ndarray:
        return M if len(M) <= n else M[rng.choice(len(M), size=n, replace=False)]

    rows: list[dict] = []
    n_null_used: list[int] = []
    skipped: dict[str, int] = {}

    def _skip(reason: str) -> None:
        skipped[reason] = skipped.get(reason, 0) + 1

    for fold in range(n_repeats):
        i, j = rng.choice(studies, size=2, replace=False)
        ref_mask = (study != i) & (study != j)
        null_mask = (study == i) & (label == target_label)
        if ref_mask.sum() < k or null_mask.sum() < k:
            _skip("reference or null too thin")
            continue

        if embedder_factory is not None:
            emb = embedder_factory().fit(A[ref_mask])
            X_ref, m = emb.transform(A[ref_mask]), emb.metric
            tf = emb.transform
        else:
            X_ref, m, tf = A[ref_mask], metric, np.asarray
        lab_ref = label[ref_mask]
        if target_label not in set(lab_ref):
            _skip("target absent from fold reference")
            continue

        # The threshold, built exactly as composition_diagnostics builds it:
        # the target type's own cells from the null study, against the
        # multi-type reference.
        null_X = _sub(tf(A[null_mask]), n_null)
        d_null = knn_distance(null_X, X_ref, k=k, metric=m)
        n_null_used.append(len(d_null))

        for t in np.unique(lab_ref):
            # Query cells: held-out studies only. For the target type the null
            # study is excluded -- it defines the threshold, so scoring it here
            # would return the nominal rate by construction.
            if t == target_label:
                q_mask = (study == j) & (label == t)
            else:
                q_mask = ((study == i) | (study == j)) & (label == t)
            if q_mask.sum() < min_query_cells:
                continue

            Xq = _sub(tf(A[q_mask]), n_eval)
            r = off_target_report(
                Xq, X_ref, lab_ref, target_label, d_null=d_null,
                ood_quantile=ood_quantile, k=k, metric=m,
                vote_threshold=vote_threshold, vote_rule=vote_rule)
            pc = r.per_cell
            not_ood = (pc["call"] != "ood").to_numpy()
            rows.append({
                "fold": fold,
                # Which study played which role. Recorded because the one way
                # this check can quietly become a tautology is for the null
                # study's own cells to be scored against the threshold they
                # define, and without these columns that is invisible.
                "null_study": str(i),
                "held_study": str(j),
                "cell_type": str(t),
                "is_target": bool(t == target_label),
                "n_cells": int(r.n_cells),
                # Reference cells of THIS type in THIS fold. The OOD statistic
                # is a k-NN distance, and a k-NN distance depends on how dense
                # the reference is where the cell sits. The target type is
                # capped far higher than every other type (800 vs 100 per study
                # by default, for reasons in DESIGN trap 4), so the threshold is
                # calibrated in a dense region and applied in sparse ones.
                # Recording this is what makes that confound visible in the
                # table instead of being inferred from the caps.
                "n_ref_cells": int((lab_ref == t).sum()),
                "frac_ood": float(r.frac_ood),
                "frac_called_target": float(r.frac_on_target),
                # Among the cells the rule was willing to name, how often it
                # named them correctly. NaN when it named none of them.
                "label_recall": (
                    float((pc.loc[not_ood, "majority_label"] == str(t)).mean())
                    if not_ood.any() else float("nan")),
                "mean_target_vote": float(r.mean_target_vote),
            })

    # A 99th percentile is an order statistic, and an order statistic needs
    # points above it. The rule of thumb is ~10 observations in the tail, so
    # ~10/(1-q) null cells. Measured consequence of ignoring it: when the
    # target's per-study cap was dropped from 800 to 100, the null fell to ~100
    # cells, the threshold became essentially the sample maximum, and the
    # TARGET's own OOD rate went from 1.5% +/- 2.1% to 4.8% +/- 6.5% -- a
    # three-fold change in a quantity that is supposed to be calibrated by
    # construction. The noise does not average out across folds either: each
    # fold re-estimates the threshold, so the fold-to-fold SD inherits it.
    if n_null_used:
        want = int(np.ceil(10.0 / max(1e-9, 1.0 - ood_quantile)))
        got = int(np.median(n_null_used))
        if got < want:
            print(f"  WARNING: the {ood_quantile:.0%} threshold is estimated "
                  f"from a median of {got} null cells, which leaves about "
                  f"{got * (1 - ood_quantile):.0f} above it. Roughly {want} are "
                  "wanted for a stable tail estimate. Every rate below inherits "
                  "that noise -- read frac_ood_sd beside frac_ood, and treat a "
                  "type whose SD exceeds its mean as unmeasured rather than "
                  "high.")
    if skipped:
        print("  folds skipped: " + ", ".join(f"{v}x {kk}"
                                              for kk, v in sorted(skipped.items())))
    if not rows:
        raise RuntimeError(f"no usable folds; skipped: {skipped}")

    folds = pd.DataFrame(rows)
    out = (folds.groupby(["cell_type", "is_target"], as_index=False)
                .agg(n_folds=("fold", "nunique"),
                     n_cells=("n_cells", "mean"),
                     n_ref_cells=("n_ref_cells", "mean"),
                     frac_ood=("frac_ood", "mean"),
                     frac_ood_sd=("frac_ood", lambda v: float(np.std(v, ddof=1))
                                  if len(v) > 1 else float("nan")),
                     label_recall=("label_recall", "mean"),
                     frac_called_target=("frac_called_target", "mean")))
    # Conservative read: a mean whose fold-to-fold SD swallows the distance to
    # the limit is not a stable estimate of anything. Reported BESIDE the
    # pre-registered rule, never instead of it -- the rule was fixed in advance
    # and is applied to the mean as written.
    #
    # One SD, not a standard error. Folds are re-draws of one dataset, not
    # independent replicates, so dividing by sqrt(n_folds) would claim
    # replication this design does not have -- the same objection this
    # repository makes to cell-level p-values, applied to itself.
    out["frac_ood_lo"] = out["frac_ood"] - out["frac_ood_sd"]
    out["n_null_median"] = int(np.median(n_null_used)) if n_null_used else -1
    out = out.sort_values(["is_target", "frac_ood"],
                          ascending=[False, False]).reset_index(drop=True)
    result: list = [out]
    if return_folds:
        result.append(folds)
    return result[0] if len(result) == 1 else tuple(result)
