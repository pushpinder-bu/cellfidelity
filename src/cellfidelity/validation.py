"""Pre-registered validation harness.

Thresholds are fixed here, in code, before any real data is scored. The point
is to make it impossible to decide after seeing the numbers that whatever came
out counts as success.

V1  kill switch       -- can the metric tell an engineered population from
                         cross-study variation among genuine primaries at all?
V4  negative controls -- does it collapse where it must?  (folded into V1)
V5  depth robustness  -- is it secretly measuring sequencing depth?
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from cellfidelity.nulls import POSITIVE_CONTROL, leave_one_study_out, summarise_folds

__all__ = ["THRESHOLDS", "Verdict", "v1_kill_switch", "v5_depth_robustness", "calibration_curve"]


#: Pre-registered pass/fail criteria. Do not edit after looking at real results.
THRESHOLDS = {
    # The positive control is genuine held-out primary cells. It must score
    # uniform, or the null is miscalibrated and nothing else can be trusted.
    "positive_control_median_range": (0.40, 0.60),
    "positive_control_min_p": 0.01,
    # A different cell type must be crushed, or the metric has no power.
    "negative_control_max_median": 0.10,
    # The query must separate from the positive control by at least this much
    # to count as a detected gap rather than noise.
    "min_query_separation": 0.15,
    # V5: |Spearman rho| between sequencing depth and fidelity, above which the
    # score is considered depth-confounded.
    "max_depth_correlation": 0.30,
    # V6: is the out-of-distribution rule type-neutral? The OOD threshold is
    # calibrated on the TARGET type's null and then applied to every cell, so a
    # reference type that is intrinsically more scattered would be called "no
    # match" for being heterogeneous rather than for being unmatched. Fixed
    # here before analysis/10 was ever run, because the tempting failure mode
    # is to look at the basal number and then decide what counts as fair.
    #
    # Nominal rate for the target type, by construction: 1 - ood_quantile.
    "ood_nominal_rate": 0.01,
    # A non-target primary type whose OOD rate under the target's threshold
    # exceeds this is a type the threshold is unfair to. Absolute, not a ratio:
    # ratios of rates this small are unstable, and 5% is the point at which a
    # type's contribution to an engineered population's 25-34% OOD fraction
    # stops being negligible.
    "ood_type_neutral_max": 0.05,
    # When a real primary cell of type T is given a label, the label should be
    # T at least this often, or an `off-target: X` call is a direction rather
    # than an identification and must not be reported as a cell type.
    "ood_label_recall_min": 0.50,
    # The on-target gate's false-positive rate: a real primary cell of some
    # OTHER type called on-target for the target. Above this, the on-target
    # fraction quoted for an engineered population is meaningfully inflated.
    "ood_max_false_on_target": 0.10,
    # The balanced-caps diagnostic. If reference density is the dominant driver
    # of the elevated non-target rates, scoring every type in an equally dense
    # reference should bring the median non-target type down to roughly the
    # target's own rate. Fixed before that run: density is accepted as the
    # dominant driver if the median non-target rate falls below this, and any
    # type still above `ood_type_neutral_max` under balanced caps is counted as
    # genuinely heterogeneous rather than an artefact of the caps.
    "ood_balanced_floor_max": 0.03,
}


@dataclass
class Verdict:
    """Outcome of a pre-registered check, with the reasoning kept attached."""

    name: str
    passed: bool
    checks: dict[str, tuple[bool, str]] = field(default_factory=dict)
    table: pd.DataFrame | None = None

    def report(self) -> str:
        lines = [f"{self.name}: {'PASS' if self.passed else 'FAIL'}"]
        for check, (ok, detail) in self.checks.items():
            lines.append(f"  [{'ok' if ok else 'XX'}] {check}: {detail}")
        return "\n".join(lines)

    def __str__(self) -> str:  # pragma: no cover - cosmetic
        return self.report()


def v1_kill_switch(
    reference_X: np.ndarray,
    reference_study: np.ndarray,
    query_X: np.ndarray,
    negative_X: np.ndarray,
    *,
    query_name: str = "engineered",
    negative_name: str = "other_cell_type",
    **kwargs,
) -> Verdict:
    """Does the fidelity gap exceed cross-study variation among real primaries?

    Three populations are scored against the same leave-one-study-out nulls:

    * ``positive_control`` -- held-out genuine primary cells of the target type
    * ``negative_name``    -- primary cells of a *different* type
    * ``query_name``       -- the engineered population

    A result is only interpretable if the positive control lands on 0.5 and the
    negative control lands near 0. If both hold and the query sits on top of the
    positive control, that is a real negative finding -- no fidelity gap beyond
    batch -- and should be reported as such, not quietly rerun with new settings.
    """
    folds = leave_one_study_out(
        reference_X,
        reference_study,
        {query_name: query_X, negative_name: negative_X},
        **kwargs,
    )
    table = summarise_folds(folds)
    indexed = table.set_index("group")

    lo, hi = THRESHOLDS["positive_control_median_range"]
    pc = indexed.loc[POSITIVE_CONTROL]
    neg = indexed.loc[negative_name]
    qry = indexed.loc[query_name]

    checks: dict[str, tuple[bool, str]] = {}

    calibrated = bool(lo <= pc["median_fidelity"] <= hi)
    checks["null is calibrated"] = (
        calibrated,
        f"positive control median {pc['median_fidelity']:.3f} "
        f"(need {lo}-{hi}); fold range "
        f"{pc['fidelity_min']:.3f}-{pc['fidelity_max']:.3f}",
    )

    powered = bool(neg["median_fidelity"] <= THRESHOLDS["negative_control_max_median"])
    checks["metric has power"] = (
        powered,
        f"{negative_name} median {neg['median_fidelity']:.3f} "
        f"(need <= {THRESHOLDS['negative_control_max_median']})",
    )

    separation = float(pc["median_fidelity"] - qry["median_fidelity"])
    detected = bool(separation >= THRESHOLDS["min_query_separation"])
    checks["gap detected above batch floor"] = (
        detected,
        f"{query_name} median {qry['median_fidelity']:.3f}, separation from "
        f"positive control {separation:+.3f} "
        f"(need >= {THRESHOLDS['min_query_separation']})",
    )

    if not (calibrated and powered):
        interpretation = "UNINTERPRETABLE - fix the null before reading the query"
    elif detected:
        interpretation = "gap detected"
    else:
        interpretation = (
            "NO GAP beyond cross-study batch variation - report this as the result"
        )
    checks["interpretation"] = (calibrated and powered, interpretation)

    return Verdict(
        name="V1 kill switch",
        passed=calibrated and powered and detected,
        checks=checks,
        table=table,
    )


def v5_depth_robustness(
    reference_counts: np.ndarray,
    reference_study: np.ndarray,
    query_counts: np.ndarray,
    embedder,
    *,
    fractions: tuple[float, ...] = (1.0, 0.75, 0.5, 0.25, 0.1),
    random_state: int = 0,
    **kwargs,
) -> Verdict:
    """Re-score after binomially thinning counts. Fidelity must not track depth.

    Run this *before* interpreting any biology. Engineered cultures and primary
    tissue routinely differ several-fold in median UMI count, and a score that
    moves with depth will reproduce that difference and look like a maturation
    result.
    """
    from scipy import stats as _stats

    rng = np.random.default_rng(random_state)
    rows = []
    for frac in fractions:
        if frac >= 1.0:
            q = query_counts
        else:
            q = rng.binomial(query_counts.astype(int), frac)
        emb = embedder.fit(reference_counts)
        ref_X = emb.transform(reference_counts)
        qry_X = emb.transform(q)
        folds = leave_one_study_out(
            ref_X, reference_study, {"query": qry_X}, metric=embedder.metric, **kwargs
        )
        summary = summarise_folds(folds).set_index("group")
        rows.append(
            {
                "fraction": frac,
                "median_umi": float(np.median(q.sum(axis=1))),
                "median_fidelity": float(summary.loc["query", "median_fidelity"]),
                "positive_control": float(summary.loc[POSITIVE_CONTROL, "median_fidelity"]),
            }
        )

    table = pd.DataFrame(rows)
    rho, p = _stats.spearmanr(table["median_umi"], table["median_fidelity"])
    rho = 0.0 if np.isnan(rho) else float(rho)
    ok = abs(rho) <= THRESHOLDS["max_depth_correlation"]
    return Verdict(
        name="V5 depth robustness",
        passed=ok,
        checks={
            "fidelity independent of depth": (
                ok,
                f"Spearman rho = {rho:+.3f} (need |rho| <= "
                f"{THRESHOLDS['max_depth_correlation']})",
            )
        },
        table=table,
    )


def calibration_curve(
    reference_X: np.ndarray,
    reference_study: np.ndarray,
    *,
    study_counts: tuple[int, ...] = (3, 4, 5, 6),
    random_state: int = 0,
    **kwargs,
) -> pd.DataFrame:
    """How many reference studies does the null need before it is calibrated?

    The null describes the spread of cross-study batch effects. With few studies
    it cannot cover the directions a genuinely new protocol might move in, and
    the positive control drifts off 0.5. This curve is the honest statement of
    the method's requirement, and belongs in the README.
    """
    rng = np.random.default_rng(random_state)
    studies = np.unique(reference_study)
    rows = []
    for n in study_counts:
        if n > len(studies):
            continue
        chosen = rng.choice(studies, size=n, replace=False)
        mask = np.isin(reference_study, chosen)
        folds = leave_one_study_out(
            reference_X[mask], reference_study[mask], {}, **kwargs
        )
        summary = summarise_folds(folds).set_index("group")
        rows.append(
            {
                "n_reference_studies": n,
                "positive_control_median": float(
                    summary.loc[POSITIVE_CONTROL, "median_fidelity"]
                ),
                "positive_control_ks": float(summary.loc[POSITIVE_CONTROL, "median_ks"]),
            }
        )
    return pd.DataFrame(rows)
