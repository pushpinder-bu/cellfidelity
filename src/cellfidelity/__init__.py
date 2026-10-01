"""Null-calibrated fidelity scoring for engineered cells against primary references.

The one idea this package exists to implement:

    A fidelity score is only meaningful relative to how far apart *genuine*
    primary cells of the same type sit when they come from different studies.

So we never report a raw distance. We report where a query cell falls in the
distribution of distances achieved by real primary cells from a study that was
held out of the reference. A perfectly faithful population scores Uniform(0, 1).
Deviation from uniformity is the measurable fidelity gap.
"""

from cellfidelity.metrics import (
    knn_distance,
    empirical_fidelity,
    uniformity,
    UniformityResult,
)
from cellfidelity.nulls import FoldResult, leave_one_study_out
from cellfidelity.offtarget import off_target_report, OffTargetResult

__version__ = "0.1.0.dev0"

__all__ = [
    "knn_distance",
    "empirical_fidelity",
    "uniformity",
    "UniformityResult",
    "FoldResult",
    "leave_one_study_out",
    "off_target_report",
    "OffTargetResult",
]
