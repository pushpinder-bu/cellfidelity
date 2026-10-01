"""Crossed line x cell-type designs.

The single hardest problem in engineered-cell fidelity is that every
differentiation carries one batch draw, and that draw is confounded with the
biological question. The cross-study null in :mod:`cellfidelity.nulls` handles
it by normalisation, which works but requires believing the null covers the
directions a new protocol moves in.

A crossed design removes the need for that belief. When the same iPSC line is
differentiated to several target cell types, the line's batch draw is shared
across all of them, so it can be estimated and subtracted:

    fidelity(line i, type j) = mu + line_i + type_j + residual_ij

``line_i`` absorbs "this differentiation ran technically different". ``type_j``
is what remains: a fidelity gap specific to the target cell type, net of batch.
A line that scores low on every target type contributes to ``line_i`` and says
nothing about any protocol. A line that scores low on iAT2 alone shows up in
``type_j`` and does.

This only works because the scores are percentile-calibrated against each cell
type's own cross-study null. Raw projection scores against different references
are not on a common scale and must not be put into this model.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

__all__ = ["CrossedResult", "crossed_fidelity_model"]


@dataclass
class CrossedResult:
    """Line and cell-type effects, with variance partitioned between them."""

    grand_mean: float
    line_effects: pd.Series
    type_effects: pd.DataFrame        # effect, se, ci_low, ci_high per type
    var_line: float
    var_type: float
    var_residual: float
    residual_df: int

    @property
    def icc_line(self) -> float:
        """Share of score variance attributable to the line / differentiation.

        If this is large, comparisons that ignore line structure are measuring
        differentiation batch, and the field's designs need more lines rather
        than more cells.
        """
        total = self.var_line + self.var_type + self.var_residual
        return float(self.var_line / total) if total > 0 else float("nan")

    def report(self) -> str:
        lines = [
            f"grand mean fidelity: {self.grand_mean:.3f}",
            f"variance: line {self.var_line:.4f} | type {self.var_type:.4f} | "
            f"residual {self.var_residual:.4f}  (ICC_line = {self.icc_line:.2f})",
            "",
            "cell-type effects, net of line:",
            self.type_effects.to_string(float_format=lambda v: f"{v:+.3f}"),
        ]
        return "\n".join(lines)


def crossed_fidelity_model(
    scores: pd.DataFrame,
    *,
    line_col: str = "line",
    type_col: str = "cell_type",
    value_col: str = "fidelity",
    conf_level: float = 0.95,
) -> CrossedResult:
    """Additive two-way decomposition of calibrated fidelity scores.

    Parameters
    ----------
    scores
        One row per (line, target cell type) with a percentile-calibrated
        fidelity score. Must be reasonably complete: every missing cell costs a
        residual degree of freedom, and the model needs at least 3 lines and 3
        types to say anything.

    Returns
    -------
    CrossedResult

    Notes
    -----
    Deliberately an additive model with no interaction term. With one
    observation per cell there is nothing left to estimate an interaction with,
    and the interaction is precisely what the residual represents. If a specific
    line-by-type combination is of interest -- a disease line that fails only at
    one lineage -- look at its residual, and get repeat differentiations before
    believing it.
    """
    from scipy import stats

    wide = scores.pivot_table(index=line_col, columns=type_col, values=value_col)
    n_lines, n_types = wide.shape
    if n_lines < 3 or n_types < 3:
        raise ValueError(
            f"crossed model needs >= 3 lines and >= 3 cell types, got "
            f"{n_lines} x {n_types}. With fewer, report per-line scores and the "
            "line-level test instead."
        )

    # Anchor at 0.5, not the grand mean. The scores are already percentile-
    # calibrated, so 0.5 is the score a faithful population gets in absolute
    # terms. Centring on the grand mean instead would make every type effect
    # relative to whichever other types happen to be in the panel -- a design
    # with mostly-bad types would make a bad type look average.
    grand = float(np.nanmean(wide.values))
    y = wide.values - 0.5

    # Constraint: line effects sum to zero (lines are a sample of
    # differentiations). Type effects are then absolute, and the line effects
    # cancel out of each type's mean automatically.
    type_eff = pd.Series(np.nanmean(y, axis=0), index=wide.columns)
    line_eff = pd.Series(
        np.nanmean(y - type_eff.values[None, :], axis=1), index=wide.index
    )

    fitted = 0.5 + line_eff.values[:, None] + type_eff.values[None, :]
    resid = wide.values - fitted
    n_obs = int(np.sum(~np.isnan(wide.values)))
    df = max(n_obs - (n_lines - 1) - (n_types - 1) - 1, 1)
    var_resid = float(np.nansum(resid**2) / df)

    # Standard error of a cell-type effect: it is a mean over n_lines lines.
    se = float(np.sqrt(var_resid / n_lines))
    crit = float(stats.t.ppf(0.5 + conf_level / 2, df))
    type_table = pd.DataFrame(
        {
            "effect": type_eff,
            "se": se,
            "ci_low": type_eff - crit * se,
            "ci_high": type_eff + crit * se,
        }
    ).sort_values("effect")
    # A gap is supported when the whole interval sits below the calibrated
    # expectation of zero deviation from a genuine primary population.
    type_table["gap_supported"] = type_table["ci_high"] < 0

    return CrossedResult(
        grand_mean=grand,
        line_effects=line_eff,
        type_effects=type_table,
        var_line=float(np.var(line_eff.values, ddof=1)) if n_lines > 1 else 0.0,
        var_type=float(np.var(type_eff.values, ddof=1)) if n_types > 1 else 0.0,
        var_residual=var_resid,
        residual_df=df,
    )
