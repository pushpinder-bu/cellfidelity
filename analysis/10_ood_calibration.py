"""Is "no match" a property of the cell, or of the cell type it resembles?

The question this answers
------------------------
`analysis/06` calls a query cell **OOD** -- out-of-distribution, "no match" --
when it sits further from the multi-type primary reference than 99% of genuine
primary cells *of the target type* from a held-out study. The threshold is
calibrated against real cells, which is what stops it being a chosen number.

But it is calibrated on one cell type and applied to all of them. If primary
basal cells are intrinsically more scattered in this reference than primary AT2
cells, then a genuinely basal-like engineered cell clears an AT2-calibrated line
for the wrong reason, and "matches nothing" is really "matches something
variable". In the SFTPC I73T run, 25-34% of engineered cells were OOD and the
off-target cells that were *not* OOD went overwhelmingly to `Basal` -- so if
`Basal` is a type this threshold is unfair to, part of that fraction is
misattributed.

The test is to run real primary cells of **every** annotated type, from studies
the reference has never seen, through the identical rule. A type's OOD rate
should come out near the nominal 1%. One that does not is a type the threshold
punishes for being heterogeneous.

Three numbers, and what each one would cost us
----------------------------------------------
``frac_ood``
    If a non-target type runs high, the OOD fraction in the composition report
    is partly a statement about the reference rather than about the engineered
    cells, and the "a quarter to a third match nothing" headline needs
    qualifying.

``label_recall``
    Among cells the rule was willing to name, how often it named them
    correctly. If this is low for `Basal`, then `off-target: Basal` is a
    direction, not an identification, and must stop being written as one.

``frac_called_target``
    A real primary cell of some *other* type called on-target for the target.
    This is the false-positive rate of the on-target gate, and whatever it is,
    the on-target fraction quoted for an engineered population contains it.

The thresholds are pre-registered in `cellfidelity.validation.THRESHOLDS` and
were fixed before this script was first run, because the tempting failure mode
here is to look at the basal number and then decide what counts as fair.

Usage
-----
    python analysis/10_ood_calibration.py --h5ad HLCA.h5ad --lineage AT2 \\
        --tag ood_at2 --outdir results/ood_calibration
"""

from __future__ import annotations

import argparse
import datetime as _dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.embeddings import HVGPCA                             # noqa: E402
from cellfidelity.io import check_caps  # noqa: E402
from cellfidelity.io import LINEAGE_PATTERNS, load_multitype_reference # noqa: E402
from cellfidelity.ood_calibration import ood_type_calibration          # noqa: E402
from cellfidelity.validation import THRESHOLDS                         # noqa: E402
from cellfidelity.io import as_table  # noqa: E402

INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
PASS_, FAIL = "#2a78d6", "#d03b3b"          # categorical slot 1, status critical
TARGET_EDGE = "#0b0b0b"


def make_figure(df, outdir, tag, target_label, floor=float("nan"), min_folds=3):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    nominal = THRESHOLDS["ood_nominal_rate"]
    ood_max = THRESHOLDS["ood_type_neutral_max"]
    rec_min = THRESHOLDS["ood_label_recall_min"]

    d = df.iloc[::-1].reset_index(drop=True)
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.0, 0.42 * len(d) + 3.2),
        gridspec_kw={"width_ratios": [1.25, 1.0], "wspace": 0.34})
    fig.patch.set_facecolor(SURFACE)

    # -- A: OOD rate per type ----------------------------------------------
    ax1.set_facecolor(SURFACE)
    for i, r in d.iterrows():
        # A type seen in too few folds gets no verdict and no verdict colour.
        # Painting it red would assert something the data cannot support.
        thin = (not r["is_target"]) and r["n_folds"] < min_folds
        over = (not thin) and r["frac_ood"] > ood_max
        ax1.barh(i, r["frac_ood"], height=0.56,
                 color=(MUTED if thin else FAIL if over else PASS_),
                 edgecolor=SURFACE, linewidth=1.2, zorder=2)
        sd = float(r.get("frac_ood_sd", np.nan))
        pad = sd if np.isfinite(sd) else 0.0
        if np.isfinite(sd) and sd > 0:
            ax1.plot([max(0, r["frac_ood"] - sd), r["frac_ood"] + sd], [i, i],
                     color=INK_2, lw=1.1, alpha=0.55, zorder=3,
                     solid_capstyle="butt")
        # Status never travels by colour alone: every bar says what it is.
        label = f"{r['frac_ood']:.1%}" + (
            f"  not assessable ({int(r['n_folds'])} fold"
            f"{'s' if r['n_folds'] != 1 else ''})" if thin
            else "  over limit" if over else "")
        ax1.annotate(label, xy=(r["frac_ood"] + pad + 0.004, i), fontsize=8.5,
                     color=(MUTED if thin else FAIL if over else INK_2),
                     va="center", ha="left", zorder=4)
    # Three vertical references, their labels stepped down the panel so they
    # do not pile into each other when the values are close.
    refs = [(nominal, f"nominal {nominal:.0%}", BASELINE, "-"),
            (ood_max, f"pre-registered limit {ood_max:.0%}", MUTED, (0, (4, 3)))]
    if np.isfinite(floor):
        refs.append((floor, f"median non-target {floor:.1%}", MUTED, "-"))
    refs.sort()
    for n_, (x, text, colour, style) in enumerate(refs):
        ax1.axvline(x, color=colour, lw=1.2, ls=style, zorder=1, alpha=0.85)
        ax1.annotate(text, xy=(x, len(d) - 0.42 - 0.62 * n_), xytext=(3, 0),
                     textcoords="offset points", fontsize=8, color=MUTED,
                     ha="left", va="center")
    ax1.set_xlabel("real primary cells of this type called “no match”",
                   fontsize=10, color=INK_2, labelpad=8)
    ax1.set_title(f"A  ·  is the {target_label}-calibrated threshold fair to "
                  "other types?", fontsize=11, color=INK, loc="left", pad=14)
    hi = max(0.09, float(d["frac_ood"].max()) * 1.35)
    ax1.set_xlim(0, hi)
    # Both panels are fractions; both read as percentages, or the eye converts
    # units mid-figure.
    ticks = [t for t in np.arange(0, hi + 1e-9, 0.02 if hi <= 0.22 else 0.05)]
    ax1.set_xticks(ticks)
    ax1.set_xticklabels([f"{t:.0%}" for t in ticks])

    # -- B: label recall ----------------------------------------------------
    ax2.set_facecolor(SURFACE)
    for i, r in d.iterrows():
        val = r["label_recall"]
        if not np.isfinite(val):
            ax2.annotate("no cells named", xy=(0.01, i), fontsize=8,
                         color=MUTED, va="center", ha="left")
            continue
        thin = (not r["is_target"]) and r["n_folds"] < min_folds
        under = (not thin) and val < rec_min
        ax2.barh(i, val, height=0.56,
                 color=(MUTED if thin else FAIL if under else PASS_),
                 edgecolor=SURFACE, linewidth=1.2, zorder=2)
        ax2.annotate(f"{val:.0%}" + ("  not assessable" if thin
                                     else "  unreliable" if under else ""),
                     xy=(val + 0.012, i), fontsize=8.5,
                     color=(MUTED if thin else FAIL if under else INK_2),
                     va="center", ha="left", zorder=4)
    ax2.axvline(rec_min, color=MUTED, lw=1.1, ls=(0, (4, 3)), zorder=1)
    ax2.annotate(f"pre-registered floor {rec_min:.0%}",
                 xy=(rec_min, len(d) - 0.35), xytext=(3, 0),
                 textcoords="offset points", fontsize=8, color=MUTED,
                 ha="left", va="center")
    ax2.set_xlim(0, 1.18)
    ax2.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax2.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
    ax2.set_xlabel("named cells given the correct label", fontsize=10,
                   color=INK_2, labelpad=8)
    ax2.set_title("B  ·  is an off-target label a name worth trusting?",
                  fontsize=11, color=INK, loc="left", pad=14)

    ylabels = [f"{t}  ← target" if istgt else str(t)
               for t, istgt in zip(d["cell_type"], d["is_target"])]
    for ax in (ax1, ax2):
        ax.set_yticks(range(len(d)))
        ax.set_ylim(-0.7, len(d) - 0.3)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(BASELINE)
        ax.tick_params(colors=MUTED, length=3, labelsize=8.5)
        ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
    ax1.set_yticklabels(ylabels, fontsize=9, color=INK_2)
    ax2.set_yticklabels([])
    ax2.tick_params(axis="y", length=0)

    handles = [plt.Line2D([0], [0], marker="s", linestyle="", markersize=9,
                          color=c, label=l)
               for c, l in ((PASS_, "within the pre-registered threshold"),
                            (FAIL, "outside it"),
                            (MUTED, f"seen in < {min_folds} folds — no verdict"))]
    fig.legend(handles=handles, frameon=False, fontsize=9, ncol=2,
               loc="lower center", bbox_to_anchor=(0.5, -0.01), labelcolor=INK_2)
    fig.suptitle(f"Is the no-match rule type-neutral? — {tag}", fontsize=12.5,
                 color=INK, x=0.012, ha="left", y=0.995)
    fig.subplots_adjust(left=0.19, right=0.98, top=0.90, bottom=0.13)
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_ood_calibration_{tag}.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def verdict(df, target_label, min_folds=3):
    """Pre-registered thresholds applied. No judgement calls here on purpose.

    A type assessed in fewer than ``min_folds`` folds is reported as *not
    assessable* rather than flagged. The first run put `Smooth muscle FAM83D+`
    on the unfair list from 39 cells in a single fold, with no standard
    deviation at all -- which is a statement about that type's availability,
    not about the threshold, and it does not belong in a verdict.
    """
    ood_max = THRESHOLDS["ood_type_neutral_max"]
    rec_min = THRESHOLDS["ood_label_recall_min"]
    fp_max = THRESHOLDS["ood_max_false_on_target"]
    other = df[~df["is_target"]]
    thin = other[other["n_folds"] < min_folds]
    seen = other[other["n_folds"] >= min_folds]
    return {
        "unfair_types": seen.loc[seen["frac_ood"] > ood_max, "cell_type"].tolist(),
        "unreliable_labels": seen.loc[
            seen["label_recall"] < rec_min, "cell_type"].tolist(),
        "leaky_types": seen.loc[
            seen["frac_called_target"] > fp_max, "cell_type"].tolist(),
        "not_assessable": thin["cell_type"].tolist(),
        # Second read, beside the pre-registered one: types still above the
        # limit once the fold-to-fold spread is subtracted.
        "stable_unfair": (seen.loc[seen["frac_ood"] - seen["frac_ood_sd"] > ood_max,
                                   "cell_type"].tolist()
                          if "frac_ood_sd" in seen else []),
        "n_noisy": (int((seen["frac_ood_sd"] >= seen["frac_ood"]).sum())
                    if "frac_ood_sd" in seen else 0),
        "n_seen": int(len(seen)),
        "min_folds": min_folds,
        "target_rate": float(df.loc[df["is_target"], "frac_ood"].iloc[0])
        if df["is_target"].any() else float("nan"),
        "density_ratio": _density_ratio(df),
        # The median non-target rate. A density artefact lifts every type
        # together and shows up as a floor well above nominal; genuine
        # heterogeneity shows up as a few types standing above that floor. The
        # two are different shapes and this is what distinguishes them.
        "floor": float(seen["frac_ood"].median()) if len(seen) else float("nan"),
    }


def _density_ratio(df):
    """How many times denser the reference is for the target than for the rest.

    The OOD statistic is a k-NN distance and a k-NN distance depends on local
    reference density. If this is far from 1, the threshold was calibrated in a
    dense region and applied in sparse ones, and that alone will lift every
    non-target type's rate above nominal without any of them being
    heterogeneous.
    """
    if "n_ref_cells" not in df.columns or not df["is_target"].any():
        return float("nan")
    tgt = float(df.loc[df["is_target"], "n_ref_cells"].iloc[0])
    other = df.loc[~df["is_target"], "n_ref_cells"]
    med = float(other.median()) if len(other) else float("nan")
    return tgt / med if med > 0 else float("nan")


def attributable_fraction(df, composition_csv, anchor="primary (held out)"):
    """How much of an engineered population's OOD fraction the rule explains.

    The pre-registered commitment when a type is flagged is to report the OOD
    fraction *alongside* the per-type rates rather than loosen the threshold.
    This makes that quantitative. For each engineered population, take the
    composition of the cells the rule was willing to name -- on-target and
    off-target -- and ask what OOD rate a *genuine primary culture* of that
    composition would have produced, using the per-type rates measured here.

    expected = p(target-like) x rate(target) + p(other) x rate(modal off-target)

    The assumption, and it is the load-bearing one: that the OOD cells, had
    they been primary, would have resembled the named cells. If the unmatched
    population is really something more scattered than the modal off-target
    type -- fibroblast-like rather than basal-like -- the bound is larger than
    this. It is a bound under a stated assumption, not a correction, and
    nothing here should be subtracted from a measured number.
    """
    comp = pd.read_csv(composition_csv)
    need = {"population", "frac_on_target", "frac_ood"}
    if not need <= set(comp.columns):
        raise SystemExit(f"{composition_csv} lacks {sorted(need - set(comp.columns))}")
    rate = dict(zip(df["cell_type"], df["frac_ood"]))
    tgt_rate = float(df.loc[df["is_target"], "frac_ood"].iloc[0])
    worst = float(df.loc[~df["is_target"], "frac_ood"].max())

    rows = []
    for r in comp.itertuples():
        if r.population == anchor:
            continue
        on, ood = float(r.frac_on_target), float(r.frac_ood)
        named = on + max(0.0, 1.0 - on - ood)
        if named <= 0 or ood <= 0:
            continue
        p_t = on / named
        dest = getattr(r, "top_off_target_label", None)
        r_other = rate.get(str(dest), worst) if isinstance(dest, str) else worst
        expected = p_t * tgt_rate + (1 - p_t) * r_other
        rows.append({
            "population": r.population,
            "observed_ood": ood,
            "off_target_destination": dest if isinstance(dest, str) else "(unknown)",
            "rate_for_that_destination": r_other,
            "expected_if_primary": expected,
            "attributable_fraction": expected / ood,
        })
    return pd.DataFrame(rows)


def compare_runs(df, baseline_csv, min_folds=3):
    """The balanced-caps diagnostic, read against the prediction on record.

    Density and heterogeneity make opposite predictions about what equal caps
    do, and the prediction was written into the unbalanced run's report before
    this one existed. This applies it rather than leaving it to the eye.
    """
    base = pd.read_csv(baseline_csv)
    need = {"cell_type", "frac_ood", "n_folds", "is_target"}
    if not need <= set(base.columns):
        raise SystemExit(f"{baseline_csv} lacks {sorted(need - set(base.columns))}")
    m = base[["cell_type", "frac_ood", "n_folds"]].rename(
        columns={"frac_ood": "frac_ood_unbalanced",
                 "n_folds": "n_folds_unbalanced"})
    out = df.merge(m, on="cell_type", how="outer")
    out["change"] = out["frac_ood"] - out["frac_ood_unbalanced"]
    seen = out[(~out["is_target"].fillna(False))
               & (out["n_folds"] >= min_folds)
               & (out["n_folds_unbalanced"] >= min_folds)]
    ood_max = THRESHOLDS["ood_type_neutral_max"]
    return out, {
        "floor_before": float(seen["frac_ood_unbalanced"].median()),
        "floor_after": float(seen["frac_ood"].median()),
        "n_over_before": int((seen["frac_ood_unbalanced"] > ood_max).sum()),
        "n_over_after": int((seen["frac_ood"] > ood_max).sum()),
        "n_assessed": int(len(seen)),
        "still_high": seen.loc[seen["frac_ood"] > ood_max, "cell_type"].tolist(),
        "density_ratio_before": _density_ratio(
            base.rename(columns={"n_ref_cells": "n_ref_cells"})),
    }


def write_report(outdir, tag, df, v, target_label, meta):  # noqa: C901
    ood_max = THRESHOLDS["ood_type_neutral_max"]
    rec_min = THRESHOLDS["ood_label_recall_min"]
    L = [f"# Is the no-match rule type-neutral? — {tag}\n",
         f"_Generated {_dt.date.today().isoformat()}_\n",
         f"_Reference: {meta['n_ref']:,} primary cells, {meta['n_types']} types, "
         f"{meta['n_studies']} studies; threshold calibrated on `{target_label}`; "
         f"OOD quantile {meta['ood_quantile']}_\n",
         "## Why\n",
         "The out-of-distribution threshold is calibrated on the target type's",
         "null and then applied to every cell. A reference type that is",
         "intrinsically more scattered would be called “no match” for being",
         "heterogeneous rather than for being unmatched, and the OOD fraction",
         "in the composition report would be partly a statement about the",
         "reference. This runs real primary cells of every annotated type,",
         "from studies the reference has never seen, through the identical",
         "rule.\n",
         f"![ood calibration](fig_ood_calibration_{tag}.png)\n",
         "## Verdict, against thresholds fixed before this was first run\n"]

    L += [f"- Target type `{target_label}` came out at **{v['target_rate']:.1%}** "
          f"against a nominal {THRESHOLDS['ood_nominal_rate']:.0%}. "
          + ("The machinery is calibrated.\n" if abs(
              v["target_rate"] - THRESHOLDS["ood_nominal_rate"]) < 0.02
             else "**This is off nominal, and nothing below is interpretable "
                  "until that is explained.**\n")]
    L += [("- **Types the threshold is unfair to** (OOD rate above "
           f"{ood_max:.0%}): " + (", ".join(f"`{t}`" for t in v["unfair_types"])
                                  if v["unfair_types"] else "none") + "\n"),
          ("- **Types whose off-target label is not trustworthy** (recall below "
           f"{rec_min:.0%}): " + (", ".join(f"`{t}`" for t in v["unreliable_labels"])
                                  if v["unreliable_labels"] else "none") + "\n"),
          ("- **Types that leak into the on-target call** (above "
           f"{THRESHOLDS['ood_max_false_on_target']:.0%}): "
           + (", ".join(f"`{t}`" for t in v["leaky_types"])
              if v["leaky_types"] else "none") + "\n")]

    if v["not_assessable"]:
        L += [f"- Seen in fewer than {v['min_folds']} folds, so **not "
              "assessable** rather than flagged: "
              + ", ".join(f"`{t}`" for t in v["not_assessable"]) + "\n"]

    L += [f"- Still above the {ood_max:.0%} limit once the fold-to-fold "
          "spread is subtracted (a **second read**, beside the pre-registered "
          "rule, not instead of it): "
          + (", ".join(f"`{t}`" for t in v["stable_unfair"])
             if v["stable_unfair"] else "none")
          + f". {v['n_noisy']} of {v['n_seen']} assessed types have a fold SD "
          "at least as large as their mean, which makes them unmeasured rather "
          "than high.\n",
          "## Two explanations, and they are not the same problem\n",
          "A non-target type can come out above nominal for two quite "
          "different reasons, and the fix differs.\n",
          f"In this run the median non-target type sits at **{v['floor']:.1%}** "
          f"against a nominal {THRESHOLDS['ood_nominal_rate']:.0%}. That is the "
          "shape of the question: a floor lifting everything, or a few types "
          "standing above a floor near nominal. The `excess_over_floor` column "
          "is the second quantity; the floor itself is the first.\n",
          "**Reference density.** The OOD statistic is a k-nearest-neighbour "
          "distance, and a k-NN distance depends on how dense the reference is "
          "where the cell sits. The target type is capped at "
          f"{meta['cap_target']} cells per study and every other type at "
          f"{meta['cap_other']} -- in this run the target's reference is "
          f"**{v['density_ratio']:.1f}x denser** than the median other type. A "
          "cell in a sparser region has further neighbours for that reason "
          "alone, and the threshold sits in the far tail where a modest shift "
          "in distance becomes a large shift in exceedance. If this is the "
          "driver, *every* non-target type should be lifted, roughly together, "
          "and none of them is heterogeneous.\n",
          "**Genuine heterogeneity.** A type whose cells really are more "
          "spread out -- an activated or transitional state rather than a "
          "settled identity -- earns a high rate honestly. If this is the "
          "driver, the elevated types should be the ones a biologist would "
          "name in advance, and the rest should sit near nominal.\n",
          "### The run that separates them\n",
          "Repeat this with equal caps, so every type is scored in an equally "
          "dense reference:\n",
          "```",
          f"--max-per-study-target {meta['cap_other']} "
          f"--max-per-study-other {meta['cap_other']} --tag {tag}_balanced",
          "```\n",
          "The target's own rate stays near nominal either way -- its null is "
          "computed in whatever reference it is given, so it is calibrated by "
          "construction. The non-target types are the readout. **If density is "
          "the driver they converge toward nominal; if heterogeneity is, the "
          "same types stay high.** Stated here before that run, so the answer "
          "is read rather than chosen.\n",
          "Note that the balanced run is a *diagnostic*, not a replacement. The "
          "unequal caps exist because equal ones starve the target reference "
          "and break the density the distance depends on (DESIGN trap 4). The "
          "question is what the current caps cost, not whether to abandon "
          "them.\n"]

    if meta.get("cmp_v") is not None:
        c, cd = meta["cmp_v"], meta["cmp_df"]
        cap = THRESHOLDS["ood_balanced_floor_max"]
        ood_max = THRESHOLDS["ood_type_neutral_max"]
        density_wins = c["floor_after"] < cap
        L += ["## The balanced-caps diagnostic\n",
              f"Compared against `{meta['compare_to']}`, using the rule fixed "
              "before this run: density is the dominant driver if equal caps "
              f"bring the median non-target type below {cap:.0%}.\n",
              f"- Median non-target type: **{c['floor_before']:.1%} -> "
              f"{c['floor_after']:.1%}**",
              f"- Types above the {ood_max:.0%} limit: "
              f"**{c['n_over_before']} -> {c['n_over_after']}** of "
              f"{c['n_assessed']} assessed\n"]
        if density_wins:
            L += ["**Reference density was the dominant driver.** The elevated "
                  "non-target rates in the unbalanced run were mostly an "
                  "artefact of calibrating the threshold in a reference "
                  + (f"{meta['density_ratio_before']:.1f}x denser for the "
                     "target than for everything else"
                     if np.isfinite(meta.get("density_ratio_before", float("nan")))
                     else "far denser for the target than for everything else")
                  + ", not a statement about those cell types.\n",
                  "That does **not** mean the unbalanced numbers were wrong to "
                  "report. The unequal caps are there because equal ones break "
                  "the density the distance depends on (DESIGN trap 4), so the "
                  "production runs keep them. What changes is the "
                  "interpretation: an engineered cell called `no match` is "
                  "further away than 99% of primary AT2 cells *scored in the "
                  "dense part of the reference*, and a primary cell of another "
                  "type would clear that line "
                  f"{c['floor_before'] / max(c['floor_after'], 1e-9):.0f}x more "
                  "often than it would under equal caps.\n"]
        else:
            L += [f"**Density is not the dominant driver.** The median "
                  f"non-target type is still {c['floor_after']:.1%} under equal "
                  f"caps, above the {cap:.0%} the prediction required. The "
                  "elevated rates are a property of the reference's cell types, "
                  "not of the caps, and the per-type rates must be reported "
                  "beside every OOD fraction.\n"]
        if c["still_high"]:
            L += [f"Types still above {ood_max:.0%} with equal caps — "
                  "**genuinely more scattered**, by the rule recorded in "
                  "advance: "
                  + ", ".join(f"`{t}`" for t in c["still_high"]) + "\n"]
        else:
            L += [f"No type remains above {ood_max:.0%} under equal caps.\n"]
        L += [as_table(cd[["cell_type", "frac_ood_unbalanced", "frac_ood", "change"]]
              .sort_values("change"), index=False, floatfmt=".3f"),
              "\n"]

    if meta.get("attrib") is not None and len(meta["attrib"]):
        a = meta["attrib"]
        L += ["## What it costs the headline\n",
              "The commitment made before this ran was to report the OOD "
              "fraction *alongside* these rates rather than loosen the "
              "threshold. Quantitatively: for each engineered population, take "
              "the composition of the cells the rule was willing to name and "
              "ask what OOD rate a **genuine primary culture of that "
              "composition** would have produced, using the per-type rates "
              "above.\n",
              as_table(a, index=False, floatfmt=".3f"), "\n",
              f"Across the populations, the rule's type-dependence accounts for "
              f"{a['attributable_fraction'].min():.0%}-"
              f"{a['attributable_fraction'].max():.0%} of the measured OOD "
              "fraction. The rest is not explained by it.\n",
              "The load-bearing assumption is that the unmatched cells, had "
              "they been primary, would have resembled the named ones. If they "
              "are really something more scattered than the modal off-target "
              "type, the bound is larger. It is a bound under a stated "
              "assumption, **not a correction**: nothing here should be "
              "subtracted from a measured number.\n"]

    (outdir / f"ood_calibration_{tag}.md").write_text("\n".join(L))


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Per-type OOD rate and label recall for held-out primary cells")
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--lineage", default="AT2", choices=sorted(LINEAGE_PATTERNS))
    ap.add_argument("--cell-type-col", default="ann_level_3")
    ap.add_argument("--study-col", default="study")
    # These must match the analysis/06 run being calibrated, or this calibrates
    # a different rule. Defaults are 06's defaults.
    ap.add_argument("--max-per-study-target", type=int, default=800)
    ap.add_argument("--max-per-study-other", type=int, default=800,
                    help="cells per study for every other type. Defaults to the "
                         "same value as the target: an unequal split biases the "
                         "neighbour vote toward the target and flatters every "
                         "query population.")
    ap.add_argument("--allow-unequal-caps", action="store_true",
                    help="permit --max-per-study-other to differ from the target "
                         "cap. Only for a deliberate cap-sensitivity run.")
    ap.add_argument("--exclude-types", nargs="*", default=["Rare", "None"],
                    help="`None` is ann_level_3's unannotated bucket -- cells "
                         "whose finer identity the atlas does not assert. It "
                         "can never vote for the target and an `off-target: "
                         "None` call names nothing, so it is dropped for the "
                         "same reason as `Rare`. MUST match analysis/06.")
    ap.add_argument("--min-cells-per-type", type=int, default=300)
    ap.add_argument("--min-studies-per-type", type=int, default=3)
    ap.add_argument("--min-target-per-study", type=int, default=100)
    ap.add_argument("--ood-quantile", type=float, default=0.99)
    ap.add_argument("--vote-rule", default="plurality",
                    choices=["plurality", "majority"])
    ap.add_argument("--n-repeats", type=int, default=8)
    ap.add_argument("--n-eval", type=int, default=800)
    ap.add_argument("--n-null", type=int, default=800,
                    help="null cells used to estimate the OOD quantile. The "
                         "0.99 quantile of 500 points sits on about the 5th "
                         "largest, which is why frac_ood_sd routinely exceeds "
                         "frac_ood. Raised to the per-study cap by default: it "
                         "costs nothing and the cells are already loaded. MUST "
                         "match the analysis/06 run being calibrated.")
    ap.add_argument("--min-query-cells", type=int, default=30)
    ap.add_argument("--pca-components", type=int, default=30)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    ap.add_argument("--composition", default=None,
                    help="composition_<tag>.csv from analysis/06. If given, the "
                         "report carries the bound on how much of each "
                         "engineered population's OOD fraction this rule's "
                         "type-dependence can account for.")
    ap.add_argument("--compare-to", default=None,
                    help="ood_calibration_<tag>.csv from the UNBALANCED run. "
                         "Given this, the report applies the prediction that "
                         "run recorded instead of leaving it to the eye.")
    ap.add_argument("--min-folds", type=int, default=3,
                    help="a type seen in fewer folds than this is reported as "
                         "not assessable rather than flagged")
    ap.add_argument("--tag", default="ood")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()
    check_caps(args.max_per_study_target,
               args.max_per_study_other,
               args.allow_unequal_caps)

    ref_M, ref_var, ref_study, ref_label, target_label = load_multitype_reference(
        args.h5ad, args.cell_type_col, args.study_col,
        LINEAGE_PATTERNS[args.lineage],
        args.max_per_study_target, args.max_per_study_other,
        args.min_cells_per_type, args.min_studies_per_type, args.exclude_types,
        allow_unequal_caps=args.allow_unequal_caps)
    print(f"reference: {ref_M.shape[0]:,} cells x {ref_M.shape[1]:,} genes, "
          f"{len(np.unique(ref_study))} studies, {len(np.unique(ref_label))} types, "
          f"target {target_label!r}")

    outdir = Path(args.outdir or f"results/{args.tag}")
    outdir.mkdir(parents=True, exist_ok=True)

    ref_dense = np.asarray(ref_M.todense(), dtype=np.float64)
    mk = lambda: HVGPCA(n_components=args.pca_components,   # noqa: E731
                        n_top_genes=args.n_top_genes)

    df, folds = ood_type_calibration(
        ref_dense, ref_study, ref_label, target_label, embedder_factory=mk,
        n_repeats=args.n_repeats, n_eval=args.n_eval,
        ood_quantile=args.ood_quantile, vote_rule=args.vote_rule,
        n_null=args.n_null,
        min_target_per_study=args.min_target_per_study,
        min_query_cells=args.min_query_cells, return_folds=True)
    print("\n" + df.to_string(index=False))

    v = verdict(df, target_label, min_folds=args.min_folds)
    # Excess over the floor, which is the column that separates "lifted with
    # everything else" from "standing above everything else".
    df["excess_over_floor"] = df["frac_ood"] - v["floor"]
    attrib = (attributable_fraction(df, args.composition)
              if args.composition else None)
    cmp_df = cmp_v = None
    if args.compare_to:
        cmp_df, cmp_v = compare_runs(df, args.compare_to, min_folds=args.min_folds)
    print(f"\ntarget {target_label!r} OOD rate: {v['target_rate']:.1%} "
          f"(nominal {THRESHOLDS['ood_nominal_rate']:.0%})")
    for key, msg in (("unfair_types", "types the threshold is unfair to"),
                     ("unreliable_labels", "types whose label is not trustworthy"),
                     ("leaky_types", "types leaking into the on-target call"),
                     ("not_assessable", f"types seen in < {args.min_folds} folds")):
        print(f"{msg}: " + (", ".join(v[key]) if v[key] else "none"))
    print(f"reference density, target vs median other type: "
          f"{v['density_ratio']:.1f}x")
    if attrib is not None:
        print("\n" + attrib.to_string(index=False))
        attrib.to_csv(outdir / f"ood_attributable_{args.tag}.csv", index=False)
    if cmp_v is not None:
        print(f"\nbalanced-caps diagnostic: median non-target "
              f"{cmp_v['floor_before']:.1%} -> {cmp_v['floor_after']:.1%}; "
              f"types over {THRESHOLDS['ood_type_neutral_max']:.0%}: "
              f"{cmp_v['n_over_before']} -> {cmp_v['n_over_after']} "
              f"of {cmp_v['n_assessed']}")
        cmp_df.to_csv(outdir / f"ood_balanced_vs_{args.tag}.csv", index=False)

    df.to_csv(outdir / f"ood_calibration_{args.tag}.csv", index=False)
    folds.to_csv(outdir / f"ood_calibration_{args.tag}_folds.csv", index=False)
    try:
        make_figure(df, outdir, args.tag, target_label, floor=v["floor"],
                    min_folds=args.min_folds)
    except ImportError:
        print("matplotlib unavailable; no figure", file=sys.stderr)
    write_report(outdir, args.tag, df, v, target_label,
                 {"n_ref": ref_M.shape[0], "n_types": len(np.unique(ref_label)),
                  "n_studies": len(np.unique(ref_study)),
                  "ood_quantile": args.ood_quantile,
                  "cap_target": args.max_per_study_target,
                  "cap_other": args.max_per_study_other,
                  "attrib": attrib, "cmp_df": cmp_df, "cmp_v": cmp_v,
                  "compare_to": args.compare_to,
                  "density_ratio_before": (cmp_v or {}).get(
                      "density_ratio_before", float("nan"))})
    print(f"\nwrote {outdir}/ood_calibration_{args.tag}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
