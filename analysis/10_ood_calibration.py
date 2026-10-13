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
from cellfidelity.io import LINEAGE_PATTERNS, load_multitype_reference # noqa: E402
from cellfidelity.ood_calibration import ood_type_calibration          # noqa: E402
from cellfidelity.validation import THRESHOLDS                         # noqa: E402

INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
PASS_, FAIL = "#2a78d6", "#d03b3b"          # categorical slot 1, status critical
TARGET_EDGE = "#0b0b0b"


def make_figure(df, outdir, tag, target_label):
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
        over = r["frac_ood"] > ood_max
        ax1.barh(i, r["frac_ood"], height=0.56,
                 color=(FAIL if over else PASS_), edgecolor=SURFACE,
                 linewidth=1.2, zorder=2)
        if np.isfinite(r.get("frac_ood_sd", np.nan)):
            ax1.plot([max(0, r["frac_ood"] - r["frac_ood_sd"]),
                      r["frac_ood"] + r["frac_ood_sd"]], [i, i],
                     color=INK_2, lw=1.1, alpha=0.55, zorder=3,
                     solid_capstyle="butt")
        # Status never travels by colour alone: the failing bars say so.
        label = f"{r['frac_ood']:.1%}" + ("  over limit" if over else "")
        ax1.annotate(label, xy=(r["frac_ood"] + r.get("frac_ood_sd", 0) + 0.004, i),
                     fontsize=8.5, color=(FAIL if over else INK_2),
                     va="center", ha="left", zorder=4)
    ax1.axvline(nominal, color=BASELINE, lw=1.3, zorder=1)
    ax1.axvline(ood_max, color=MUTED, lw=1.1, ls=(0, (4, 3)), zorder=1)
    ax1.annotate(f"nominal {nominal:.0%}", xy=(nominal, len(d) - 0.35),
                 xytext=(3, 0), textcoords="offset points", fontsize=8,
                 color=MUTED, ha="left", va="center")
    ax1.annotate(f"pre-registered limit {ood_max:.0%}",
                 xy=(ood_max, len(d) - 0.35), xytext=(3, 0),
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
        v = r["label_recall"]
        if not np.isfinite(v):
            ax2.annotate("no cells named", xy=(0.01, i), fontsize=8,
                         color=MUTED, va="center", ha="left")
            continue
        under = v < rec_min
        ax2.barh(i, v, height=0.56, color=(FAIL if under else PASS_),
                 edgecolor=SURFACE, linewidth=1.2, zorder=2)
        ax2.annotate(f"{v:.0%}" + ("  unreliable" if under else ""),
                     xy=(v + 0.012, i), fontsize=8.5,
                     color=(FAIL if under else INK_2), va="center", ha="left",
                     zorder=4)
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
                            (FAIL, "outside it"))]
    fig.legend(handles=handles, frameon=False, fontsize=9, ncol=2,
               loc="lower center", bbox_to_anchor=(0.5, -0.01), labelcolor=INK_2)
    fig.suptitle(f"Is the no-match rule type-neutral? — {tag}", fontsize=12.5,
                 color=INK, x=0.012, ha="left", y=0.995)
    fig.subplots_adjust(left=0.19, right=0.98, top=0.90, bottom=0.13)
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_ood_calibration_{tag}.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def verdict(df, target_label):
    """Pre-registered thresholds applied. No judgement calls here on purpose."""
    ood_max = THRESHOLDS["ood_type_neutral_max"]
    rec_min = THRESHOLDS["ood_label_recall_min"]
    fp_max = THRESHOLDS["ood_max_false_on_target"]
    other = df[~df["is_target"]]
    return {
        "unfair_types": other.loc[other["frac_ood"] > ood_max, "cell_type"].tolist(),
        "unreliable_labels": other.loc[
            other["label_recall"] < rec_min, "cell_type"].tolist(),
        "leaky_types": other.loc[
            other["frac_called_target"] > fp_max, "cell_type"].tolist(),
        "target_rate": float(df.loc[df["is_target"], "frac_ood"].iloc[0])
        if df["is_target"].any() else float("nan"),
    }


def write_report(outdir, tag, df, v, target_label, meta):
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

    L += ["## What this changes, depending on the answer\n",
          "If `Basal` is among the unfair types, the composition report's OOD",
          "fraction for the engineered populations is inflated by however much",
          "of it is basal-like, and the headline “a quarter to a third match",
          "nothing” must be restated as “match nothing *under a threshold",
          "calibrated on AT2*”. The fix is not to loosen the threshold, which",
          "would make every number incomparable with the runs already done, but",
          "to report the OOD fraction alongside the per-type rates from this",
          "table so a reader can see what the rule costs each type.\n",
          "If no type is flagged, the OOD fraction is a property of the cells",
          "and the existing readings stand as written.\n",
          "## Numbers\n",
          df.to_markdown(index=False, floatfmt=".3f"), "\n",
          "## What this cannot do\n",
          "Every query cell here is annotated by the atlas, so this measures",
          "the rule against *the reference's own* idea of each cell type. A",
          "type whose HLCA annotation is itself heterogeneous -- a grab-bag --",
          "will look unfairly treated when the annotation is what is loose.",
          "`Rare` is excluded by default for exactly this reason.\n",
          "The rule is checked on held-out primary cells. It says nothing about",
          "how it behaves on a cell state absent from the atlas, which is the",
          "case the engineered populations are actually in.\n"]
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
    ap.add_argument("--max-per-study-other", type=int, default=100)
    ap.add_argument("--exclude-types", nargs="*", default=["Rare"])
    ap.add_argument("--min-cells-per-type", type=int, default=300)
    ap.add_argument("--min-studies-per-type", type=int, default=3)
    ap.add_argument("--min-target-per-study", type=int, default=100)
    ap.add_argument("--ood-quantile", type=float, default=0.99)
    ap.add_argument("--vote-rule", default="plurality",
                    choices=["plurality", "majority"])
    ap.add_argument("--n-repeats", type=int, default=8)
    ap.add_argument("--n-eval", type=int, default=800)
    ap.add_argument("--min-query-cells", type=int, default=30)
    ap.add_argument("--pca-components", type=int, default=30)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    ap.add_argument("--tag", default="ood")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    ref_M, ref_var, ref_study, ref_label, target_label = load_multitype_reference(
        args.h5ad, args.cell_type_col, args.study_col,
        LINEAGE_PATTERNS[args.lineage],
        args.max_per_study_target, args.max_per_study_other,
        args.min_cells_per_type, args.min_studies_per_type, args.exclude_types)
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
        min_target_per_study=args.min_target_per_study,
        min_query_cells=args.min_query_cells, return_folds=True)
    print("\n" + df.to_string(index=False))

    v = verdict(df, target_label)
    print(f"\ntarget {target_label!r} OOD rate: {v['target_rate']:.1%} "
          f"(nominal {THRESHOLDS['ood_nominal_rate']:.0%})")
    for key, msg in (("unfair_types", "types the threshold is unfair to"),
                     ("unreliable_labels", "types whose label is not trustworthy"),
                     ("leaky_types", "types leaking into the on-target call")):
        print(f"{msg}: " + (", ".join(v[key]) if v[key] else "none"))

    df.to_csv(outdir / f"ood_calibration_{args.tag}.csv", index=False)
    folds.to_csv(outdir / f"ood_calibration_{args.tag}_folds.csv", index=False)
    try:
        make_figure(df, outdir, args.tag, target_label)
    except ImportError:
        print("matplotlib unavailable; no figure", file=sys.stderr)
    write_report(outdir, args.tag, df, v, target_label,
                 {"n_ref": ref_M.shape[0], "n_types": len(np.unique(ref_label)),
                  "n_studies": len(np.unique(ref_study)),
                  "ood_quantile": args.ood_quantile})
    print(f"\nwrote {outdir}/ood_calibration_{args.tag}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
