"""Reference density QC -- run this BEFORE interpreting any fidelity score.

Why this exists
---------------
The calibrated fidelity percentile is not scale-free in how many reference cells
each study contributes for the target cell type. On simulated data where the
engineered lines had NO true gap, scoring them against the study-level null gave:

    30 cells per study per cell type   ->  +0.51   (scores inflated)
    100 cells per study per cell type  ->  +0.39
    200 cells per study per cell type  ->  -0.17   (scores deflated)

The sign flips. That is large enough to invent or erase a fidelity gap on its
own, and nothing inside a single analysis reveals it. So before any lineage is
scored, two questions must be answered for it:

1. Coverage -- how many studies contribute an adequate population of this cell
   type? The binding number is *studies*, not total cells: a type with 50,000
   cells concentrated in two studies is worse than one with 8,000 spread across
   fourteen, because the null is built across studies.
2. Bias -- at the density the reference actually provides, how far from 0.5 does
   a genuine held-out primary population score?

This script answers (1) and produces the figures and report for it. (2) needs
expression data and is built once (1) says which lineages are viable.

Outputs
-------
    <outdir>/fig1_why_density_matters.{png,pdf}
    <outdir>/fig2_reference_coverage.{png,pdf}
    <outdir>/coverage_table.csv
    <outdir>/cells_per_study.csv
    <outdir>/reference_density_report.md

Usage
-----
    python analysis/00_reference_density.py --h5ad /path/to/hlca_core.h5ad
    python analysis/00_reference_density.py --h5ad ... --outdir results/density

Reads `obs` only, in backed mode, so it runs in seconds on the full HLCA.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd

def as_table(df, **kw) -> str:
    """Local copy of cellfidelity.io.as_table -- this script depends only on
    pandas, and a missing `tabulate` must never discard a finished run."""
    try:
        return df.to_markdown(**kw)
    except ImportError:
        return df.to_string(index=bool(kw.get("index", True)))
# --------------------------------------------------------------------------
# configuration
# --------------------------------------------------------------------------

# Two different vocabularies are in play and the patterns must cover both:
#   * CELLxGENE CL ontology  -- "type II pneumocyte", "respiratory basal cell"
#   * HLCA ann_level_1..5    -- "AT2", "Basal resting", "EC capillary",
#                               "Multiciliated lineage"
# Patterns are matched as lowercase substrings, deliberately loose, because a
# missed lineage is worse than an over-broad one: the match is PRINTED and
# written into the report, so over-matching is visible and correctable while a
# silent NO MATCH would quietly drop a lineage from the analysis.
TARGET_LINEAGES = {
    "AT2": ["type ii pneumocyte", "alveolar type 2", "at2", "pulmonary alveolar type 2"],
    "AT1": ["type i pneumocyte", "alveolar type 1", "at1", "pulmonary alveolar type 1"],
    "basal": ["basal"],          # covers 'basal cell', 'Basal resting', 'Suprabasal'
    "endothelial": ["endothelial", "ec ", "ec_"],   # 'EC capillary', 'EC venous', ...
    "ciliated": ["ciliated"],    # covers 'Multiciliated lineage'
}

DENSITY_LADDER = (25, 50, 100, 200, 400)

#: Provisional. Revisit once the bias ladder has been measured on real data.
MIN_CELLS_PER_STUDY = 100
STUDIES_GOOD = 8
STUDIES_MARGINAL = 5

#: Simulated bias, from DESIGN.md trap 4. Motivates the whole QC.
SIM_DENSITY = (30, 100, 200)
SIM_OFFSET = (0.51, 0.39, -0.17)

# Light-mode tokens from the project's chart palette.
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
BASELINE = "#c3c2b7"
SURFACE = "#fcfcfb"
BLUE = "#2a78d6"
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95"]


# --------------------------------------------------------------------------
# computation
# --------------------------------------------------------------------------

def match_lineage(labels) -> dict:
    """Map each target lineage to the reference annotation labels it covers."""
    lower = {str(c): str(c).lower() for c in labels}
    return {
        lineage: sorted(c for c, lc in lower.items() if any(p in lc for p in pats))
        for lineage, pats in TARGET_LINEAGES.items()
    }


def per_study_counts(obs, mapping, cell_type_col, study_col) -> pd.DataFrame:
    """Long table: one row per (lineage, study) with its cell count."""
    rows = []
    for lineage, labels in mapping.items():
        if not labels:
            continue
        sub = obs[obs[cell_type_col].isin(labels)]
        counts = sub.groupby(study_col, observed=True).size()
        for study, n in counts.items():
            if n > 0:
                rows.append({"lineage": lineage, "study": str(study), "n_cells": int(n)})
    return pd.DataFrame(rows)


def coverage_table(counts: pd.DataFrame, mapping: dict) -> pd.DataFrame:
    """How many studies clear each density rung, per lineage."""
    rows = []
    for lineage in TARGET_LINEAGES:
        sub = counts[counts["lineage"] == lineage]["n_cells"]
        row = {
            "lineage": lineage,
            "matched_labels": len(mapping.get(lineage, [])),
            "total_cells": int(sub.sum()),
            "n_studies_any": int(len(sub)),
            "median_cells_per_study": int(sub.median()) if len(sub) else 0,
            "max_cells_per_study": int(sub.max()) if len(sub) else 0,
        }
        for n in DENSITY_LADDER:
            row[f"studies_ge_{n}"] = int((sub >= n).sum())
        rows.append(row)
    return pd.DataFrame(rows).set_index("lineage")


def verdict(n_studies_ge_min: int) -> tuple:
    """Provisional usability call, with the reason attached."""
    if n_studies_ge_min >= STUDIES_GOOD:
        return ("usable", f"{n_studies_ge_min} studies clear {MIN_CELLS_PER_STUDY} "
                          "cells -- enough to build a cross-study null")
    if n_studies_ge_min >= STUDIES_MARGINAL:
        return ("marginal", f"only {n_studies_ge_min} studies clear "
                            f"{MIN_CELLS_PER_STUDY} cells -- null will be coarse "
                            "and bimodal, report wide intervals")
    return ("not usable", f"{n_studies_ge_min} studies clear {MIN_CELLS_PER_STUDY} "
                          "cells -- too few to calibrate against; do not report a "
                          "score for this lineage")


# --------------------------------------------------------------------------
# figures
# --------------------------------------------------------------------------

def _style(ax):
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(BASELINE)
        ax.spines[side].set_linewidth(1.0)
    ax.tick_params(colors=MUTED, labelsize=9, length=3, width=1.0)
    for lbl in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
        lbl.set_color(INK_2)


def fig_why_density(outdir: Path):
    """The motivating figure: simulated bias vs reference density."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.0, 4.3))
    fig.patch.set_facecolor(SURFACE)
    _style(ax)

    lo, hi = min(SIM_OFFSET), max(SIM_OFFSET)
    ax.set_ylim(lo - 0.16, hi + 0.16)
    ax.margins(x=0.16)

    ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    # The zero line is the reference the whole figure is about, so it reads
    # above the grid rather than as one more gridline.
    ax.axhline(0, color=INK_2, lw=1.4, zorder=2)
    ax.annotate("no bias", xy=(1.0, 0), xycoords=ax.get_yaxis_transform(),
                xytext=(6, 0), textcoords="offset points", fontsize=9,
                color=INK_2, va="center")

    ax.plot(SIM_DENSITY, SIM_OFFSET, color=BLUE, lw=2.0, marker="o",
            markersize=9, markeredgecolor=SURFACE, markeredgewidth=2, zorder=3)
    for i, (x, y) in enumerate(zip(SIM_DENSITY, SIM_OFFSET)):
        ha = "left" if i == 0 else ("right" if i == len(SIM_DENSITY) - 1 else "center")
        dx = 12 if i == 0 else (-12 if i == len(SIM_DENSITY) - 1 else 0)
        dy = 0 if i in (0, len(SIM_DENSITY) - 1) else 14
        ax.annotate(f"{y:+.2f}", (x, y), textcoords="offset points",
                    xytext=(dx, dy), ha=ha, va="center", fontsize=11,
                    color=INK, fontweight="medium", zorder=4)

    ax.annotate("scores inflated \u2014 a real gap is erased", xy=(0.04, 0.93),
                xycoords="axes fraction", fontsize=9.5, color=MUTED, va="top")
    ax.annotate("scores deflated \u2014 a gap is invented", xy=(0.04, 0.09),
                xycoords="axes fraction", fontsize=9.5, color=MUTED, va="bottom")

    ax.set_xlabel("reference cells per study, for the target cell type",
                  fontsize=10, color=INK_2, labelpad=8)
    ax.set_ylabel("score offset from a genuine\nprimary population", fontsize=10,
                  color=INK_2, labelpad=8)
    ax.set_xticks(SIM_DENSITY)
    ax.set_xticklabels([str(d) for d in SIM_DENSITY], fontsize=10)

    ax.set_title("Reference density changes the score,\nand flips its sign",
                 fontsize=12.5, color=INK, loc="left", pad=26, linespacing=1.35)
    ax.annotate("simulated data, true fidelity gap = zero", xy=(0, 1.02),
                xycoords="axes fraction", fontsize=9.5, color=MUTED, va="bottom")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig1_why_density_matters.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def fig_coverage(counts: pd.DataFrame, cov: pd.DataFrame, outdir: Path):
    """Panel A: cells per study per lineage. Panel B: studies clearing each rung."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    lineages = [l for l in TARGET_LINEAGES if l in set(counts["lineage"])]
    if not lineages:
        return
    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(11.5, 0.72 * len(lineages) + 3.0),
        gridspec_kw={"width_ratios": [1.25, 1.0]},
    )
    fig.patch.set_facecolor(SURFACE)

    # ---- Panel A: one dot per study -------------------------------------
    _style(axA)
    rng = np.random.default_rng(0)
    for i, lineage in enumerate(lineages):
        vals = counts.loc[counts["lineage"] == lineage, "n_cells"].values
        jitter = rng.uniform(-0.13, 0.13, size=len(vals))
        axA.scatter(vals, np.full(len(vals), i) + jitter, s=46, color=BLUE,
                    alpha=0.75, edgecolor=SURFACE, linewidth=1.2, zorder=3)
        axA.annotate(f"{len(vals)} studies", (1.0, i), xycoords=("axes fraction", "data"),
                     xytext=(6, 0), textcoords="offset points", va="center",
                     fontsize=9, color=MUTED)

    for thr in (MIN_CELLS_PER_STUDY, 200):
        axA.axvline(thr, color=MUTED, lw=1.0, ls=(0, (4, 3)), zorder=2)
        axA.annotate(f"{thr}", xy=(thr, 0.0), xycoords=axA.get_xaxis_transform(),
                     xytext=(0, -26), textcoords="offset points", fontsize=9,
                     color=MUTED, ha="center", va="top")

    axA.set_xscale("log")
    axA.set_yticks(range(len(lineages)))
    axA.set_yticklabels(lineages, fontsize=10)
    axA.set_ylim(-0.6, len(lineages) - 0.4)
    axA.invert_yaxis()
    axA.set_xlabel("cells contributed by each study (log scale)", fontsize=10,
                   color=INK_2, labelpad=22)
    axA.set_title("A  Every study is one dot", fontsize=11, color=INK, loc="left", pad=10)
    axA.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    axA.set_axisbelow(True)

    # ---- Panel B: studies clearing each rung ----------------------------
    cmap = LinearSegmentedColormap.from_list("seq_blue", SEQ)
    mat = cov.loc[lineages, [f"studies_ge_{n}" for n in DENSITY_LADDER]].values.astype(float)
    vmax = max(mat.max(), 1)
    axB.imshow(mat, cmap=cmap, vmin=0, vmax=vmax, aspect="auto")
    axB.set_xticks(range(len(DENSITY_LADDER)))
    axB.set_xticklabels([f"≥{n}" for n in DENSITY_LADDER], fontsize=9.5, color=INK_2)
    axB.set_yticks(range(len(lineages)))
    axB.set_yticklabels(lineages, fontsize=10, color=INK_2)
    axB.tick_params(colors=MUTED, length=0)
    for s in axB.spines.values():
        s.set_visible(False)
    # Numbers in every cell: the relief rule for a light sequential ramp.
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = int(mat[i, j])
            axB.text(j, i, str(v), ha="center", va="center", fontsize=10.5,
                     color="#ffffff" if v > 0.6 * vmax else INK)
    axB.set_xlabel("cells per study threshold", fontsize=10, color=INK_2, labelpad=8)
    axB.set_title("B  Number of studies clearing each threshold", fontsize=11,
                  color=INK, loc="left", pad=10)

    fig.suptitle("Reference coverage per lineage", fontsize=12.5, color=INK,
                 x=0.005, ha="left", y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig2_reference_coverage.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------
# report
# --------------------------------------------------------------------------

def write_report(outdir, cov, counts, mapping, meta, figures_made):
    verdicts = {l: verdict(int(cov.loc[l, f"studies_ge_{MIN_CELLS_PER_STUDY}"]))
                for l in cov.index}
    usable = [l for l, (v, _) in verdicts.items() if v == "usable"]
    marginal = [l for l, (v, _) in verdicts.items() if v == "marginal"]
    unusable = [l for l, (v, _) in verdicts.items() if v == "not usable"]

    L = []
    A = L.append
    A("# Reference density QC\n")
    A(f"_Generated {_dt.date.today().isoformat()} from `{meta['h5ad']}`_\n")
    A(f"_{meta['n_cells']:,} cells, {meta['n_studies']} studies "
      f"(`{meta['study_col']}`), {meta['n_types']} annotated cell types "
      f"(`{meta['cell_type_col']}`)_\n")
    if meta.get("filters"):
        A(f"_Subsetting applied: {', '.join('`' + f + '`' for f in meta['filters'])}_\n")

    A("## The one-paragraph version\n")
    A("A fidelity score says how far an engineered cell sits from its primary")
    A("counterpart, expressed as a percentile against genuine primary cells from")
    A("a held-out study. That percentile turns out to depend on **how many")
    A("reference cells each study contributes for the cell type being scored**.")
    A("In simulation, with no true fidelity gap at all, the score came out")
    A("**+0.51** at 30 cells per study, **+0.39** at 100, and **-0.17** at 200 --")
    A("the sign flips. So a lineage whose primary reference is thinly sampled")
    A("will produce a confident fidelity number that is an artefact of the")
    A("reference, not a property of the cells. This QC checks, per lineage,")
    A("whether the reference is dense enough to score against at all.\n")

    if figures_made:
        A("![Why density matters](fig1_why_density_matters.png)\n")
        A("**Figure 1.** Simulated bias as a function of reference density, with")
        A("the true fidelity gap set to zero. A correct score would sit on the")
        A("zero line at every density.\n")

    A("## What matters is studies, not cells\n")
    A("The null is built *across* studies: it asks what a genuine primary cell")
    A("from a study the reference has never seen looks like. So a cell type with")
    A("50,000 cells concentrated in two studies is worse for this purpose than")
    A("one with 8,000 cells spread across fourteen. **Read the `studies_ge_*`")
    A("columns below, not `total_cells`.**\n")

    if figures_made:
        A("![Reference coverage](fig2_reference_coverage.png)\n")
        A("**Figure 2.** (A) Each dot is one study's contribution to that lineage,")
        A("on a log scale; a lineage whose dots cluster left cannot support a")
        A("cross-study null however large its total. (B) The same data as counts")
        A("of studies clearing each density threshold.\n")

    A("## Coverage table\n")
    A(as_table(cov))
    A("")

    A("## Verdict per lineage\n")
    A(f"Provisional, using a working threshold of {MIN_CELLS_PER_STUDY} cells per")
    A(f"study: **usable** at ≥{STUDIES_GOOD} studies, **marginal** at")
    A(f"≥{STUDIES_MARGINAL}, **not usable** below that. These cut-offs are")
    A("judgement calls until the bias ladder is measured on this reference.\n")
    A("| lineage | verdict | reasoning |")
    A("|---|---|---|")
    for l, (v, why) in verdicts.items():
        A(f"| {l} | **{v}** | {why} |")
    A("")

    A("## What to do with this\n")
    if usable:
        A(f"- **Score these:** {', '.join(usable)}. The reference supports a")
        A("  cross-study null for them.")
    if marginal:
        A(f"- **Report these with wide intervals:** {', '.join(marginal)}. The")
        A("  study-level null is bimodal when few studies contribute, so power is")
        A("  poor and a null result means little.")
    if unusable:
        A(f"- **Do not report a score for:** {', '.join(unusable)}. Either find")
        A("  additional primary datasets for these lineages, pool a coarser")
        A("  annotation level, or drop them from the crossed design. Leaving them")
        A("  in contributes a biased column that the line effects will absorb")
        A("  unevenly.")
    A("- **Next:** run the bias ladder over the density range this reference")
    A("  actually spans, to replace the provisional thresholds above with")
    A("  measured ones.\n")

    A("## Label matching -- check this\n")
    A("Lineages were matched to annotation labels by substring. Confirm these are")
    A("the populations you meant before using anything above.\n")
    A("| lineage | matched labels |")
    A("|---|---|")
    for lineage, labels in mapping.items():
        A(f"| {lineage} | {', '.join(f'`{x}`' for x in labels) if labels else '**NO MATCH**'} |")
    A("")
    A("Endothelial in particular pools capillary, arterial, venous and lymphatic")
    A("subtypes. If the engineered counterpart targets one of those, split the")
    A("lineage and re-run -- the pooled reference will look far denser than the")
    A("one you would actually score against.\n")

    (outdir / "reference_density_report.md").write_text("\n".join(L))


# --------------------------------------------------------------------------

def inspect_obs(obs) -> None:
    """Print obs columns so the right ones can be chosen without guesswork.

    HLCA objects carry both the CELLxGENE-standardised columns (`cell_type` as a
    CL ontology label, `disease`, `donor_id`, `assay`) and the HLCA authors' own
    curated hierarchy (`ann_level_1` ... `ann_level_5`, `ann_finest_level`).
    They are not interchangeable: the CL labels are coarser and were mapped,
    while the ann_level_* hierarchy is what the HLCA team actually curated.
    """
    print(f"{len(obs):,} cells, {len(obs.columns)} obs columns\n")
    print(f"{'column':<34} {'n_unique':>9}  example values")
    print("-" * 100)
    for c in obs.columns:
        try:
            nun = obs[c].nunique()
        except TypeError:
            continue
        if nun > 200:
            ex = "(high cardinality)"
        else:
            vals = [str(v) for v in obs[c].value_counts().head(3).index]
            ex = ", ".join(vals)
        print(f"{c:<34} {nun:>9}  {ex[:58]}")

    print("\nLikely CELL TYPE columns:")
    for c in obs.columns:
        if any(k in c.lower() for k in ("cell_type", "celltype", "ann_", "annotation")):
            print(f"  --cell-type-col {c}    ({obs[c].nunique()} values)")
    print("\nLikely STUDY / BATCH columns:")
    for c in obs.columns:
        if any(k in c.lower() for k in ("dataset", "study", "batch", "sample", "donor")):
            print(f"  --study-col {c}    ({obs[c].nunique()} values)")
    print("\nIf a `disease` column is present, consider "
          "--filter disease=normal to keep the reference healthy-only.")


def main() -> int:
    ap = argparse.ArgumentParser(description="Reference density QC")
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--cell-type-col", default="cell_type")
    ap.add_argument("--study-col", default="dataset",
                    help="HLCA documents `dataset` as the batch/integration key")
    ap.add_argument("--outdir", default="results/reference_density")
    ap.add_argument("--inspect", action="store_true",
                    help="print obs columns and exit, to pick the right ones")
    ap.add_argument("--filter", action="append", default=[], metavar="COL=VALUE",
                    help="keep only rows where COL == VALUE, e.g. --filter disease=normal. Repeatable.")
    ap.add_argument("--exclude", action="append", default=[], metavar="COL=VALUE",
                    help="drop rows where COL == VALUE, e.g. --exclude tissue=nose. Repeatable.")
    args = ap.parse_args()

    try:
        import anndata as ad
    except ImportError:
        print("needs anndata:  pip install anndata", file=sys.stderr)
        return 1

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.h5ad, backed="r")
    obs = adata.obs

    if args.inspect:
        inspect_obs(obs)
        return 0

    for spec, keep in [(x, True) for x in args.filter] + [(x, False) for x in args.exclude]:
        flag = "--filter" if keep else "--exclude"
        if "=" not in spec:
            print(f"{flag} needs COL=VALUE, got {spec!r}", file=sys.stderr)
            return 1
        col, val = spec.split("=", 1)
        if col not in obs.columns:
            print(f"{flag} column {col!r} not in obs", file=sys.stderr)
            return 1
        present = sorted(set(adata.obs[col].astype(str)))
        if val not in present:
            print(f"{flag} value {val!r} not found in {col!r}. Values present: "
                  f"{present[:12]}", file=sys.stderr)
            return 1
        before = len(obs)
        match = obs[col].astype(str) == val
        obs = obs[match] if keep else obs[~match]
        print(f"{flag} {col}={val}: {before:,} -> {len(obs):,} cells")
        if obs.empty:
            print("  no cells left.", file=sys.stderr)
            return 1

    for col in (args.cell_type_col, args.study_col):
        if col not in obs.columns:
            print(f"column {col!r} not in obs.\nAvailable: {list(obs.columns)}",
                  file=sys.stderr)
            return 1

    mapping = match_lineage(obs[args.cell_type_col].unique())
    print("label matching -- CHECK THIS:")
    for lineage, labels in mapping.items():
        print(f"  {lineage:<12} {labels if labels else 'NO MATCH'}")
    print()

    counts = per_study_counts(obs, mapping, args.cell_type_col, args.study_col)
    if counts.empty:
        print("no target lineages matched any annotation label. Inspect "
              f"obs[{args.cell_type_col!r}].unique() and edit TARGET_LINEAGES.",
              file=sys.stderr)
        return 1
    cov = coverage_table(counts, mapping)

    print(cov.to_string())
    counts.to_csv(outdir / "cells_per_study.csv", index=False)
    cov.to_csv(outdir / "coverage_table.csv")

    figures_made = False
    try:
        import matplotlib
        matplotlib.use("Agg")
        fig_why_density(outdir)
        fig_coverage(counts, cov, outdir)
        figures_made = True
    except ImportError:
        print("\nmatplotlib not available -- tables and report written, no figures.",
              file=sys.stderr)

    write_report(
        outdir, cov, counts, mapping,
        {"h5ad": args.h5ad, "n_cells": len(obs),
         "n_studies": obs[args.study_col].nunique(),
         "n_types": obs[args.cell_type_col].nunique(),
         "study_col": args.study_col, "cell_type_col": args.cell_type_col,
         "filters": [f"--filter {x}" for x in args.filter]
                    + [f"--exclude {x}" for x in args.exclude]},
        figures_made,
    )
    print(f"\nwrote {outdir}/reference_density_report.md"
          f"{' + figures' if figures_made else ''}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
