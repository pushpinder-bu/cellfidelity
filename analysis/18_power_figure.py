"""What the design can and cannot resolve: reference studies versus lines.

Two panels, because the answer is an asymmetry:

A. Smallest detectable shift against the number of reference studies. It
   flattens -- between-study heterogeneity is a property of the field, not
   something more studies average away. Ciliated is shown twice, with and
   without nasal tissue, because the nasal cells inflate its null.
B. The same quantity against the number of independent lines. No plateau:
   clean 1/sqrt(n). Lines are the binding constraint, which is the paper's
   argument, measured.

Usage:
    python analysis/18_power_figure.py <results-root> <out.png>
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]
                      / "results/presentation_2026-10-12/figure_scripts"))
from vizstyle import INK, INK2, MUTED, GRID, C1, C2, C3, SURFACE  # noqa: E402

# (label, directory, csv name, colour, linestyle)
SERIES = [
    ("AT1", "study_count_AT1_n25", "study_count_AT1.csv", C1, "-"),
    ("AT2", "study_count_AT2_n25", "study_count_AT2.csv", C2, "-"),
    ("Ciliated", "study_count_ciliated_cap200", "study_count_ciliated.csv", C3, "-"),
    ("Ciliated, airway only", "study_count_ciliated_nonose",
     "study_count_ciliated_nonose_recovered.csv", C3, "--"),
]
LINE_COUNTS = [3, 5, 10, 20]


def load(root: Path, d, name) -> pd.DataFrame:
    """Look in the series' own directory, then at the root of the results tree.

    A clean-clone test caught this dropping a series without failing: the file
    had moved into a subdirectory and the figure simply rendered one line
    short, which looks complete."""
    for p in ([root / d / name] if d else []) + [root / name]:
        if p.exists():
            return pd.read_csv(p)
    return pd.DataFrame()


def main(root: Path, out: Path) -> int:
    data = {lab: load(root, d, n) for lab, d, n, _, _ in SERIES}
    missing = [lab for lab, df in data.items() if df.empty]
    for lab, df in data.items():
        print(f"{lab:24s} {'MISSING' if df.empty else str(len(df)) + ' rows'}")
    if missing:
        print(f"\n!! {len(missing)} series missing: {missing}\n"
              f"!! the figure will render without them and look complete.\n",
              file=sys.stderr)

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(12.6, 5.9))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.755, bottom=0.145,
                        wspace=0.26)

    # ---- A: versus reference studies ------------------------------------
    for lab, _, _, col, ls in SERIES:
        df = data[lab]
        if df.empty:
            continue
        g = (df.dropna(subset=["shift_n5"]).groupby("n_studies")["shift_n5"]
               .agg(["median", "count",
                     lambda s: s.quantile(0.1), lambda s: s.quantile(0.9)]))
        g.columns = ["median", "count", "lo", "hi"]
        g = g[g["count"] >= 20]
        if g.empty:
            continue
        axA.fill_between(g.index, g["lo"], g["hi"], color=col, alpha=0.11,
                         linewidth=0, zorder=2)
        axA.plot(g.index, g["median"], color=col, ls=ls, lw=2.0, marker="o",
                 ms=6, mec=SURFACE, mew=1.4, label=lab, zorder=3)
        x = g.index[-1]
        axA.annotate(f"{g['median'].iloc[-1]:.3f}", (x, g["median"].iloc[-1]),
                     xytext=(8, -2), textcoords="offset points", fontsize=9.5,
                     color=col, fontweight="bold", va="center")
    axA.set_xlabel("reference studies in the atlas", color=INK2)
    axA.set_ylabel("smallest detectable shift\n(null-spreads, 5 lines)",
                   color=INK2)
    axA.set_title("More reference studies stop helping", pad=14)
    axA.set_xlim(2.3, 12.6)
    axA.set_ylim(0, 0.62)
    axA.set_xticks([3, 5, 7, 9, 11])
    axA.legend(frameon=False, fontsize=9.5, loc="lower left", labelcolor=INK2)

    # ---- B: versus independent lines ------------------------------------
    for lab, _, _, col, ls in SERIES:
        df = data[lab]
        if df.empty:
            continue
        k = int(df["n_studies"].max())
        sub = df[df["n_studies"] == k]
        med = [sub[f"shift_n{n}"].median() for n in LINE_COUNTS
               if f"shift_n{n}" in sub]
        ns = [n for n in LINE_COUNTS if f"shift_n{n}" in sub]
        if not med:
            continue
        axB.plot(ns, med, color=col, ls=ls, lw=2.0, marker="o", ms=6,
                 mec=SURFACE, mew=1.4, label=f"{lab} (k={k})", zorder=3)
    # a 1/sqrt(n) reference anchored at the AT2 five-line value
    anchor = data["AT2"]
    if not anchor.empty:
        k = int(anchor["n_studies"].max())
        a5 = anchor[anchor["n_studies"] == k]["shift_n5"].median()
        xs = np.linspace(3, 20, 60)
        axB.plot(xs, a5 * np.sqrt(5 / xs), color=MUTED, lw=1.3, ls=":",
                 zorder=1)
        axB.annotate(r"$1/\sqrt{n}$", (14, a5 * np.sqrt(5 / 14)),
                     xytext=(6, -17), textcoords="offset points",
                     fontsize=10, color=MUTED, style="italic")
    axB.set_xlabel("independent iPSC lines", color=INK2)
    axB.set_ylabel("smallest detectable shift (null-spreads)", color=INK2)
    axB.set_title("More lines keep helping", pad=14)
    axB.set_xticks(LINE_COUNTS)
    axB.set_xlim(2.3, 21.5)
    axB.set_ylim(0, 0.62)
    axB.legend(frameon=False, fontsize=9.5, loc="upper right", labelcolor=INK2)

    for ax in (axA, axB):
        ax.yaxis.grid(True, color=GRID, lw=0.8, zorder=0)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    fig.suptitle("Study-count calibration: what the design can resolve",
                 fontsize=14.5, fontweight="bold", color=INK, y=0.965)
    fig.text(0.5, 0.878,
             "Median over 25 repetitions per point; shaded band is the 10th-90th "
             "percentile across repetitions. A shift is in null-spread units, "
             "where a calibrated population scores 0.5.",
             ha="center", fontsize=9.5, color=MUTED)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200)
    fig.savefig(out.with_suffix(".pdf"))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(Path(sys.argv[1]), Path(sys.argv[2])))
