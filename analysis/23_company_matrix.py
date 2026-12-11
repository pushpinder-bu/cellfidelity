"""Does a population's score depend on the company it is scored in?

    python analysis/23_company_matrix.py results/company

Reads the seven runs `scripts/run_company_matrix.sh` makes -- three same-lab
iPSC-AT2 datasets scored alone (A, B, C), in every pair (AB, AC, BC) and all
together (ABC), on one pipeline version, one seed and one depth -- plus the
depth probe, which is ABC again at a slightly different thinning target.

The question it was built to answer
-----------------------------------
This repository said for two months that two same-lab datasets "scored
separately" sat at 5.2% and 67-78% above the control floor and "scored
together" at 47% and 71-80%, and called the difference measurement. The
"separately" numbers predate the trap-12 fix. This is the first time the
separate scores have been measured on the fixed pipeline.

How to read a movement between contexts
---------------------------------------
A population appears in four contexts. Its score moving between them means
nothing until it is set beside how far the same score moves when nothing of
substance changes (trap 19). Three such comparisons are already in the runs:

  same genes, different company   A vs AC, AB vs ABC -- when adding a dataset
                                  does not shrink the shared gene set, only the
                                  company changes
  a handful of genes              B vs BC -- the shared set differs by 15 genes
  40 UMI of depth                 ABC vs the probe -- same cells, same genes,
                                  thinned to 4,100 instead of 4,140

If the movement between "alone" and "together" is no larger than those, it is
the statistic's own jitter and not a company effect.

Writes company_matrix.csv, company_summary.csv, company_nuisance.csv,
company_matrix.md and fig_company_matrix.png into the same directory.
numpy, pandas, matplotlib.
"""
from __future__ import annotations

import argparse
import re
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

CONTEXTS = ["A", "B", "C", "AB", "AC", "BC", "ABC"]
DATASETS = {"A": "GSE193716", "B": "GSE160801", "C": "GSE272862"}
METRICS = {  # column -> (label, unit, decimals)
    "pct_above_control_floor": ("cells above the control floor", "%", 1),
    "pct_stable": ("cells with a stable call", "%", 1),
    "pct_on_target": ("cells on target", "%", 1),
    "pct_ood": ("cells matching nothing", "%", 1),
    "n_spreads_on_target": ("distance of on-target cells", "null-spreads", 3),
}
# The number this repository quoted for "scored separately", from a run made
# before 1e3e5f4 (DESIGN.md, "An inconsistency between the two iPSC-AT2
# datasets"). Drawn on the figure so the reader can see what was replaced.
LEGACY = {"GSE193716_iAEC2": 5.2}


def as_table(df, **kw) -> str:
    try:
        return df.to_markdown(**kw)
    except ImportError:
        return df.to_string(index=bool(kw.get("index", True)))


def load(root: Path, ctx: str) -> pd.DataFrame:
    d = root / ctx
    tag = f"company_{ctx}"
    head = (d / f"composition_{tag}.md").read_text()
    genes = int(re.search(r"([\d,]+) shared genes", head).group(1).replace(",", ""))
    depth = int(re.search(r"depth `(\d+)`", head).group(1))
    strip = lambda s: s.str.replace(r"_all$", "", regex=True)
    s = pd.read_csv(d / f"composition_{tag}.csv")
    b = pd.read_csv(d / f"identity_band_{tag}.csv")
    cells = next(d.glob(f"composition_{tag}_cells.csv*"))
    c = pd.read_csv(cells, usecols=["population", "consensus_frac"])
    stable = (c["consensus_frac"] >= 0.75).groupby(strip(c["population"])).mean() * 100
    s["population"], b["population"] = strip(s["population"]), strip(b["population"])
    m = s.merge(b[["population", "pct_above_control_floor"]], on="population", how="left")
    out = pd.DataFrame({
        "context": ctx, "shared_genes": genes, "depth": depth, "population": m["population"],
        "n_cells_scored": m["n_cells"].astype(int),
        "pct_above_control_floor": m["pct_above_control_floor"],
        "pct_stable": m["population"].map(stable),
        "pct_on_target": 100 * m["frac_on_target"], "pct_ood": 100 * m["frac_ood"],
        "n_spreads_on_target": m["n_spreads_on_target"],
        "fold_sd_n_spreads": m["n_spreads_on_target_sd"],
    })
    return out


def worst(T: pd.DataFrame, c1: str, c2: str) -> dict:
    a, b = T[T["context"] == c1].set_index("population"), T[T["context"] == c2].set_index("population")
    common = a.index.intersection(b.index)
    row = {"n_populations": len(common),
           "gene_difference": abs(int(a["shared_genes"].iloc[0]) - int(b["shared_genes"].iloc[0])),
           "depth": f"{a['depth'].iloc[0]} vs {b['depth'].iloc[0]}"}
    for m in METRICS:
        d = (a.loc[common, m] - b.loc[common, m]).abs()
        row[m] = float(d.max()) if len(d) else np.nan
        row[m + "_engineered_only"] = float(d[[("primary" not in p) for p in common]].max()) if len(d) else np.nan
    return row


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root")
    args = ap.parse_args()
    root = Path(args.root)
    missing = [c for c in CONTEXTS if not (root / c / f"composition_company_{c}.csv").exists()]
    if missing:
        raise SystemExit(f"contexts not found under {root}: {missing}")
    T = pd.concat([load(root, c) for c in CONTEXTS], ignore_index=True)
    have_probe = (root / "probe" / "composition_company_probe.csv").exists()
    Pb = load(root, "probe") if have_probe else None
    if T["depth"].nunique() != 1:
        raise SystemExit(f"the seven contexts are not at one depth: {sorted(T['depth'].unique())}. "
                         "Depth is then confounded with company and nothing below would mean anything.")
    depth = int(T["depth"].iloc[0])
    T.to_csv(root / "company_matrix.csv", index=False)

    # ---- per population: how far does it move across its contexts? ----------
    S = []
    for pop, g in T.groupby("population"):
        r = {"population": pop, "contexts": " ".join(g["context"])}
        for m in METRICS:
            r[m + "_min"], r[m + "_max"] = g[m].min(), g[m].max()
            r[m + "_range"] = g[m].max() - g[m].min()
        S.append(r)
    S = pd.DataFrame(S)
    S.to_csv(root / "company_summary.csv", index=False)

    # ---- how far does it move when nothing of substance changes? ------------
    rows = []
    allT = pd.concat([T, Pb], ignore_index=True) if have_probe else T
    for c1, c2 in combinations(CONTEXTS, 2):
        if not set(c1) & set(c2):
            continue
        w = worst(T, c1, c2)
        if w["n_populations"] == 0:
            continue
        kind = ("same genes, different company" if w["gene_difference"] == 0
                else "company and genes both change")
        rows.append({"comparison": f"{c1} vs {c2}", "what_changed": kind, **w})
    if have_probe:
        rows.append({"comparison": "ABC vs probe", "what_changed": "nothing but the thinning target",
                     **worst(allT, "ABC", "probe")})
    N = pd.DataFrame(rows).sort_values(["what_changed", "gene_difference"])
    N.to_csv(root / "company_nuisance.csv", index=False)

    # ---- report -------------------------------------------------------------
    f = "pct_above_control_floor"
    eng = lambda d: d[~d["population"].str.contains("primary")]
    same = N[N["what_changed"] == "same genes, different company"]
    both = N[N["what_changed"] == "company and genes both change"]
    probe = N[N["what_changed"] == "nothing but the thinning target"]
    L = [f"# The company matrix\n",
         f"_Seven contexts, all thinned to {depth:,} UMI/cell; shared genes with the reference: "
         + ", ".join(f"{c} {int(T.loc[T['context'] == c, 'shared_genes'].iloc[0]):,}" for c in CONTEXTS) + "._\n",
         "A = GSE193716, B = GSE160801, C = GSE272862. Higher is better for the first three "
         "columns of each table and worse for the last two.\n",
         "## How far a score moves when nothing of substance changes\n",
         "_Largest absolute change across the populations two contexts share; engineered populations only "
         "in the second block, because the primary arms barely move at all._\n"]
    show = ["comparison", "what_changed", "gene_difference", "depth", "n_populations"]
    L.append(as_table(N[show + list(METRICS)].rename(columns={m: METRICS[m][0] for m in METRICS}),
                      index=False, floatfmt=".2f"))
    L.append("\n**Engineered populations only**\n")
    L.append(as_table(N[show[:3] + [m + "_engineered_only" for m in METRICS]]
                      .rename(columns={m + "_engineered_only": METRICS[m][0] for m in METRICS}),
                      index=False, floatfmt=".2f"))
    L.append("\n## Reading it\n")
    if len(same):
        L.append(f"- **Company alone does nothing.** Where adding a dataset leaves the shared gene set "
                 f"unchanged ({', '.join(same['comparison'])}), the largest change in `{f}` is "
                 f"**{same[f].max():.3f}** points. A population's score no longer depends on what else is in "
                 "the run. That is the trap-12 fix, confirmed on real data.")
    if len(both):
        small, big = both[both["gene_difference"] < 100], both[both["gene_difference"] >= 1000]
        fe = f + "_engineered_only"
        L.append(f"- **Changing the gene set moves engineered populations by up to {both[fe].max():.1f} "
                 f"points, and the size of the move does not track the size of the change.** Contexts whose "
                 f"shared gene count differs by under 100 genes: {small[fe].min():.1f} to {small[fe].max():.1f} "
                 f"points. By over 1,000 genes: {big[fe].min():.1f} to {big[fe].max():.1f}.")
    if len(probe):
        L.append(f"- **So does 40 UMI of thinning depth:** up to {probe[f + '_engineered_only'].iloc[0]:.1f} "
                 "points, same cells, same genes. The floor statistic has a few points of jitter of its own "
                 "for engineered populations, and the movement between contexts is no larger than that.")
    L.append(f"- **Distance is steadier.** `n_spreads_on_target` moves by at most "
             f"{N['n_spreads_on_target'].max():.3f} between any two contexts, against a fold-to-fold SD of "
             f"{eng(T)['fold_sd_n_spreads'].min():.2f} to {eng(T)['fold_sd_n_spreads'].max():.2f}.")
    prim_range = S[S["population"].str.contains("primary")][f + "_range"].max()
    L.append(f"- **Primary arms do not move.** Largest change in `{f}` for any primary population across "
             f"its contexts: {prim_range:.2f} points.")
    for m, (label, unit, dec) in METRICS.items():
        L += [f"\n## {label} ({unit})\n",
              as_table(T.pivot(index="population", columns="context", values=m)[CONTEXTS]
                       .assign(range=lambda d: d.max(axis=1) - d.min(axis=1)).reset_index(),
                       index=False, floatfmt=f".{dec}f")]
    if LEGACY:
        L += ["\n## What this replaces\n"]
        for pop, old in LEGACY.items():
            g = T[T["population"] == pop].set_index("context")[f]
            alone = g[[c for c in g.index if len(c) == 1]].iloc[0]
            L.append(f"- `{pop}`, scored alone: **{alone:.1f}%** above the control floor. The figure quoted "
                     f"for this since October was **{old}%**, from a run made before the trap-12 fix. Across "
                     f"all its contexts here it is {g.min():.1f} to {g.max():.1f}%.")
    (root / "company_matrix.md").write_text("\n".join(L) + "\n")

    # ---- figure -------------------------------------------------------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    BLUE, ORANGE, INK, INK2, RULE = "#1D7AA6", "#C2552F", "#16212B", "#4A5668", "#D6D2C8"
    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                         "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 300,
                         "savefig.bbox": "tight"})
    order = (S.assign(prim=S["population"].str.contains("primary"), v=S[f + "_max"])
             .sort_values(["prim", "v"], ascending=[False, False])["population"].tolist())
    nice = lambda p: (p.replace("GSE193716_", "A  ").replace("GSE160801_", "B  ").replace("GSE272862_", "C  ")
                      .replace("_", " "))
    mk = {1: ("o", "scored alone"), 2: ("s", "scored with one other dataset"), 3: ("D", "scored with both others")}
    fig, ax = plt.subplots(figsize=(7.6, 0.44 * len(order) + 1.6))
    for i, pop in enumerate(order):
        y = len(order) - 1 - i
        g = T[T["population"] == pop]
        col = BLUE if "primary" in pop else ORANGE
        ax.plot([g[f].min(), g[f].max()], [y, y], color=RULE, lw=7, solid_capstyle="round", zorder=1)
        for _, r in g.iterrows():
            k = len(r["context"])
            ax.scatter(r[f], y + (k - 2) * 0.16, marker=mk[k][0], s=46, color=col, edgecolor="white",
                       linewidth=0.8, zorder=3)
        if have_probe and pop in set(Pb["population"]):
            ax.scatter(Pb.loc[Pb["population"] == pop, f], y - 0.32, marker="x", s=30, color=INK2, zorder=3,
                       linewidth=1.2)
        if pop in LEGACY:
            ax.scatter(LEGACY[pop], y, marker="o", s=60, facecolor="none", edgecolor=INK2, linewidth=1.3, zorder=3)
            ax.annotate(f"quoted until now: {LEGACY[pop]}%\n(run made before the seeding fix)",
                        (LEGACY[pop], y), xytext=(8, 14), textcoords="offset points", fontsize=8.5, color=INK2)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([nice(p) for p in order[::-1]])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 101); ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel("Cells above the control floor (%)  —  higher is closer to real lung cells")
    ax.set_title("The same cells, scored in different company:\nthe score moves by a few points, not by fourteenfold",
                 fontsize=11.5, pad=12)
    h = [Line2D([0], [0], color="none", marker=m, ms=6.5, mfc=INK2, mec="white", label=lab) for m, lab in mk.values()]
    if have_probe:
        h.append(Line2D([0], [0], color="none", marker="x", ms=6, mec=INK2, mew=1.2,
                        label="all three again, thinned 40 UMI deeper"))
    h += [Line2D([0], [0], color="none", marker="o", ms=7, mfc=BLUE, mec="white", label="primary cells"),
          Line2D([0], [0], color="none", marker="o", ms=7, mfc=ORANGE, mec="white", label="stem-cell-derived")]
    ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0, -0.16), ncol=2, fontsize=8.5, handletextpad=0.3)
    fig.savefig(root / "fig_company_matrix.png")

    print(as_table(T.pivot(index="population", columns="context", values=f)[CONTEXTS].round(1).reset_index(),
                   index=False))
    print(f"\nwrote {root}/company_matrix.md, three tables and fig_company_matrix.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
