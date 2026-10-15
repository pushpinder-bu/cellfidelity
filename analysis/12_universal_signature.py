"""Is there a program shared by every engineered population, and does it drive "no match"?

Two questions in one table, both asked across *populations* rather than across
cells within one.

**1. Is proliferation a signature of being engineered, or of being in a dish?**
This repository has the control that answers it. GSE193716 carries primary
cells before culture AND the cultured P0 progeny of the same two donors. If the
cultured primary arm is quiet while every engineered arm cycles, proliferation
belongs to *being engineered*. If the cultured arm cycles too, it belongs with
culture cost and must not be charged to the engineering.

Precedent and a warning, both from `REFERENCES.md`. Vértesy 2022 (Gruffi) found
a stress program in **every** brain-organoid sample and **no** fetal sample, so
a universal engineered-cell signature is a real category of finding. But
Bhaduri 2020 showed organoid stress *impairs cell-type specification*, which is
why this repository abandoned adjusting for it: the program is causally upstream
of the identity readout, so regressing it out subtracts the deficit being
measured. **Report such a program as a named axis. Do not correct for it.**

**2. Does the cycling fraction explain `frac_ood`?** HLCA core is healthy adult
lung; alveolar turnover there is near zero and the only proliferating
annotation surviving into the 22-type working reference (Lymphatic EC
proliferating) was dropped as too thin. A cycling alveolar cell therefore has no
counterpart in the reference **by construction**. If that is the mechanism,
`frac_ood` should track the cycling fraction across populations.

Caveats that are not optional
-----------------------------
Seven points, and they are **not independent**: four come from GSE160801 (two
clones x two timepoints, one 10x channel each) and three from GSE193716 (one
shared batch). Quote the correlation as description. It cannot carry a p-value.

Depth is controlled by binomial thinning, as everywhere else in this repo
(trap 10). Thinning a subset of genes is valid: with p set per cell, each entry
is Binom(count, p) independently, so the panel genes' thinned values are exactly
their marginal under a full thinning. That is what makes this cheap enough to
run without holding the whole matrix dense.

Usage
-----
    python analysis/12_universal_signature.py \\
        --cells results/fix_a/identity_map_merged_fix_a_cells.csv \\
        --composition results/fix_a/composition_merged_fix_a.csv \\
        --engineered data/merged_iat2 \\
        --outdir results/universal
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.io import load_engineered, stable_seed  # noqa: E402

PANELS = {
    "proliferating": ["MKI67", "TOP2A", "CCNB1", "UBE2C", "CDK1", "CENPF", "PCNA"],
    "stress_ISR": ["DDIT3", "ATF3", "ATF4", "HSPA5", "XBP1", "TRIB3"],
    "glycolysis_hypoxia": ["VEGFA", "SLC2A1", "LDHA", "PGK1", "BNIP3"],
    "AT2": ["SFTPC", "SFTPB", "SFTPA1", "NAPSA", "LAMP3", "ABCA3", "PGC"],
    "EMT_mesenchymal": ["VIM", "COL1A1", "FN1", "ACTA2", "SPARC"],
    "distal_progenitor": ["SOX9", "SOX4"],
    "WNT_target": ["NOTUM", "NKD1", "SP5", "AXIN2"],
}

PRIMARY_HINT = "primary"

#: label offsets, cycled so neighbouring points never share a side AND a
#: direction -- the two `corrected` arms collided with a 2-way alternation.
OFFSETS = [(10, 11), (10, -16), (-10, 11), (-10, -16)]


def thin_columns(M, cols, target: float, random_state: int = 0):
    """Binomially thin only `cols`, with p set from each cell's FULL library.

    Valid because thinning is independent per entry given the cell's p, so a
    subset's thinned values are their marginal under the full thinning.
    """
    tot = np.asarray(M.sum(axis=1)).ravel()
    p = np.clip(target / np.maximum(tot, 1.0), 0.0, 1.0)
    sub = M[:, cols]
    sub = np.asarray(sub.todense() if sparse.issparse(sub) else sub, dtype=np.int64)
    rng = np.random.default_rng([random_state, stable_seed("panel-thin")])
    out = np.empty(sub.shape, dtype=np.float32)
    for i in range(sub.shape[0]):
        out[i] = sub[i] if p[i] >= 1.0 else rng.binomial(sub[i], p[i])
    return out, tot


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cells", required=True)
    ap.add_argument("--composition", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--target-umi", type=float, default=None,
                    help="common depth; default = smallest population median")
    ap.add_argument("--min-consensus", type=float, default=0.75)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)

    cells = pd.read_csv(args.cells)
    comp = pd.read_csv(args.composition).set_index("population")
    M, genes, meta = load_engineered(Path(args.engineered))
    genes = np.asarray(genes).astype(str)
    gi = {g: i for i, g in enumerate(genes)}
    meta = meta.set_index("cell_id")

    # Join on cell_id, never on the population NAME. `analysis/06` appends
    # "_all" to a population label when there is no timepoint column, so the
    # cells table says GSE193716_iAEC2_all where the export's metadata says
    # GSE193716_iAEC2. Matching on names produced an empty intersection and a
    # table of NaN rather than an error. cell_id is the only stable key, and it
    # also drops the held-out control for free -- those rows are reference
    # cells (`primary_ref:*`), which are not in the engineered export at all.
    n_before = len(cells)
    cells = cells[cells["cell_id"].isin(meta.index)].copy()
    dropped = n_before - len(cells)
    if dropped:
        print(f"  {dropped:,} cells not in the export (the held-out reference "
              "control), excluded")
    if cells.empty:
        raise SystemExit(
            "no cell_id in the cells table matches the export. The two must "
            "come from the same merge.")
    pops = sorted(cells["population"].unique())
    pos = meta.index.get_indexer(cells["cell_id"])

    panel_cols, panel_of = [], {}
    for name, panel in PANELS.items():
        present = [g for g in panel if g in gi]
        missing = [g for g in panel if g not in gi]
        if missing:
            print(f"  {name}: not in the export, dropped -> {missing}")
        panel_of[name] = present
        panel_cols += present
    panel_cols = sorted(set(panel_cols))
    col_idx = [gi[g] for g in panel_cols]

    tot_all = np.asarray(M.sum(axis=1)).ravel()
    med = pd.Series(tot_all[pos]).groupby(cells["population"].to_numpy()).median()
    target = float(args.target_umi) if args.target_umi else float(med.min())
    print(f"\nmedian UMI per population (pre-thinning):")
    print(med.round(0).to_string())
    print(f"\nthinning the panel genes to a common {target:,.0f} UMI/cell")

    Y, _ = thin_columns(M[pos], col_idx, target)
    X = np.log1p(Y / target * 1e4)
    pcol = {g: k for k, g in enumerate(panel_cols)}

    rows = []
    for p in pops:
        m = (cells["population"] == p).to_numpy()
        r = {"population": p, "n_cells": int(m.sum()),
             "is_primary": PRIMARY_HINT in p.lower(),
             "median_umi_prethin": float(med[p])}
        for name, panel in panel_of.items():
            if panel:
                r[name] = float(X[m][:, [pcol[g] for g in panel]].mean())
        r["pct_MKI67_pos"] = (100 * (Y[m][:, pcol["MKI67"]] > 0).mean()
                              if "MKI67" in pcol else np.nan)
        r["pct_TOP2A_pos"] = (100 * (Y[m][:, pcol["TOP2A"]] > 0).mean()
                              if "TOP2A" in pcol else np.nan)
        sub = cells[m]
        r["frac_unstable"] = float((sub["consensus_frac"] < args.min_consensus).mean())
        if p in comp.index:
            r["frac_ood"] = float(comp.loc[p, "frac_ood"])
            r["frac_on_target"] = float(comp.loc[p, "frac_on_target"])
            r["n_spreads_on_target"] = float(comp.loc[p, "n_spreads_on_target"])
        rows.append(r)

    df = pd.DataFrame(rows)
    if "proliferating" not in df:
        raise SystemExit(
            "the proliferating panel has no genes in this export; cannot "
            f"proceed. Panel genes sought: {PANELS['proliferating']}")
    df = df.sort_values("proliferating")
    df.to_csv(out / "population_signatures.csv", index=False)

    show = ["population", "n_cells", "is_primary", "pct_MKI67_pos", "proliferating",
            "stress_ISR", "AT2", "distal_progenitor", "WNT_target",
            "frac_ood", "frac_unstable", "n_spreads_on_target"]
    print("\n=== per population, depth-matched ===")
    print(df[[c for c in show if c in df]].round(3).to_string(index=False))

    prim = df[df["is_primary"]]; eng = df[~df["is_primary"]]
    print("\n=== question 1: engineered, or just in a dish? ===")
    for name in ["proliferating", "stress_ISR", "AT2"]:
        if name not in df:
            continue
        print(f"  {name:20s} primary {prim[name].min():.3f}-{prim[name].max():.3f}"
              f"   engineered {eng[name].min():.3f}-{eng[name].max():.3f}"
              + ("   SEPARATES" if eng[name].min() > prim[name].max()
                 or eng[name].max() < prim[name].min() else "   overlaps"))
    cultured = df[df["population"].str.contains("cultured", case=False)]
    if len(cultured):
        c = cultured.iloc[0]
        print(f"\n  the control that matters -- cultured primary: "
              f"proliferating {c['proliferating']:.3f}, "
              f"MKI67+ {c['pct_MKI67_pos']:.1f}%")
        print("  (if it sits with the fresh primary, cycling is a signature of "
              "being engineered, not of being in a dish)")

    print("\n=== question 2: does cycling explain 'no match'? ===")
    for y in ["frac_ood", "frac_unstable", "n_spreads_on_target"]:
        if y not in df:
            continue
        for x in ["proliferating", "pct_MKI67_pos"]:
            d = df[[x, y]].dropna()
            if len(d) < 4:
                continue
            rho, _ = stats.spearmanr(d[x], d[y])
            r, _ = stats.pearsonr(d[x], d[y])
            print(f"  {y:22s} vs {x:16s}  spearman {rho:+.2f}   pearson {r:+.2f}"
                  f"   (n={len(d)})")
    print("  NOT inferential: 7 populations, nested within 2 studies and shared"
          " batches. No p-values are reported on purpose.")

    try:
        make_figure(df, panel_of, out / "fig_universal_signature.png")
    except Exception as e:                                       # noqa: BLE001
        print(f"  figure skipped: {type(e).__name__}: {e}")
    print(f"\nwrote {out}/")
    return 0


def make_figure(df, panel_of, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]
                           / "results" / "presentation_2026-10-12" / "figure_scripts"))
    import vizstyle as V

    fig, axes = plt.subplots(1, 2, figsize=(13.4, 5.9),
                             gridspec_kw={"width_ratios": [1.0, 1.25]})

    ax = axes[0]; V.clean(ax, grid="both")
    for prim, col, lab in [(True, V.C1, "primary"), (False, V.C2, "engineered")]:
        d = df[df["is_primary"] == prim]
        ax.scatter(d["pct_MKI67_pos"], 100 * d["frac_ood"], s=110, zorder=3,
                   color=col, label=lab, edgecolors=V.SURFACE, linewidths=1.2)
    # Points crowd at 19-21% MKI67 and right-hand labels ran off the axis, so
    # alternate the vertical offset and flip the anchor past the midpoint.
    dl = df.sort_values("pct_MKI67_pos").reset_index(drop=True)
    for i, r in dl.iterrows():
        ax.annotate(r["population"].replace("_all", "").replace("GSE", ""),
                    (r["pct_MKI67_pos"], 100 * r["frac_ood"]),
                    textcoords="offset points",
                    xytext=OFFSETS[i % 4],
                    ha="right" if OFFSETS[i % 4][0] < 0 else "left",
                    fontsize=8.4, color=V.INK2)
    d = df[["pct_MKI67_pos", "frac_ood"]].dropna()
    rho, _ = stats.spearmanr(d["pct_MKI67_pos"], d["frac_ood"])
    ax.set_xlabel("cells expressing MKI67 (%, depth-matched)")
    ax.set_ylabel("cells with no match in the reference (%)")
    ax.set_title("Does cycling explain “no match”?")
    ax.text(0.03, 0.95, f"Spearman ρ = {rho:+.2f}  (n = {len(d)}, nested — "
            "descriptive only)", transform=ax.transAxes, va="top",
            color=V.MUTED, fontsize=9)
    ax.text(0.03, 0.88, "cultured primary cycles like the engineered arms\n"
            "and is still matched \u2014 a correlate, not the cause",
            transform=ax.transAxes, va="top", color=V.MUTED, fontsize=8.6)
    ax.legend(loc="upper left", bbox_to_anchor=(0.02, 0.76))
    ax.margins(x=0.18, y=0.14)

    ax = axes[1]; V.clean(ax, grid="none")
    names = [k for k in panel_of if k in df.columns]
    d = df.sort_values("proliferating")
    vals = d[names].to_numpy(dtype=float)
    z = (vals - vals.mean(0)) / np.where(vals.std(0) == 0, 1, vals.std(0))
    im = ax.imshow(z.T, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
    ax.set_xticks(range(len(d)))
    ax.set_xticklabels([p.replace("_all", "").replace("GSE", "")
                        for p in d["population"]], rotation=30, ha="right",
                       fontsize=8.5)
    ax.set_yticks(range(len(names))); ax.set_yticklabels(names)
    for i in range(len(d)):
        for j, n in enumerate(names):
            ax.text(i, j, f"{d[n].iloc[i]:.2f}", ha="center", va="center",
                    fontsize=7.6, color=V.INK if abs(z[i, j]) < 1.2 else "#ffffff")
    ax.set_title("panel scores, depth-matched (colour = z across populations)")
    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)

    V.caption(fig, "Cultured primary is the control: it cycles like the "
                   "engineered arms yet keeps its AT2, glycolysis and EMT "
                   "scores at the fresh-primary level.\nNumbers are mean "
                   "log1p(CP10K) per panel after thinning every cell to one "
                   "depth. \u201cEngineered\u201d is confounded with 3-D here "
                   "\u2014 the cultured primary arm is 2-D on feeders.",
              y=-0.13)
    fig.savefig(path); plt.close(fig)
    print(f"wrote {path}")


if __name__ == "__main__":
    raise SystemExit(main())
