"""What are the cells that match nothing? -- and are they even the same cells twice?

`frac_ood` is a mean over folds. A cell OOD in five folds of eight and
on-target in three contributes 0.625 to it, and the population-level number
cannot tell that apart from five cells always OOD and three never. So the first
thing this script reports is not biology but **call stability**: how often a
cell receives the same call across folds.

Measured on `results/fix_a` (15 Oct 2026), fraction of cells whose call agrees
in >= 75% of folds:

    GSE193716 primary_fresh        99.1%
    GSE193716 primary_cultured     97.9%
    ---------------------------------- no overlap
    GSE160801 mutant d30           79.4%
    GSE160801 corrected d30        75.3%
    GSE160801 mutant d113          74.6%
    GSE160801 corrected d113       64.0%
    GSE193716 iAEC2                53.9%

Primary cells are assigned a stable identity whichever reference studies are
drawn. Engineered cells, a quarter to a half of the time, are not -- and that
is a fidelity readout in its own right, one that needs no gate, no floor and no
control population, which makes it immune to trap 12's machinery.

**The held-out primary control is NOT comparable on this statistic** and is
excluded by default: it is scored only in the folds where its own study is held
out (1-3 of 8 here), and a cell scored once is stable by construction. Only
populations scored in every fold may be compared. `--include-control` overrides,
for inspection only.

The second thing it reports is what the confidently-unmatched cells are. The
boring explanation comes first: low-quality or dying cells match nothing
anywhere. QC is compared before a single gene is interpreted.

Usage
-----
    python analysis/11_name_the_unmatched.py \\
        --cells results/fix_a/identity_map_merged_fix_a_cells.csv \\
        --engineered data/merged_iat2 \\
        --population GSE193716_iAEC2_all \\
        --outdir results/unmatched
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.io import (  # noqa: E402
    downsample_to_common_depth, load_engineered)

#: Panels are deliberately small and specific. A long panel scores everything.
PANELS = {
    "AT2": ["SFTPC", "SFTPB", "SFTPA1", "NAPSA", "LAMP3", "ABCA3", "PGC"],
    "AT1": ["AGER", "PDPN", "CAV1", "HOPX", "CLIC5"],
    "basal": ["KRT5", "TP63", "KRT14", "DLK2"],
    "secretory": ["SCGB1A1", "SCGB3A2", "MUC5B", "BPIFB1"],
    "ciliated": ["FOXJ1", "TPPP3", "DNAI1"],
    "proliferating": ["MKI67", "TOP2A", "CCNB1", "UBE2C"],
    # Habermann 2020's IPF aberrant basaloid: KRT17 high, KRT5 low.
    "aberrant_basaloid": ["KRT17", "CDKN1A", "CDKN2A", "MMP7", "ITGB6", "TNC"],
    "EMT_mesenchymal": ["VIM", "COL1A1", "FN1", "ACTA2", "SPARC"],
    "stress_ISR": ["DDIT3", "ATF3", "ATF4", "HSPA5", "XBP1", "TRIB3"],
    "glycolysis_hypoxia": ["VEGFA", "SLC2A1", "LDHA", "PGK1", "BNIP3"],
    # The directed-differentiation failure modes that matter most here.
    "hepatic": ["AFP", "ALB", "TTR", "APOA1", "SERPINA1"],
    "intestinal": ["CDX2", "TFF3", "LGALS4", "FABP1"],
    "neuronal": ["STMN2", "TUBB3", "ELAVL4", "SOX2"],
}


def classify(cells: pd.DataFrame, min_consensus: float) -> pd.Series:
    stable = cells["consensus_frac"] >= min_consensus
    return pd.Series(np.where(stable, "stable_" + cells["consensus"].astype(str),
                              "unstable"), index=cells.index)


def stability_table(cells: pd.DataFrame, min_consensus: float,
                    include_control: bool) -> pd.DataFrame:
    rows = []
    for pop, g in cells.groupby("population"):
        folds = g["n_folds"]
        comparable = folds.min() == folds.max() == folds.max()
        rows.append(dict(
            population=pop, n_cells=len(g),
            n_folds_min=int(folds.min()), n_folds_max=int(folds.max()),
            pct_stable=100 * (g["consensus_frac"] >= min_consensus).mean(),
            median_consensus_frac=float(g["consensus_frac"].median()),
        ))
    out = pd.DataFrame(rows).sort_values("pct_stable", ascending=False)
    full = out["n_folds_min"].max()
    out["comparable"] = out["n_folds_min"] == full
    if not include_control:
        dropped = out.loc[~out["comparable"], "population"].tolist()
        if dropped:
            print(f"  excluded from the stability comparison (scored in fewer "
                  f"than {full} folds, so stable by construction): "
                  + ", ".join(dropped))
    return out


def _log_cp10k(M: np.ndarray) -> np.ndarray:
    tot = np.asarray(M.sum(axis=1)).ravel()
    return np.log1p(M / np.maximum(tot, 1)[:, None] * 1e4).astype(np.float32)


def rank_sum_de(X: np.ndarray, a: np.ndarray, b: np.ndarray,
                genes: np.ndarray, min_pct: float = 0.05) -> pd.DataFrame:
    """Vectorised Mann-Whitney U with tie correction, group a against group b.

    scanpy is not a dependency of this repo and this is the one thing it would
    have been used for. Genes detected in fewer than `min_pct` of BOTH groups
    are dropped first: they cannot carry a credible difference and they
    dominate the multiple-testing correction.
    """
    Xa, Xb = X[a], X[b]
    pa = (Xa > 0).mean(axis=0)
    pb = (Xb > 0).mean(axis=0)
    keep = (pa >= min_pct) | (pb >= min_pct)
    Xa, Xb, genes = Xa[:, keep], Xb[:, keep], genes[keep]
    pa, pb = pa[keep], pb[keep]

    na, nb = len(Xa), len(Xb)
    both = np.vstack([Xa, Xb])
    r = stats.rankdata(both, axis=0)                 # ranks within each gene
    Ra = r[:na].sum(axis=0)
    U = Ra - na * (na + 1) / 2.0
    mu = na * nb / 2.0
    # tie correction
    n = na + nb
    ties = np.zeros(both.shape[1])
    for col in range(both.shape[1]):
        _, cnt = np.unique(both[:, col], return_counts=True)
        ties[col] = (cnt ** 3 - cnt).sum()
    sd = np.sqrt(na * nb / 12.0 * ((n + 1) - ties / (n * (n - 1))))
    z = np.where(sd > 0, (U - mu) / np.maximum(sd, 1e-12), 0.0)
    p = 2 * stats.norm.sf(np.abs(z))

    order = np.argsort(p)
    q = np.empty_like(p)
    ranked = p[order] * len(p) / (np.arange(len(p)) + 1)
    q[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(0, 1)

    return pd.DataFrame({
        "gene": genes, "log2FC": (Xa.mean(0) - Xb.mean(0)) / np.log(2),
        "pct_a": pa, "pct_b": pb, "z": z, "p": p, "fdr": q,
    }).sort_values("z", ascending=False).reset_index(drop=True)


def panel_scores(X: np.ndarray, genes: np.ndarray, grp: pd.Series) -> pd.DataFrame:
    idx = {g: i for i, g in enumerate(genes)}
    out = {}
    for name, panel in PANELS.items():
        cols = [idx[g] for g in panel if g in idx]
        if not cols:
            continue
        # Mean expression minus the cell's overall mean, so a panel score is not
        # just "this cell has more counts". Depth is already matched; this
        # guards the residual.
        s = X[:, cols].mean(axis=1) - X.mean(axis=1)
        out[name] = pd.Series(s).groupby(grp.to_numpy()).mean()
    return pd.DataFrame(out).T



#: Dot-plot panel. Small and specific -- a long gene list scores everything.
FIG_GENES = [
    ("AT2 program", ["SFTPC", "SFTPB", "SFTPA1", "NAPSA", "LAMP3"]),
    ("lung lineage", ["NKX2-1"]),
    ("distal progenitor", ["SOX9", "SOX4"]),
    ("cell cycle", ["MKI67", "TOP2A", "CCNB1", "UBE2C"]),
    ("mesenchymal", ["VIM", "FN1"]),
    ("WNT targets", ["NOTUM", "NKD1", "SP5"]),
]

GROUP_ORDER = ["stable_on_target", "unstable", "stable_off_target", "stable_ood"]
#: blue / grey / yellow / red. Validated: CVD dE 15.3 worst adjacent pair, and
#: the yellow sits under 3:1 against the surface so every mark is labelled.
GROUP_COLOUR = {"stable_on_target": "#2a78d6", "unstable": "#898781",
                "stable_off_target": "#eda100", "stable_ood": "#e34948"}
GROUP_LABEL = {"stable_on_target": "on-target", "unstable": "no stable call",
               "stable_off_target": "off-target", "stable_ood": "no match"}


def make_figure(st, cells, X, genes, population, path):
    """Three panels: the stability readout, where the groups sit, what they are."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import colors as mcolors
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]
                          / "results" / "presentation_2026-10-12" / "figure_scripts"))
    import vizstyle as V

    fig = plt.figure(figsize=(12.6, 9.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.25], hspace=0.42, wspace=0.26)

    # -- A: call stability -------------------------------------------------
    ax = fig.add_subplot(gs[0, :]); V.clean(ax, grid="x")
    s = st.sort_values("pct_stable")
    primary = s["population"].str.contains("primary", case=False)
    colours = [V.MUTED if not c else (V.C1 if p else V.C2)
               for c, p in zip(s["comparable"], primary)]
    y = np.arange(len(s))
    ax.barh(y, s["pct_stable"], color=colours, height=0.62, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels(
        [p + ("  (not comparable)" if not c else "")
         for p, c in zip(s["population"], s["comparable"])])
    for yi, v in zip(y, s["pct_stable"]):
        ax.text(v + 1.0, yi, f"{v:.1f}%", va="center", color=V.INK2, fontsize=9.5)
    ax.set_xlim(0, 108); ax.set_xlabel("cells whose call agrees in \u2265 75% of folds")
    ax.set_title("Does a cell keep its identity when the reference changes?")
    ax.text(0.5, -0.30, "blue = primary    orange = engineered    "
            "grey = scored in too few folds to be comparable",
            transform=ax.transAxes, ha="center", color=V.MUTED, fontsize=9)

    g = cells[cells["population"] == population]
    gx = cells["population"].to_numpy() == population

    # -- B: where the groups sit -------------------------------------------
    ax = fig.add_subplot(gs[1, 0]); V.clean(ax, grid="both")
    for k in GROUP_ORDER:
        m = (g["group"] == k).to_numpy()
        if not m.any():
            continue
        ax.scatter(g["identity_vote"].to_numpy()[m],
                   np.clip(g["null_percentile"].to_numpy()[m], 1e-4, 1),
                   s=7, alpha=0.45, linewidths=0, color=GROUP_COLOUR[k],
                   label=f"{GROUP_LABEL[k]}  ({m.sum():,})", zorder=3)
    ax.set_yscale("log"); ax.set_xlim(-0.03, 1.03)
    ax.set_xlabel("identity vote (fraction of 15 nearest primary neighbours)")
    ax.set_ylabel("null percentile  (log)")
    ax.set_title(f"{population}")
    ax.legend(loc="lower left", markerscale=2.2)

    # -- C: what they are ---------------------------------------------------
    ax = fig.add_subplot(gs[1, 1]); V.clean(ax, grid="none",
                                            bottom=True, left=True)
    idx = {gn: i for i, gn in enumerate(genes)}
    flat, bands = [], []
    for band, gl in FIG_GENES:
        present = [gn for gn in gl if gn in idx]
        if present:
            bands.append((band, len(flat), len(present)))
            flat += present
    grp = g["group"].to_numpy()
    cmap = mcolors.LinearSegmentedColormap.from_list("seq", V.SEQ)
    for xi, k in enumerate(GROUP_ORDER):
        m = grp == k
        if not m.any():
            continue
        for yi, gn in enumerate(flat):
            col = X[np.flatnonzero(gx)[m], idx[gn]]
            pct = float((col > 0).mean())
            ax.scatter([xi], [yi], s=18 + 150 * pct, linewidths=0.4,
                       edgecolors="#ffffff", zorder=3,
                       color=cmap(_row_scaled(X, gx, grp, idx[gn], k)))
    ax.set_xticks(range(len(GROUP_ORDER)))
    ax.set_xticklabels([GROUP_LABEL[k] for k in GROUP_ORDER], rotation=20, ha="right")
    ax.set_yticks(range(len(flat))); ax.set_yticklabels(flat, fontsize=9)
    ax.set_ylim(-0.8, len(flat) - 0.2); ax.invert_yaxis()
    ax.set_xlim(-0.6, len(GROUP_ORDER) - 0.4)
    for band, start, n in bands:
        ax.text(1.03, start + (n - 1) / 2, band,
                transform=ax.get_yaxis_transform(), va="center", ha="left",
                color=V.MUTED, fontsize=8.8)
        if start:
            ax.axhline(start - 0.5, color=V.GRID, lw=0.9, zorder=1)
    ax.set_title("dot size = % expressing, colour = mean (scaled per gene)")

    V.caption(fig, "Call stability needs no gate, no floor and no control "
                   "population, so trap 12's machinery cannot reach it. "
                   "Panel C colour is scaled within each gene.", y=0.005)
    fig.savefig(path)
    plt.close(fig)
    print(f"wrote {path}")


def _row_scaled(X, gx, grp, gi, k):
    vals = {kk: X[np.flatnonzero(gx)[grp == kk], gi].mean()
            for kk in GROUP_ORDER if (grp == kk).any()}
    lo, hi = min(vals.values()), max(vals.values())
    return 0.5 if hi <= lo else (vals[k] - lo) / (hi - lo)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cells", required=True)
    ap.add_argument("--engineered", required=True)
    ap.add_argument("--population", required=True)
    ap.add_argument("--min-consensus", type=float, default=0.75)
    ap.add_argument("--min-group", type=int, default=50)
    ap.add_argument("--top", type=int, default=30)
    ap.add_argument("--include-control", action="store_true")
    ap.add_argument("--no-downsample", action="store_true",
                    help="skip the depth control -- trap 10 says do not")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    cells = pd.read_csv(args.cells)

    print("=== call stability ===")
    st = stability_table(cells, args.min_consensus, args.include_control)
    print(st.to_string(index=False))
    st.to_csv(out / "call_stability.csv", index=False)

    g = cells[cells["population"] == args.population].copy()
    if g.empty:
        raise SystemExit(f"--population {args.population!r} not in the table. "
                         f"Present: {sorted(cells['population'].unique())}")
    g["group"] = classify(g, args.min_consensus)
    print(f"\n=== {args.population}: {len(g):,} cells ===")
    print(g["group"].value_counts().to_string())

    M, genes, meta = load_engineered(Path(args.engineered))
    genes = np.asarray(genes).astype(str)
    meta = meta.set_index("cell_id")
    missing = set(g["cell_id"]) - set(meta.index)
    if missing:
        raise SystemExit(f"{len(missing):,} cell_ids are not in the export, e.g. "
                         f"{sorted(missing)[:3]}. The cells table and the export "
                         "must come from the same merge.")
    pos = meta.index.get_indexer(g["cell_id"])
    Msub = np.asarray(M[pos].todense() if hasattr(M, "todense") else M[pos],
                      dtype=np.float32)

    # The boring explanation, tested first.
    qc = pd.DataFrame({
        "group": g["group"].to_numpy(),
        "total_counts": Msub.sum(axis=1),
        "genes_detected": (Msub > 0).sum(axis=1),
    })
    for c in meta.columns:
        if str(c).lower().replace(".", "_") in {
                "percent_mt", "percent_mito", "pct_counts_mt", "mt_frac"}:
            qc[str(c)] = meta[c].to_numpy()[pos]
    print("\n=== QC first: are they simply bad cells? ===")
    print(qc.groupby("group").median(numeric_only=True).round(1).to_string())
    qc.groupby("group").describe().to_csv(out / "qc_by_group.csv")

    # Depth control, as everywhere else (trap 10). The group labels came from
    # thinned data; running the DE on raw counts would describe them with the
    # one control the rest of the pipeline insists on. Matters here: in
    # GSE160801 d113 the unstable group sits 19% deeper than the on-target
    # group, and "more genes detected" alone manufactures a high-expression
    # signature. QC above is deliberately computed BEFORE this, on real depths.
    if not args.no_downsample:
        gm = g["group"].to_numpy()
        mats = {k: Msub[gm == k] for k in pd.unique(gm)}
        thinned, _tgt = downsample_to_common_depth(mats)
        Z = np.empty_like(Msub)
        for k, v in thinned.items():
            Z[gm == k] = v
        Msub = Z

    X = _log_cp10k(Msub)
    print("\n=== signature panels (mean centred within cell) ===")
    ps = panel_scores(X, genes, g["group"])
    print(ps.round(3).to_string())
    ps.to_csv(out / "panel_scores.csv")

    ref = "stable_on_target"
    if (g["group"] == ref).sum() < args.min_group:
        raise SystemExit(f"fewer than {args.min_group} {ref} cells; nothing to "
                         "compare against.")
    for grp in ["stable_ood", "unstable", "stable_off_target"]:
        a = (g["group"] == grp).to_numpy()
        if a.sum() < args.min_group:
            print(f"\n-- {grp}: only {a.sum()} cells, skipped")
            continue
        b = (g["group"] == ref).to_numpy()
        de = rank_sum_de(X, a, b, genes)
        de.to_csv(out / f"de_{grp}_vs_{ref}.csv", index=False)
        print(f"\n=== {grp} (n={a.sum():,}) vs {ref} (n={b.sum():,}) ===")
        sig = de[de["fdr"] < 0.05]
        print(f"  {len(sig):,} genes at FDR < 0.05")
        print("  UP:   " + ", ".join(de.head(args.top)["gene"]))
        print("  DOWN: " + ", ".join(de.tail(args.top)["gene"][::-1]))

    try:
        make_figure(st, g.assign(group=g["group"]), X, genes, args.population,
                    out / f"fig_unmatched_{args.population}.png")
    except Exception as e:                                   # noqa: BLE001
        print(f"  figure skipped: {type(e).__name__}: {e}")

    print(f"\nwrote {out}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
