"""Does a line's success carry across protocols? The additive model, on real data.

`DESIGN.md` separates a line's shared draw from a lineage-specific gap with

    fidelity(line i, lineage j) = 0.5 + line_i + lineage_j + residual

and no interaction term. That was validated in a simulation which made the
same assumption. Naas et al. (*Cell Reports* 2025, GSE277968) is the one public
dataset that crosses pluripotent lines with differentiation protocols: eight
lines, four brain-organoid protocols, two organoids per combination, and one
line (176) run in two independent experiments.

This script tests the additive assumption on the one axis that needs no
reference atlas: **lineage purity**, the fraction of an organoid's cells that
carry the label of the protocol's own target region, using the authors' labels.

What makes it a test rather than a table
----------------------------------------
* **The misfit is read against replicate noise, and the right replicate.**
  Two organoids from one differentiation are not two differentiations. The
  error term for "this line fails this protocol" is the experiment-to-experiment
  spread, and the data has that for one line only (176, four protocols). Both
  noise levels are reported; the F ratio uses the experiment-level one and says
  how few degrees of freedom it stands on. Using the 34 organoid pairs as the
  error term would be the pseudoreplication this repository exists to name.
* **Block structure is respected.** Every 10x channel holds one protocol, and
  the lines were run in three separate blocks. Lines within a block share a
  channel for each protocol, so a within-block fit cannot manufacture an
  interaction out of capture. The fit is repeated inside each block.
* **The target definition is varied, not chosen.** Midbrain and striatum labels
  are less clean than the forebrain ones, so the fit is repeated under three
  definitions and on the dorsal/ventral pair alone.
* **Scale.** A percentage is bounded, and additivity can fail on a bounded scale
  for dull reasons. The fit is repeated on the empirical logit, and crossovers
  (rank reversals) are counted, because no monotone transform removes those.

Scope: composition only, on the authors' cluster labels. The calibrated identity
score needs a multi-study fetal brain reference that has not been built.

Usage
-----
    # from the committed summary table (numpy and pandas only)
    python analysis/21_crossed_composition.py

    # rebuild the summary table from the per-cell metadata first
    python scripts/extract_seurat_metadata.py GSE277968_seurat_object_allsamples.RDS cells.csv.gz
    python analysis/21_crossed_composition.py --metadata cells.csv.gz
"""
from __future__ import annotations

import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
PROTOCOLS = ["dorsal", "ventral", "striatum", "midbrain"]

# protocol -> (coarse labels, extra fine labels) counted as on target
TARGETS = {
    "default": {
        "dorsal": ({"dorsal forebrain", "dorsal forebrain prog."}, set()),
        "ventral": ({"ventral forebrain", "ventral forebrain prog."}, set()),
        "striatum": ({"striatum"}, set()),
        "midbrain": ({"midbrain-like", "midbrain prog."}, set()),
    },
    "midbrain_strict": {
        "dorsal": ({"dorsal forebrain", "dorsal forebrain prog."}, set()),
        "ventral": ({"ventral forebrain", "ventral forebrain prog."}, set()),
        "striatum": ({"striatum"}, set()),
        "midbrain": ({"midbrain-like"}, set()),
    },
    "striatum_lenient": {
        "dorsal": ({"dorsal forebrain", "dorsal forebrain prog."}, set()),
        "ventral": ({"ventral forebrain", "ventral forebrain prog."}, set()),
        "striatum": ({"striatum"}, {"ventral forebrain_CGE LGE"}),
        "midbrain": ({"midbrain-like", "midbrain prog."}, set()),
    },
}


def as_table(df, **kw) -> str:
    """Local copy of cellfidelity.io.as_table: this script needs only pandas."""
    try:
        return df.to_markdown(**kw)
    except ImportError:
        return df.to_string(index=bool(kw.get("index", True)))


def build_counts(meta_path: Path) -> pd.DataFrame:
    need = ["orig.ident", "cell.line", "cell.line.repl", "protocol", "replicate",
            "batch", "annotation_coarse", "annotation_fine"]
    df = pd.read_csv(meta_path, index_col=0, dtype=str, usecols=lambda c: c in need or c == "Unnamed: 0")
    missing = [c for c in need if c not in df.columns]
    if missing:
        raise SystemExit(f"metadata is missing columns: {missing}")
    df = df.rename(columns={"orig.ident": "sample", "cell.line": "line",
                            "cell.line.repl": "line_repl"})
    df["block"] = blocks(df)
    keys = ["sample", "line", "line_repl", "protocol", "replicate", "batch", "block",
            "annotation_coarse", "annotation_fine"]
    return df.groupby(keys).size().reset_index(name="n_cells")


def blocks(df: pd.DataFrame) -> pd.Series:
    """Line-replicates that ever share a 10x channel form a block. Derived from
    the data, not typed in: connected components of the line/channel graph."""
    parent = {l: l for l in df["line_repl"].unique()}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for _, g in df.groupby("batch")["line_repl"]:
        ls = list(g.unique())
        for other in ls[1:]:
            parent[find(other)] = find(ls[0])
    roots = sorted({find(l) for l in parent},
                   key=lambda r: sorted(l for l in parent if find(l) == r)[0])
    name = {r: "ABCDEFGH"[i] for i, r in enumerate(roots)}
    return df["line_repl"].map(lambda l: name[find(l)])


def per_sample(counts: pd.DataFrame, definition: str) -> pd.DataFrame:
    t = TARGETS[definition]
    on = [(c in t[p][0]) or (f in t[p][1]) for p, c, f in
          zip(counts["protocol"], counts["annotation_coarse"], counts["annotation_fine"])]
    c = counts.assign(n_on=np.where(on, counts["n_cells"], 0))
    s = (c.groupby(["sample", "line", "line_repl", "protocol", "replicate", "batch", "block"])
          [["n_cells", "n_on"]].sum().reset_index())
    s["pct"] = 100.0 * s["n_on"] / s["n_cells"]
    return s


def cell_table(samples: pd.DataFrame, scale: str) -> pd.DataFrame:
    """One value per line-replicate x protocol: the mean over its organoids."""
    if scale == "percent":
        y = samples.groupby(["line_repl", "protocol"])["pct"].mean()
    else:                                   # empirical logit on pooled counts
        g = samples.groupby(["line_repl", "protocol"])[["n_on", "n_cells"]].sum()
        y = np.log((g["n_on"] + 0.5) / (g["n_cells"] - g["n_on"] + 0.5))
    M = y.unstack()
    return M[[p for p in PROTOCOLS if p in M.columns]]


def sample_value(samples: pd.DataFrame, scale: str) -> pd.Series:
    if scale == "percent":
        return samples["pct"]
    return np.log((samples["n_on"] + 0.5) / (samples["n_cells"] - samples["n_on"] + 0.5))


def additive(M: pd.DataFrame):
    long = M.stack().reset_index()
    long.columns = ["line_repl", "protocol", "y"]
    X = pd.get_dummies(long[["line_repl", "protocol"]], drop_first=True).astype(float)
    X.insert(0, "intercept", 1.0)
    beta, *_ = np.linalg.lstsq(X.values, long["y"].values, rcond=None)
    long["fitted"] = X.values @ beta
    long["resid"] = long["y"] - long["fitted"]
    df_res = len(long) - np.linalg.matrix_rank(X.values)
    ss_res = float((long["resid"] ** 2).sum())
    ss_tot = float(((long["y"] - long["y"].mean()) ** 2).sum())
    return dict(n=len(long), df_res=int(df_res),
                resid_sd=float(np.sqrt(ss_res / df_res)) if df_res > 0 else np.nan,
                r2=1 - ss_res / ss_tot if ss_tot > 0 else np.nan), long


def noise(samples: pd.DataFrame, scale: str):
    """Two replicate noise levels, both expressed as the SD of ONE line x
    protocol value (the mean of its organoids), so they are comparable with the
    additive residual."""
    s = samples.assign(v=sample_value(samples, scale))
    w = s.pivot_table(index=["line_repl", "protocol"], columns="replicate", values="v").dropna()
    d = w.iloc[:, 0] - w.iloc[:, 1]
    organoid = float(np.sqrt((d ** 2).mean()) / 2.0)          # SD of a 2-organoid mean
    M = cell_table(samples, scale)
    reps = [l for l in M.index if "_E" in l]
    pairs = []
    for base in sorted({l.split("_E")[0] for l in reps}):
        e = sorted(l for l in reps if l.startswith(base + "_E"))
        if len(e) == 2:
            pairs.append((M.loc[e[0]] - M.loc[e[1]]).dropna())
    de = pd.concat(pairs) if pairs else pd.Series(dtype=float)
    experiment = float(np.sqrt((de ** 2).mean() / 2.0)) if len(de) else np.nan
    return dict(noise_organoid=organoid, n_organoid_pairs=int(len(d)),
                noise_experiment=experiment, n_experiment_pairs=int(len(de)),
                experiment_diffs=de)


def tetrads(M: pd.DataFrame, sigma: float):
    """Interaction contrasts. For lines a, b and protocols p, q the quantity
    (a_p - b_p) - (a_q - b_q) is zero under additivity and has SD 2*sigma.
    A crossover is a rank reversal with both differences clear of noise."""
    n = big = cross = 0
    for a, b in itertools.combinations(M.index, 2):
        if a.split("_E")[0] == b.split("_E")[0]:
            continue                          # the same line run twice is a replicate
        for p, q in itertools.combinations(M.columns, 2):
            v = M.loc[[a, b], [p, q]].values
            if np.isnan(v).any():
                continue
            dp, dq = v[0, 0] - v[1, 0], v[0, 1] - v[1, 1]
            n += 1
            big += abs(dp - dq) > 3 * 2 * sigma
            thr = 3 * np.sqrt(2) * sigma
            cross += (dp > thr and dq < -thr) or (dp < -thr and dq > thr)
    return dict(n_tetrads=n, frac_tetrads_beyond_3sd=big / n if n else np.nan,
                n_crossovers=int(cross))


def f_test(resid_sd, df_res, sigma, df_noise):
    F = (resid_sd / sigma) ** 2 if sigma and sigma > 0 else np.nan
    try:
        from scipy import stats
        p = float(stats.f.sf(F, df_res, df_noise))
    except Exception:
        p = np.nan
    return F, p


def run(counts: pd.DataFrame):
    rows, keep = [], {}
    for definition in TARGETS:
        samples = per_sample(counts, definition)
        for scale in ("percent", "logit"):
            nz = noise(samples, scale)
            scopes = {"all lines": samples}
            for b in sorted(samples["block"].unique()):
                scopes[f"block {b} only"] = samples[samples["block"] == b]
            scopes["dorsal + ventral only"] = samples[samples["protocol"].isin(["dorsal", "ventral"])]
            for scope, sub in scopes.items():
                M = cell_table(sub, scale)
                if M.shape[0] < 2 or M.shape[1] < 2:
                    continue
                fit, long = additive(M)
                F, p = f_test(fit["resid_sd"], fit["df_res"], nz["noise_experiment"],
                              nz["n_experiment_pairs"])
                tet = tetrads(M, nz["noise_experiment"])
                rows.append(dict(definition=definition, scale=scale, scope=scope,
                                 lines=", ".join(M.index), **fit,
                                 noise_experiment=nz["noise_experiment"],
                                 noise_organoid=nz["noise_organoid"],
                                 resid_over_noise=fit["resid_sd"] / nz["noise_experiment"],
                                 F=F, df_noise=nz["n_experiment_pairs"], p_F=p, **tet))
                if definition == "default" and scale == "percent" and scope == "all lines":
                    keep = dict(M=M, long=long, samples=samples, noise=nz)
    return pd.DataFrame(rows), keep


def figure(keep, summary, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, str(REPO / "results" / "presentation_2026-10-12" / "figure_scripts"))
    try:
        from vizstyle import INK, INK2, MUTED, GRID, C1, C2, SEQ, SURFACE
    except Exception:
        INK, INK2, MUTED, GRID, C1, C2, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#2a78d6", "#eb6834", "#fcfcfb"
        SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#2a78d6", "#1c5cab", "#104281"]
    from matplotlib.colors import LinearSegmentedColormap
    M = keep["M"]
    order = M.fillna(-1).sort_values(["dorsal", "ventral"], ascending=False).index
    M = M.loc[order]
    cmap = LinearSegmentedColormap.from_list("seq", [SURFACE] + SEQ)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.6, 5.4), gridspec_kw=dict(width_ratios=[1.0, 1.0], wspace=0.62))
    ax.imshow(M.values, cmap=cmap, vmin=0, vmax=100, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            ax.text(j, i, "–" if np.isnan(v) else f"{v:.0f}", ha="center", va="center",
                    color="white" if (not np.isnan(v) and v > 55) else INK, fontsize=12)
    ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns)
    ax.set_yticks(range(M.shape[0])); ax.set_yticklabels([l.replace("_", " ") for l in M.index])
    ax.xaxis.tick_top(); ax.tick_params(length=0)
    ax.set_frame_on(False)
    ax.set_xticks(np.arange(-.5, M.shape[1]), minor=True); ax.set_yticks(np.arange(-.5, M.shape[0]), minor=True)
    ax.grid(which="minor", color=SURFACE, linewidth=2); ax.tick_params(which="minor", length=0)
    ax.set_title("On-target cells, % of each line × protocol", loc="left", pad=28, fontsize=12.5)

    s = summary[(summary.definition == "default") & (summary.scale == "percent")]
    nz = keep["noise"]
    bars = [("between two organoids,\nsame differentiation", nz["noise_organoid"], C1, f"{nz['n_organoid_pairs']} pairs"),
            ("between two experiments,\nsame line (176)", nz["noise_experiment"], C1, f"{nz['n_experiment_pairs']} pairs")]
    blocks_ = s[s.scope.str.startswith("block")].assign(k=lambda d: d.lines.str.count(",") + 1)
    for _, r in blocks_.sort_values("k").iterrows():
        bars.append((f"additive misfit, within the\nblock of {r.k} lines", float(r.resid_sd), C2, f"{int(r.df_res)} df"))
    r = s[s.scope == "all lines"].iloc[0]
    bars.append(("additive misfit,\nall lines", float(r.resid_sd), C2, f"{int(r.df_res)} df"))
    ys = np.arange(len(bars))[::-1]
    for y, (lab, val, col, note) in zip(ys, bars):
        bx.barh(y, val, height=0.52, color=col)
        num = f"{val:.1f}"
        bx.text(val + 0.6, y, num, va="center", ha="left", color=INK, fontsize=12)
        bx.text(val + 1.2 + 1.15 * len(num), y, note, va="center", ha="left", color=MUTED, fontsize=9.5)
    bx.set_yticks(ys); bx.set_yticklabels([b[0] for b in bars])
    bx.set_xlim(0, max(b[1] for b in bars) * 1.45)
    bx.set_xlabel("SD of one line × protocol value, percentage points")
    for sp in ("top", "right", "left"):
        bx.spines[sp].set_visible(False)
    bx.tick_params(axis="y", length=0); bx.xaxis.grid(True, color=GRID); bx.set_axisbelow(True)
    bx.set_title("What a line + protocol model cannot explain", loc="left", pad=28, fontsize=12.5)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def report(summary, keep, counts, out: Path):
    M, long, nz = keep["M"], keep["long"], keep["noise"]
    s = summary[(summary.definition == "default") & (summary.scale == "percent")]
    allr = s[s.scope == "all lines"].iloc[0]
    layout = (counts.groupby(["block", "batch"]).agg(
        protocols=("protocol", lambda x: ", ".join(sorted(x.unique()))),
        lines=("line_repl", lambda x: ", ".join(sorted(x.unique()))),
        organoids=("replicate", lambda x: ", ".join(sorted(x.unique()))),
        cells=("n_cells", "sum")).reset_index())
    worst = long.reindex(long["resid"].abs().sort_values(ascending=False).index).head(8)
    L = ["# Crossed line × protocol composition — Naas et al. 2025 (GSE277968)\n",
         "Generated by `analysis/21_crossed_composition.py`. On-target = the cell carries "
         "the label of its protocol's own target region, by the authors' annotation.\n",
         "## Layout\n",
         f"{int(counts.n_cells.sum()):,} cells, {counts['sample'].nunique()} organoid samples, "
         f"{counts.batch.nunique()} 10x channels. **Every channel holds one protocol.** "
         "Line-replicates that share a channel form a block:\n",
         as_table(layout, index=False), "\n",
         "## On-target percentage (default definition)\n",
         as_table(M.round(1)), "\n",
         "## The additive fit\n",
         f"`line + protocol` on {int(allr.n)} values: residual SD **{allr.resid_sd:.1f} points** "
         f"({int(allr.df_res)} df), R² {allr.r2:.2f}.\n",
         f"- Noise between two organoids of one differentiation: **{nz['noise_organoid']:.1f} points** "
         f"({nz['n_organoid_pairs']} pairs).",
         f"- Noise between two independent experiments of one line: **{nz['noise_experiment']:.1f} points** "
         f"({nz['n_experiment_pairs']} pairs, line 176 only; differences "
         + ", ".join(f"{k} {v:+.1f}" for k, v in nz["experiment_diffs"].items()) + ").",
         f"- Misfit over experiment noise: **{allr.resid_over_noise:.1f}×**; F = {allr.F:.1f} on "
         f"({int(allr.df_res)}, {int(allr.df_noise)}) df"
         + (f", p = {allr.p_F:.3g}" if np.isfinite(allr.p_F) else "") + ". "
         "**The denominator rests on four differences from one line.** It is the right error "
         "term and a thin one.",
         f"- Interaction contrasts beyond 3 SD of noise: {allr.frac_tetrads_beyond_3sd:.0%} of "
         f"{int(allr.n_tetrads)}; outright crossovers: {int(allr.n_crossovers)}.\n",
         "Largest misfits:\n",
         as_table(worst[["line_repl", "protocol", "y", "fitted", "resid"]].round(1), index=False), "\n",
         "## Does it survive the choices?\n",
         as_table(summary[["definition", "scale", "scope", "n", "df_res", "resid_sd",
                           "noise_experiment", "resid_over_noise", "r2",
                           "frac_tetrads_beyond_3sd", "n_crossovers"]].round(2), index=False), "\n",
         "## What this is not\n",
         "- Not the calibrated identity score: no primary reference is involved.",
         "- Not eight independent differentiations per protocol with replication: one "
         "differentiation per line × protocol, except line 176.",
         "- Not lung. Regional patterning in brain organoids is known to depend on the line."]
    out.write_text("\n".join(L) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", default=None, help="per-cell metadata CSV from scripts/extract_seurat_metadata.py; rebuilds the summary table")
    ap.add_argument("--outdir", default=str(REPO / "results" / "crossed_naas"))
    ap.add_argument("--no-figure", action="store_true")
    args = ap.parse_args()
    out = Path(args.outdir); out.mkdir(parents=True, exist_ok=True)
    table = out / "sample_annotation_counts.csv"
    if args.metadata:
        counts = build_counts(Path(args.metadata))
        counts.to_csv(table, index=False)             # written before anything can fail
        print(f"rebuilt {table} ({len(counts)} rows)")
    elif table.exists():
        counts = pd.read_csv(table, dtype={"batch": str, "line": str, "line_repl": str})
    else:
        raise SystemExit(f"{table} not found; pass --metadata to build it")
    summary, keep = run(counts)
    summary.to_csv(out / "crossed_fit_summary.csv", index=False)
    keep["M"].round(3).to_csv(out / "on_target_by_line_protocol.csv")
    keep["samples"].to_csv(out / "on_target_by_organoid.csv", index=False)
    keep["long"].round(3).to_csv(out / "additive_residuals.csv", index=False)
    report(summary, keep, counts, out / "crossed_composition.md")
    pd.set_option("display.width", 220)
    s = summary[summary.scale == "percent"]
    print(s[["definition", "scope", "n", "df_res", "resid_sd", "noise_experiment",
             "resid_over_noise", "r2", "n_crossovers"]].round(2).to_string(index=False))
    if not args.no_figure:
        try:
            figure(keep, summary, out / "fig_crossed_composition.png")
        except ImportError as e:
            print(f"figure skipped: {e}")
    print(f"\nwrote {out}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
