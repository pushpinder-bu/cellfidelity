"""Does the result hold in a representation that was not fit on the reference?

The question
------------
Everything measured so far -- the 25-34% out-of-distribution fraction, the
1.0-1.1 null-spread displacement, the day-113 genotype contrast -- lives in
HVG+PCA space. That representation picks its genes from the primary reference
and fits its rotation there, so it is exposed to `DESIGN.md` trap 1 (fitting on
the reference flatters the query) and it projects out-of-distribution cells with
no notion that they do not belong. The engineered populations are squarely in
that regime.

A frozen pretrained embedding (UCE, SCimilarity) fits **nothing** on the
reference. Nothing is selected, nothing is rotated, the same function maps every
cell. So it is immune to trap 1 by construction, and it is the cleanest
available test of whether the findings are about the cells or about the way we
chose to measure them.

Reading the outcome
-------------------
* **Both readouts reproduce** -- the result is about the cells. This is the
  single most load-bearing control in the project and it is worth saying so.
* **OOD reproduces, the genotype contrast does not** -- "these cells are far
  from primary" is robust; the finer ordering was HVG+PCA structure.
* **Neither reproduces** -- the HVG+PCA numbers describe the embedding. That is
  a real and publishable negative, and it is the reason this script exists.

Note what is *not* controlled. Pretrained models were trained on public atlases
that may include HLCA, so a frozen embedding can flatter the primary reference
through leakage rather than fit. It removes trap 1; it does not remove
everything.

Usage
-----
    python analysis/08_frozen_representation.py \\
        --embed-input data/embed_sftpc/embed_input.h5ad \\
        --embeddings uce.npy --ids uce_ids.txt --tag uce \\
        --corrected-label corrected \\
        --compare-dynamic results/v3_sftpc_i73t/dynamic_range_sftpc_i73t.csv \\
        --compare-composition results/v3_sftpc_i73t/composition_sftpc_i73t.csv
"""

from __future__ import annotations

import argparse
import datetime as _dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from cellfidelity.composition import ANCHOR, composition_diagnostics  # noqa: E402
from cellfidelity.embeddings import Precomputed                       # noqa: E402
from cellfidelity.replication import (distance_diagnostics,           # noqa: E402
                                      paired_within_fold)
from cellfidelity.io import as_table  # noqa: E402

INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, BASELINE, SURFACE = "#e1e0d9", "#c3c2b7", "#fcfcfb"
PCA_C, FROZEN_C = "#898781", "#4a3aa7"      # muted, slot 7 violet


def make_figure(merged, outdir, tag, ref_name):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = merged.iloc[::-1].reset_index(drop=True)
    panels = [("n_spreads", "distance past the reference, in null spreads"),
              ("frac_ood", "fraction with no match anywhere")]
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 0.62 * len(d) + 3.0))
    fig.patch.set_facecolor(SURFACE)

    for ax, (col, xlabel) in zip(axes, panels):
        ax.set_facecolor(SURFACE)
        a, b = f"{col}_pca", f"{col}_frozen"
        if a not in d or b not in d:
            ax.axis("off")
            continue
        for i, r in d.iterrows():
            if np.isfinite(r[a]) and np.isfinite(r[b]):
                ax.plot([r[a], r[b]], [i, i], color=GRID, lw=2.0, zorder=2,
                        solid_capstyle="round")
            if np.isfinite(r[a]):
                ax.scatter([r[a]], [i], s=85, color=PCA_C, edgecolor=SURFACE,
                           linewidth=2, zorder=3,
                           label=ref_name if i == 0 else None)
            if np.isfinite(r[b]):
                ax.scatter([r[b]], [i], s=85, color=FROZEN_C, edgecolor=SURFACE,
                           linewidth=2, zorder=4,
                           label=tag if i == 0 else None)
        ax.set_xlabel(xlabel, fontsize=10, color=INK_2, labelpad=8)
        ax.set_yticks(range(len(d)))
        ax.set_ylim(-0.7, len(d) - 0.3)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(BASELINE)
        ax.tick_params(colors=MUTED, length=3)
        ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
    axes[0].set_yticklabels(d["population"], fontsize=10, color=INK_2)
    axes[1].set_yticklabels([])
    axes[1].tick_params(axis="y", length=0)
    axes[0].legend(frameon=False, fontsize=9, loc="lower center",
                   bbox_to_anchor=(0.5, -0.30), ncol=2, labelcolor=INK_2)
    fig.suptitle(f"Does it replicate? — {ref_name} vs {tag}", fontsize=12.5,
                 color=INK, x=0.012, ha="left", y=0.99)
    fig.subplots_adjust(left=0.17, right=0.98, top=0.85, bottom=0.22, wspace=0.07)
    for ext in ("png", "pdf"):
        fig.savefig(outdir / f"fig_frozen_{tag}.{ext}", dpi=300,
                    facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description="Frozen-representation replication")
    ap.add_argument("--embed-input", required=True,
                    help="the .h5ad written by analysis/07")
    ap.add_argument("--embeddings", required=True, help=".npy from the model")
    ap.add_argument("--ids", required=True,
                    help="cell ids in the .npy's row order, written by the model")
    ap.add_argument("--tag", required=True, help="model name, e.g. uce")
    ap.add_argument("--metric", default="cosine")
    ap.add_argument("--corrected-label", default=None)
    ap.add_argument("--n-repeats", type=int, default=8)
    ap.add_argument("--n-eval", type=int, default=800)
    ap.add_argument("--min-on-target", type=int, default=20)
    ap.add_argument("--min-target-per-study", type=int, default=100)
    ap.add_argument("--compare-dynamic", default=None,
                    help="dynamic_range_*.csv from analysis/05, for the slope plot")
    ap.add_argument("--compare-composition", default=None,
                    help="composition_*.csv from analysis/06")
    ap.add_argument("--reference-name", default="HVG+PCA")
    ap.add_argument("--cell-calls", action="store_true",
                    help="also write the per-cell table analysis/09 draws the "
                         "identity map from. The same cells in a frozen "
                         "representation and in HVG+PCA give two maps that can "
                         "be put side by side.")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    import anndata as ad

    adata = ad.read_h5ad(args.embed_input, backed="r")
    obs = adata.obs.copy()
    target_label = str(adata.uns["target_label"])
    print(f"embed input: {len(obs):,} cells, target {target_label!r}")

    emb = Precomputed(args.tag, args.embeddings, args.ids, metric=args.metric)
    X = emb.lookup(obs["cell_id"].astype(str).tolist())
    print(f"embeddings : {X.shape[0]:,} cells x {X.shape[1]} dims ({args.tag})")
    if not np.isfinite(X).all():
        raise SystemExit("embedding contains NaN or inf -- refusing to score it")
    norms = np.linalg.norm(X, axis=1)
    if args.metric == "cosine" and (norms == 0).any():
        raise SystemExit(f"{int((norms == 0).sum())} zero-norm rows; cosine is "
                         "undefined for them")

    is_ref = (obs["source"] == "reference").to_numpy()
    X_ref_all = X[is_ref]
    ref_study = obs.loc[is_ref, "study"].astype(str).to_numpy()
    ref_label = obs.loc[is_ref, "cell_type"].astype(str).to_numpy()

    pops = [p for p in pd.unique(obs.loc[~is_ref, "population"]) if p]
    pop_mask = {p: (~is_ref) & (obs["population"] == p).to_numpy() for p in pops}
    line_data = {p: X[pop_mask[p]] for p in pops}
    # Row order inside line_data is the row order of this mask; keep the ids in
    # the same order or the per-cell table points at the wrong cells.
    bc = {p: obs.loc[pop_mask[p], "cell_id"].astype(str).to_numpy() for p in pops}
    ref_ids = obs.loc[is_ref, "cell_id"].astype(str).to_numpy()
    print(f"populations: {pops}")

    outdir = Path(args.outdir or f"results/frozen_{args.tag}")
    outdir.mkdir(parents=True, exist_ok=True)

    # --- distance, target-only reference: mirrors analysis/05 ---------------
    tgt = ref_label == target_label
    print(f"\n[1/2] distance diagnostics against {int(tgt.sum()):,} "
          f"{target_label} reference cells")
    dyn, dyn_folds = distance_diagnostics(
        X_ref_all[tgt], ref_study[tgt], line_data, embedder_factory=None,
        metric=args.metric, n_repeats=args.n_repeats, n_eval=args.n_eval,
        return_folds=True)
    print(dyn.to_string(index=False))

    # --- composition, multi-type reference: mirrors analysis/06 -------------
    print(f"\n[2/2] composition diagnostics against {len(X_ref_all):,} cells, "
          f"{len(np.unique(ref_label))} types")
    comp_res = composition_diagnostics(
        X_ref_all, ref_study, ref_label, target_label, line_data,
        embedder_factory=None, metric=args.metric, n_repeats=args.n_repeats,
        n_eval=args.n_eval, min_on_target=args.min_on_target,
        min_target_per_study=args.min_target_per_study, return_folds=True,
        return_cells=args.cell_calls)
    comp, comp_folds = comp_res[0], comp_res[1]
    comp_cells = comp_res[2] if args.cell_calls else None
    print(comp.to_string(index=False))

    paired = None
    if args.corrected_label:
        others = sorted({p.rsplit("_", 1)[0] for p in pops} - {args.corrected_label})
        tps = sorted({p.rsplit("_", 1)[1] for p in pops})
        pairs = {}
        for t in tps:
            for o in others:
                a_, b_ = f"{args.corrected_label}_{t}", f"{o}_{t}"
                if a_ in line_data and b_ in line_data:
                    pairs[f"{t}: {args.corrected_label} - {o}"] = (a_, b_)
        if pairs:
            paired = {
                "all": paired_within_fold(comp_folds, pairs, column="n_spreads_all"),
                "on": paired_within_fold(comp_folds, pairs, column="n_spreads_on_target"),
            }
            print("\npaired within fold, ALL cells:")
            print(paired["all"].to_string(index=False))
            print("\npaired within fold, ON-TARGET only:")
            print(paired["on"].to_string(index=False))

    dyn.to_csv(outdir / f"dynamic_range_{args.tag}.csv", index=False)
    comp.to_csv(outdir / f"composition_{args.tag}.csv", index=False)
    dyn_folds.to_csv(outdir / f"dynamic_range_{args.tag}_folds.csv", index=False)
    comp_folds.to_csv(outdir / f"composition_{args.tag}_folds.csv", index=False)
    if comp_cells is not None:
        comp_cells["cell_id"] = [
            ref_ids[i] if q == ANCHOR else bc[q][i]
            for q, i in zip(comp_cells["population"], comp_cells["cell_index"])]
        cols = ["cell_id", "population", "consensus", "consensus_frac",
                "frac_on_target", "frac_off_target", "frac_ood",
                "mean_target_vote", "null_percentile", "mean_knn_distance",
                "modal_off_target_label", "n_folds"]
        path = outdir / f"composition_{args.tag}_cells.csv"
        comp_cells[cols].to_csv(path, index=False)
        print(f"\nwrote {path} -- draw it with:")
        print(f"  python analysis/09_identity_map.py --cells {path} "
              f"--tag {args.tag} --outdir {outdir}")
    if paired:
        paired["all"].to_csv(outdir / f"paired_all_{args.tag}.csv", index=False)
        paired["on"].to_csv(outdir / f"paired_ontarget_{args.tag}.csv", index=False)

    # --- side by side against the HVG+PCA run ------------------------------
    merged = None
    if args.compare_dynamic or args.compare_composition:
        frozen = comp[["population", "frac_ood", "frac_on_target"]].copy()
        frozen = frozen.merge(dyn[["population", "n_spreads"]], on="population",
                              how="outer")
        frozen = frozen.rename(columns={c: c + "_frozen" for c in frozen.columns
                                        if c != "population"})
        base = pd.DataFrame({"population": frozen["population"]})
        if args.compare_dynamic:
            cd = pd.read_csv(args.compare_dynamic)[["population", "n_spreads"]]
            base = base.merge(cd.rename(columns={"n_spreads": "n_spreads_pca"}),
                              on="population", how="left")
        if args.compare_composition:
            cc = pd.read_csv(args.compare_composition)[
                ["population", "frac_ood", "frac_on_target"]]
            base = base.merge(cc.rename(columns={"frac_ood": "frac_ood_pca",
                                                 "frac_on_target": "frac_on_target_pca"}),
                              on="population", how="left")
        merged = base.merge(frozen, on="population", how="left")
        merged["_anchor"] = merged["population"] != ANCHOR
        merged = (merged.sort_values(["_anchor", "population"])
                        .drop(columns="_anchor").reset_index(drop=True))
        print("\nside by side:")
        print(merged.to_string(index=False))
        merged.to_csv(outdir / f"comparison_{args.tag}.csv", index=False)
        try:
            make_figure(merged, outdir, args.tag, args.reference_name)
        except ImportError:
            print("matplotlib unavailable; no figure", file=sys.stderr)

    L = [f"# Frozen representation — {args.tag}\n",
         f"_Generated {_dt.date.today().isoformat()}_\n",
         f"_{len(obs):,} cells embedded, {X.shape[1]} dims, metric "
         f"`{args.metric}`; reference {len(X_ref_all):,} cells, target "
         f"`{target_label}`_\n",
         "## Why\n",
         "Everything measured in this project so far lives in HVG+PCA space,",
         "whose genes and rotation are fit on the primary reference. A frozen",
         "pretrained embedding fits nothing on the reference, so it is immune to",
         "the fit asymmetry of `DESIGN.md` trap 1 and is the cleanest test of",
         "whether the findings are about the cells or the representation.\n"]
    if merged is not None:
        L += [f"![comparison](fig_frozen_{args.tag}.png)\n",
              "## Side by side\n", as_table(merged, index=False, floatfmt=".3f"),
              "\n"]
    L += ["## Distance (target-only reference)\n",
          as_table(dyn, index=False, floatfmt=".3f"), "\n",
          "## Composition (all types)\n",
          as_table(comp, index=False, floatfmt=".3f"), "\n"]
    if paired:
        L += ["## Paired within fold\n", "### All cells\n",
              as_table(paired["all"], index=False, floatfmt=".3f"), "\n",
              "### On-target only\n",
              as_table(paired["on"], index=False, floatfmt=".3f"), "\n"]
    L += ["## What this does not control\n",
          "Pretrained models are trained on public atlases that may include",
          "HLCA. A frozen embedding can therefore flatter the primary reference",
          "through **leakage** rather than through fit. It removes trap 1; it",
          "does not remove everything, and an implausibly good anchor is a",
          "symptom to investigate rather than a result.\n"]
    (outdir / f"frozen_{args.tag}.md").write_text("\n".join(L))
    print(f"\nwrote {outdir}/frozen_{args.tag}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
