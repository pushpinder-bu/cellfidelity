"""Separating *how many* cells are the target type from *how good* they are.

The problem this solves
-----------------------
A fidelity score computed over a whole engineered culture answers two questions
at once and reports a single number. A culture can score badly because its
target cells are poor copies of the primary cell type, or because it simply
contains fewer of them and more of something else. Those call for completely
different responses -- fix the identity, or fix the differentiation efficiency
-- and the score cannot tell them apart.

Measured instance (SFTPC I73T iAT2, Oct 2026): at day 113 the two arms differed
by 0.257 null-spreads, stable across 8 of 8 folds, and the arm that scored
worse also had 22 percentage points fewer cells in the dominant AT2-like
cluster. The distance was reading composition.

The decomposition
-----------------
Each query cell is classified against a reference spanning *all* annotated
primary cell types, not just the target:

* **on-target** -- its k nearest primary neighbours vote for the target type
* **off-target** -- they vote for some other annotated primary type
* **OOD** -- it is further from the reference than essentially any genuine
  primary cell of the target type, so no label is credible

Fidelity is then reported twice: over all cells, and over the on-target cells
only. If the difference between two populations survives restriction to
on-target cells, it is about cell identity. If it vanishes, it was composition.

Why the fraction is reported beside the distance
------------------------------------------------
The whole-culture score is a *median* distance, and a median responds to
contamination with a knee at 50%. While the target type is still the majority
the middle cell is a target cell, and the median only creeps up the clean
distribution's own quantiles; once contamination passes half, the middle cell
becomes a contaminant and the median jumps. Equal increments of contamination
therefore do not give equal increments of distance, and a whole-culture score
is least trustworthy exactly where cultures commonly sit -- near the knee, a
population around 50% on-target can swing a long way on a small composition
change.

Hence both readouts. The on-target fraction sees composition directly and
linearly; the distance sees identity. Neither substitutes for the other, and
the fraction must be reported beside the distance rather than inferred from
it.

The fairness rule
-----------------
Selecting cells for being close to the target type and then asking how close
they are is a biased question -- the on-target subset scores better than the
whole by construction. That bias is only harmless if **every** population is
selected the same way, the primary anchor included. So a genuine held-out
primary study is pushed through the identical pipeline on every fold and
appears in the output as ``primary (held out)``. Compare against it, never
against 0.5.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from cellfidelity.io import stable_seed
from cellfidelity.metrics import empirical_fidelity, knn_distance
from cellfidelity.offtarget import off_target_report

__all__ = ["composition_diagnostics", "ANCHOR"]

ANCHOR = "primary (held out)"


def composition_diagnostics(
    reference_counts_or_X: np.ndarray,
    reference_study: np.ndarray,
    reference_label: np.ndarray,
    target_label: str,
    line_data: dict,
    *,
    embedder_factory=None,
    metric: str = "cosine",
    n_repeats: int = 8,
    k: int = 15,
    n_eval: int = 800,
    n_null: int = 500,
    ood_quantile: float = 0.99,
    vote_threshold: float = 0.5,
    vote_rule: str = "plurality",
    min_on_target: int = 20,
    min_target_per_study: int = 100,
    random_state: int = 0,
    return_folds: bool = False,
    return_cells: bool = False,
):
    """On/off-target composition and on-target-only fidelity, per population.

    Parameters
    ----------
    reference_counts_or_X
        Primary reference spanning **all** cell types. Restricting it to the
        target type makes off-target detection impossible by construction:
        every cell's nearest neighbour is then on-target whatever it is.
    reference_label
        Per-reference-cell cell type. Caps per type should be equal across
        types -- an over-represented target type inflates the on-target vote
        for everything.
    target_label
        The intended type, as it appears in ``reference_label``.

    return_cells
        Also return a per-cell table: for every engineered cell, in how many
        folds it was called on-target / off-target / OOD, its mean target vote,
        and a consensus call.

        The held-out primary control is scored per cell as well, under the
        population name ``ANCHOR``. Without it the per-cell table has no scale:
        a cloud of engineered cells at some coordinate means nothing until real
        primary cells have been put on the same axes by the same code. Its
        ``cell_index`` is the row index into the reference array, so a control
        cell keeps its identity across the folds in which its study is the
        held-out one.

        Each cell also carries ``null_percentile``: where its distance to the
        reference falls among the distances achieved by genuine primary cells
        from an unseen study, in that fold. Raw distances cannot be averaged
        across folds -- every fold fits its own embedding, so they are not on
        one scale -- but the percentile is calibrated inside its fold before
        averaging, and is what makes the per-cell table plottable.

        The per-cell pass deliberately scores the **whole** population in every
        fold rather than the ``n_eval`` subsample the summary uses. Subsampling
        is fine for a median but useless per cell: with 800 of 2,853 cells drawn
        per fold, the average cell would appear in about two folds and its
        "consensus" would be two coin flips. Scoring all of them costs one extra
        neighbour query per population per fold and makes every cell's call
        reproducible across the full fold set. The summary statistics are
        unaffected, so they stay comparable to runs made without this.

    Returns
    -------
    pd.DataFrame, optionally followed by the per-fold table (``return_folds``)
    and the per-cell table (``return_cells``), in that order.
    """
    A = np.asarray(reference_counts_or_X)
    study = np.asarray(reference_study)
    label = np.asarray(reference_label).astype(str)
    if not (len(A) == len(study) == len(label)):
        raise ValueError("reference arrays must have equal length")
    if target_label not in set(label):
        raise ValueError(
            f"target_label {target_label!r} absent from reference_label; "
            f"present: {sorted(set(label))[:10]}"
        )

    # Only studies with a usable number of target cells may be drawn as the
    # null or the held-out query. A study contributing eight AT2 cells is still
    # worth having in the reference -- its other cell types inform the vote --
    # but drawing it as the null kills the fold, and drawing it as the held-out
    # study gives an anchor estimated from a handful of cells. The first
    # version of this function had no such floor and silently lost 3 of 8
    # folds; worse, the folds that survived were the ones where both studies
    # happened to be large, which is a biased subset of study pairs, not a
    # random one. `analysis/03` and `load_reference` already enforce this
    # (--min-cells-per-study, default 100); the multi-type loader lost it.
    per_study = pd.Series(study[label == target_label]).value_counts()
    usable = np.asarray(sorted(per_study[per_study >= min_target_per_study].index))
    thin = sorted(per_study[per_study < min_target_per_study].index)
    if thin:
        print(f"  studies too thin in {target_label!r} to be drawn as null or "
              f"held-out ({min_target_per_study} cell minimum): "
              + ", ".join(f"{t} ({per_study[t]})" for t in thin)
              + " -- kept in the reference, not drawn")
    studies = usable
    if len(studies) < 3:
        raise ValueError(
            f"need >= 3 studies with >= {min_target_per_study} {target_label!r} "
            f"cells to build folds, got {len(studies)}. Lower "
            "min_target_per_study, or this lineage cannot carry the design."
        )
    print(f"  {len(studies)} studies usable for folds")

    # Carried out of this function and written into the result table, not just
    # printed. REPORTING.md asks a reader two questions -- how many studies
    # supply the null, and how dense the reference is in the target type --
    # that this pipeline could answer and did not, because both numbers lived
    # only in the job log. Reference density can flip the score's sign
    # (trap 3), so a score published without it is not interpretable.
    _drawn = per_study.reindex(studies)
    reference_provenance = {
        "n_null_studies": int(len(studies)),
        "n_studies_in_reference": int(per_study.size),
        "n_studies_too_thin": int(len(thin)),
        "n_target_cells": int((np.asarray(label) == target_label).sum()),
        "target_per_study_min": int(_drawn.min()),
        "target_per_study_median": float(_drawn.median()),
        "target_per_study_max": int(_drawn.max()),
        "min_target_per_study": int(min_target_per_study),
    }

    def _sub(M: np.ndarray, n: int, key: str) -> np.ndarray:
        # Seeded by (fold, key), never by position in a shared stream. With one
        # shared rng the number of entries in `line_data` decided how many
        # draws were consumed per fold, so the NEXT fold's study pair -- and
        # with it the null, the spread and the control floor -- moved when a
        # population was added or removed. That is how the same cells scored a
        # 21.5% band in one run and 0.5% in another.
        if len(M) <= n:
            return M
        r = np.random.default_rng([random_state, 22, fold, stable_seed(key)])
        return M[r.choice(len(M), size=n, replace=False)]

    rows: list[dict] = []
    cell_rows: list[pd.DataFrame] = []
    scale_ratios: list[float] = []
    skipped: dict[str, int] = {}

    def _skip(reason: str) -> None:
        skipped[reason] = skipped.get(reason, 0) + 1

    for fold in range(n_repeats):
        # Fold f's study pair is a function of (random_state, f) alone, so it
        # cannot shift when the set of query populations changes.
        fold_rng = np.random.default_rng([random_state, 11, fold])
        i, j = fold_rng.choice(studies, size=2, replace=False)
        ref_mask = (study != i) & (study != j)
        if ref_mask.sum() < k:
            _skip("reference too small")
            continue
        null_mask = (study == i) & (label == target_label)
        held_mask = (study == j) & (label == target_label)
        if null_mask.sum() < k or held_mask.sum() < k:
            _skip("null or held-out study too thin")
            continue

        if embedder_factory is not None:
            emb = embedder_factory().fit(A[ref_mask])
            X_ref = emb.transform(A[ref_mask])
            X_null = emb.transform(A[null_mask])
            X_held = emb.transform(A[held_mask])
            m, tf = emb.metric, emb.transform
        else:
            X_ref, X_null, X_held = A[ref_mask], A[null_mask], A[held_mask]
            m, tf = metric, np.asarray
        lab_ref = label[ref_mask]
        if target_label not in set(lab_ref):
            _skip("target absent from fold reference")
            continue

        # TWO references, because the two readouts ask different questions.
        #
        # The label vote and the OOD call need every annotated type: "which
        # primary cell type do this cell's neighbours belong to, and does it
        # have a credible match anywhere at all".
        #
        # The distance needs the TARGET type only. Against a multi-type
        # reference an off-target cell is not far from anything -- a real AT1
        # cell sits right on top of the reference AT1 cells -- so contamination
        # would be invisible in the distance and n_spreads here would not mean
        # what it means in analysis/05. Measuring against the target subset
        # keeps the two scripts on one scale.
        X_ref_t = X_ref[lab_ref == target_label]
        if len(X_ref_t) < k:
            _skip("target reference below k")
            continue

        d_null_multi = knn_distance(_sub(X_null, n_null, "null/multi"), X_ref, k=k, metric=m)
        null_t = _sub(X_null, n_null, "null/target")
        d_null_t = knn_distance(null_t, X_ref_t, k=k, metric=m)
        spread = float(np.percentile(d_null_t, 90) - np.percentile(d_null_t, 10))
        if spread <= 0:
            _skip("degenerate null spread")
            continue
        null_med = float(np.median(d_null_t))
        # See replication.distance_diagnostics: a near-zero null width makes the
        # n_spreads unit degenerate. Measured on UCE embeddings at ~6% of the
        # median, where marginal n_spreads SDs exceeded the estimates.
        scale_ratios.append(spread / null_med if null_med > 0 else float("inf"))

        queries = {ANCHOR: _sub(X_held, n_eval, ANCHOR)}
        for name, Q in line_data.items():
            queries[name] = _sub(tf(np.asarray(Q)), n_eval, name)

        if return_cells:
            # Whole population, every fold -- see the return_cells docstring.
            # The control goes first and through the identical call: the gate a
            # reader draws on this table is only honest if the cells defining it
            # were classified by the same code as the cells being judged.
            per_cell_pops = [(ANCHOR, X_held, np.flatnonzero(held_mask))]
            per_cell_pops += [(name, tf(np.asarray(Q)), None)
                              for name, Q in line_data.items()]
            for name, Xfull, idx in per_cell_pops:
                rc = off_target_report(
                    Xfull, X_ref, lab_ref, target_label, d_null=d_null_multi,
                    ood_quantile=ood_quantile, k=k, metric=m,
                    vote_threshold=vote_threshold, vote_rule=vote_rule,
                )
                pc = rc.per_cell
                d_cell = pc["mean_knn_distance"].to_numpy()
                cell_rows.append(pd.DataFrame({
                    "population": name,
                    "cell_index": (np.arange(len(pc)) if idx is None else idx),
                    "fold": fold,
                    "call": pc["call"].to_numpy(),
                    "target_vote": pc["target_vote_fraction"].to_numpy(),
                    "majority_label": pc["majority_label"].to_numpy(),
                    "knn_distance": d_cell,
                    # Calibrated within the fold, so it survives averaging.
                    "null_percentile": empirical_fidelity(d_cell, d_null_multi),
                }))

        for name, Xq in queries.items():
            r = off_target_report(
                Xq, X_ref, lab_ref, target_label, d_null=d_null_multi,
                ood_quantile=ood_quantile, k=k, metric=m,
                vote_threshold=vote_threshold, vote_rule=vote_rule,
            )
            on = (r.per_cell["call"] == "on_target").to_numpy()
            top_off = (str(r.label_counts.index[0]) if len(r.label_counts) else "")

            d_all = knn_distance(Xq, X_ref_t, k=k, metric=m)
            row = {
                "fold": fold,
                "population": name,
                "n_cells": int(r.n_cells),
                "frac_on_target": r.frac_on_target,
                "frac_off_target": r.frac_off_target,
                "frac_ood": r.frac_ood,
                "mean_target_vote": r.mean_target_vote,
                "top_off_target_label": top_off,
                "fidelity_all": float(np.median(empirical_fidelity(d_all, d_null_t))),
                "n_spreads_all": (float(np.median(d_all)) - null_med) / spread,
            }
            # On-target-only readout. Left as NaN rather than 0 when the subset
            # is too small to have a stable median -- a population with four
            # on-target cells has no on-target fidelity worth reporting.
            if on.sum() >= min_on_target:
                d_on = d_all[on]
                row["fidelity_on_target"] = float(
                    np.median(empirical_fidelity(d_on, d_null_t)))
                row["n_spreads_on_target"] = (
                    (float(np.median(d_on)) - null_med) / spread)
            else:
                row["fidelity_on_target"] = float("nan")
                row["n_spreads_on_target"] = float("nan")
            rows.append(row)

    med_ratio = float(np.median(scale_ratios)) if scale_ratios else float("nan")
    if np.isfinite(med_ratio) and med_ratio < 0.10:
        print(f"  WARNING: null 10-90% width is {med_ratio:.1%} of its median. "
              "Marginal n_spreads_all / n_spreads_on_target are not "
              "interpretable at this scale -- use frac_on_target, frac_ood and "
              "the PAIRED within-fold differences, which share a denominator "
              "per fold and so are unaffected.")
    if skipped:
        # Silently losing folds hides a shrinking n behind a stable-looking
        # mean, so say which guard fired and how often.
        print("  folds skipped: " + ", ".join(
            f"{v}x {kk}" for kk, v in sorted(skipped.items())))
    if not rows:
        raise RuntimeError(f"no usable folds; skipped: {skipped}")

    folds = pd.DataFrame(rows)
    num = folds.drop(columns=["fold", "top_off_target_label"])
    out = num.groupby("population", as_index=False).mean(numeric_only=True)
    sd = (folds.groupby("population")[["n_spreads_all", "n_spreads_on_target"]]
               .std(ddof=1)
               .rename(columns=lambda c: c + "_sd").reset_index())
    out = out.merge(sd, on="population")
    # How many folds actually produced an on-target number. Without this a
    # mean over three folds is indistinguishable from a mean over eight.
    n_on = (folds.groupby("population")["n_spreads_on_target"]
                 .apply(lambda v: int(v.notna().sum()))
                 .rename("n_folds_on_target").reset_index())
    out = out.merge(n_on, on="population")
    out["null_scale_ratio"] = med_ratio
    # Modal off-target destination across folds, for the report's prose.
    mode = (folds[folds["top_off_target_label"] != ""]
            .groupby("population")["top_off_target_label"]
            .agg(lambda v: v.value_counts().index[0]).rename("top_off_target_label")
            .reset_index())
    out = out.merge(mode, on="population", how="left")

    out["_anchor"] = out["population"] != ANCHOR
    out = (out.sort_values(["_anchor", "frac_on_target"], ascending=[True, True])
              .drop(columns="_anchor").reset_index(drop=True))

    out.attrs["reference_provenance"] = reference_provenance

    result: list = [out]
    if return_folds:
        result.append(folds)
    if return_cells:
        result.append(_consensus_cells(pd.concat(cell_rows, ignore_index=True)))
    return result[0] if len(result) == 1 else tuple(result)


def _consensus_cells(cells: pd.DataFrame) -> pd.DataFrame:
    """Collapse per-fold calls into one row per cell.

    A cell called OOD in 8 of 8 folds and one called OOD in 3 of 8 are different
    objects, and a single fold's verdict cannot tell them apart. ``consensus``
    is the modal call and ``consensus_frac`` says how dominant it was; anything
    below about 0.75 is a cell the reference cannot place consistently, which is
    itself worth knowing before it is handed to a differential expression test.

    Two aggregations have to agree or the output contradicts itself. A per-fold
    OOD call is a threshold on ``null_percentile``, so the summary of that
    column must cross the threshold exactly when a majority of folds do: that
    is the **median**, not the mean. Under a mean, a cell OOD in 5 of 8 folds
    had the three low folds drag its percentile back under the line, so it was
    reported OOD *and* inside the gate at once -- in one lung run that was true
    of every OOD cell (1,556 of 1,556) and of 8.3% of all cells. ``consensus``
    likewise settles OOD by strict majority before the on/off-target plurality,
    so the discrete call and the continuous coordinate cannot disagree.
    """
    g = cells.groupby(["population", "cell_index"], sort=False)
    out = g.agg(
        n_folds=("fold", "nunique"),
        mean_target_vote=("target_vote", "mean"),
        mean_knn_distance=("knn_distance", "mean"),
        null_percentile=("null_percentile", "median"),
    ).reset_index()

    share = (cells.groupby(["population", "cell_index", "call"]).size()
                  .unstack("call", fill_value=0))
    share = share.div(share.sum(axis=1), axis=0)
    for col in ("on_target", "off_target", "ood"):
        if col not in share:
            share[col] = 0.0
    share = share[["on_target", "off_target", "ood"]].rename(
        columns=lambda c: f"frac_{c}").reset_index()
    out = out.merge(share, on=["population", "cell_index"])

    calls = ["on_target", "off_target", "ood"]
    arr = out[[f"frac_{c}" for c in calls]].to_numpy()
    out["consensus"] = [calls[i] for i in arr.argmax(axis=1)]
    out["consensus_frac"] = arr.max(axis=1)

    # OOD overrides everything, so it has to be a strict majority of folds,
    # not a plurality against the other two calls. A cell OOD in 40% of folds,
    # on-target in 35% and off-target in 25% is not an OOD cell; it is a cell
    # the reference cannot place, and calling it OOD put it on the wrong side
    # of a boundary that `null_percentile` -- now a median -- places it inside.
    demote = (out["consensus"] == "ood") & (out["frac_ood"] <= 0.5)
    if demote.any():
        two = out.loc[demote, ["frac_on_target", "frac_off_target"]].to_numpy()
        out.loc[demote, "consensus"] = np.where(
            two.argmax(axis=1) == 0, "on_target", "off_target")
        out.loc[demote, "consensus_frac"] = two.max(axis=1)

    # Modal off-target destination, for the cells that have one.
    off = cells[cells["call"] == "off_target"]
    if len(off):
        modal = (off.groupby(["population", "cell_index"])["majority_label"]
                    .agg(lambda v: v.value_counts().index[0])
                    .rename("modal_off_target_label").reset_index())
        out = out.merge(modal, on=["population", "cell_index"], how="left")
    else:
        out["modal_off_target_label"] = pd.NA
    return out
