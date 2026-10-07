# cellfidelity

Calibration, replication structure and study design for engineered-cell
fidelity scores.

Comparing iPSC-derived cells to primary tissue in a single-cell embedding is
routine. Deciding whether the difference you measure is real is not. This
repository is about the second problem.

---

## 1. The problem: fidelity scores are pseudoreplicated

The cells within one differentiation share a genetic background, a batch draw
and a protocol run. They are not independent replicates of the question being
asked, which is about the *protocol*, not about one dish.

On simulated data where the engineered lines have **no biological gap at all** —
they differ from primary cells only by a batch draw, as every real
differentiation does — the two analyses disagree completely:

| test | n | p-value | verdict |
|---|---|---|---|
| naive, cells as replicates | 2,000 cells | **3.7 × 10⁻²⁶³** | "highly significant fidelity gap" |
| line-level, lines as replicates | 5 lines | 0.60 | nothing here |

The naive test is not wrong about its own question. Pooled engineered cells
genuinely do differ from the reference — every differentiation does. It is
answering *"is this dish different from primary tissue"* and reporting the
answer as if it were *"is this protocol less faithful than primary tissue"*.

`python analysis/01_pseudoreplication.py`

## 2. The fix: crossed line × cell-type designs

Every line carries one batch draw, and that draw is confounded with the
biological question. But when the **same line is differentiated to several
target cell types**, the draw is shared across all of them, so it can be
estimated and subtracted:

```
fidelity(line i, type j) = 0.5 + line_i + type_j + residual
```

A line whose iAT2 *and* iBasal *and* iEndo all score low ran a technically
different differentiation — that lands in `line_i` and says nothing about any
protocol. A line whose iAT2 alone scores low has a genuine, lineage-specific
fidelity gap — that lands in `type_j`. The other lineages from the same line are
an internal control for the batch draw, so you stop having to assume the
cross-study null covers the directions a new protocol moves in.

This only works because the scores are percentile-calibrated per cell type
first. Raw projection scores against different references are not on a common
scale and must not go into this model — the calibration is what makes the
crossed design legal.

`python analysis/02_crossed_design.py` — recovers a 2.0×-batch gap in one
lineage with no false positives among three gap-free lineages, at 5 lines × 5
types. A 1.5×-batch gap is **not** detected at that size.

## 3. The calibration: a null for the axis

Scores are reported as a percentile against a null built from genuine primary
cells of the same type, from a study held out of the reference. A perfect score
means "indistinguishable from a real primary cell observed in a study the
reference has never seen" rather than an arbitrary distance threshold.

Also reported: an **off-target / out-of-distribution fraction**, the most
batch-robust of the readouts.

### Relation to scTOP

[scTOP](https://doi.org/10.1242/dev.201873) (Yampolskaya, Herriges, Ikonomou,
Kotton & Mehta, *Development* 2023) supplies an intuitive, reproducible identity
axis with no fitting and no hyperparameters. This repository is intended as a
**calibration layer on top of it, not a replacement**: scTOP gives the
coordinate, this gives the null, the uncertainty and the replication unit.

The two limitations it motivates are the ones the scTOP authors state
themselves — that scores "exhibit extreme sensitivity to small changes in the
choice of reference basis" when cell types are not sufficiently different, and
that a reference basis of labelled types must be known in advance. A
null-calibrated percentile is **one-class**: it asks only whether a cell falls
inside the cross-study distribution of genuine primary AT2, and never has to
discriminate AT2 from AT1. That is a direct answer to the stated limitation
rather than a workaround, and it is the main methodological claim here.

## Where this sits relative to published work

Fidelity scoring of engineered cells is not new, and the batch-confound framing
is the field's working consensus rather than an insight of ours.

| work | what it already does |
|---|---|
| [Werner & Gillis, PLoS Biol 2024](https://doi.org/10.1371/journal.pbio.3002912) | **per-cell-type percentile against a leave-one-study-out primary distribution** — the calibration here is not new |
| [Fujii et al., PNAS 2026](https://doi.org/10.1073/pnas.2520482123) | foundation-model fidelity scoring of in vitro cultures vs biopsies |
| [HOCA / HLOCA, Nat Genet 2025](https://doi.org/10.1038/s41588-025-02182-6) | endoderm organoid atlas incl. iPSC lung, on/off-target % and distance-to-atlas |
| [HNOCA, Nature 2024](https://doi.org/10.1038/s41586-024-08172-8) | organoid-to-primary mapping with per-cell-type presence scores |
| [scTOP, Development 2023](https://doi.org/10.1242/dev.201873) | parameter-free identity axis; explicitly used to assess engineered-cell fidelity |
| [PACNet, Stem Cell Reports 2023](https://doi.org/10.1016/j.stemcr.2023.06.008) | cross-study-comparable fidelity scoring for cell engineering |
| [kBET / scIB, Nat Methods 2022](https://doi.org/10.1038/s41592-021-01336-8) | null-based test for whether a difference exceeds batch variation |
| [Conformal scRNA-seq annotation, Bioinformatics 2025](https://doi.org/10.1093/bioinformatics/btaf521) | calibrated per-cell p-values with abstention on unseen types |

**The claim here is narrow, and narrower than it was.** The percentile
calibration is *not* novel — Werner & Gillis published the same construction
(per-cell-type percentile against a leave-one-study-out primary distribution)
for neural organoids in 2024. Calibrated per-cell scores also exist in better
founded form as conformal prediction (Bioinformatics 2025).

What appears to be unoccupied is the **inferential design**: treating the
calibrated per-population fidelity score as the *response variable* in a crossed
line × lineage model that separates differentiation batch from lineage-specific
gaps, and the attendant argument that scores in this literature are
pseudoreplicated at the cell level. The calibration is the enabling measurement,
not the contribution. Full citations in `REFERENCES.md`.

## Representations

Baselines lead. Three 2026 benchmarks found single-cell foundation models no
better than, and often worse than, HVG+PCA or scVI at assigning cells to
reference types, and [VCBench](https://doi.org/10.64898/2026.06.18.733146) found
PCA+kNN beat every foundation model **on lung** specifically.

| representation | fit to data? | role |
|---|---|---|
| HVG + PCA | yes, refit per fold | headline |
| scVI | yes, refit per fold | headline |
| scTOP | no (projection onto reference basis) | headline |
| UCE | no (frozen) | comparator |
| SCimilarity | no (frozen) | comparator |

Disagreement between them is a reportable result, not a problem to tune away.

**Atlas leakage** is a live risk for the frozen models: none publishes a
cell-level training manifest, and HLCA is in CELLxGENE, so UCE and SCimilarity
may have been trained on the reference they are being scored against. The PCA,
scVI and scTOP paths are immune.

## Four traps found by simulation

Each of these was found before touching real data, which is the argument for
having a simulator with a known answer.

1. **Pseudoreplication** — the cell-level test manufactures significance (above).
2. **Embedding-fit asymmetry** — fitting a learned representation once on the
   full reference lets the held-out study shape the basis while the query does
   not, inflating query fidelity from a true 0.50 to 0.74. Refit per fold.
   Frozen embeddings are immune.
3. **Scale mismatch** — a gap specified without reference to the batch scale is
   invisible. In real terms: a maturation deficit is rarely large relative to
   protocol differences.
4. **Reference density flips the sign** — the calibrated percentile is not
   scale-free in how many reference cells each study contributes for the target
   type. Scoring gap-free lines against the study-level null gives **+0.51** at
   30 cells per study per cell type, +0.39 at 100, and **−0.17** at 200. Large
   enough to invent or erase a gap, and invisible from within a single analysis.
   Characterise the density curve per target lineage before interpreting a score.

## Status

**v0, synthetic data only.** Implemented and validated against simulations with
known ground truth; not yet run on real data. Target first application is iAT2
vs primary AT2, extending to a crossed design across lineages; see
`data/README.md` for accessions.

## Install and run

```bash
conda env create -f env/environment.yml
conda activate cellfidelity
pip install -e .

make test                                  # 13 tests, CPU, ~30s
python analysis/01_pseudoreplication.py    # the problem
python analysis/02_crossed_design.py       # the fix
```

On the BU SCC, create the environment under `/projectnb` rather than `$HOME` —
`env/README.md` has the specifics, plus an SGE submission script in
`scripts/run_density_qc.qsub`.

Core dependencies are numpy / scipy / scikit-learn / pandas only; `anndata` and
`matplotlib` are needed for the density QC. **Nothing in this package imports
torch.** UCE and SCimilarity embeddings are generated separately on a GPU node
and loaded as `.npy` through `embeddings.Precomputed`, which keeps a broken
foundation-model install from taking down the analysis.

### Reference density QC — run this first

```bash
python analysis/00_reference_density.py --h5ad hlca_core.h5ad --inspect
python analysis/00_reference_density.py --h5ad hlca_core.h5ad \
    --cell-type-col ann_level_3 --study-col dataset --outdir results/density_core
```

Use the **HLCA core** (584,900 cells, 14 datasets, healthy only), not the full
atlas. The extension was mapped onto the core with scArches, which removes
cross-study batch variation by construction — and cross-study batch variation is
exactly what the null is made of, so a null built from projected cells is
artificially narrow and biases toward finding gaps everywhere. The full atlas
also mixes IPF, COVID and CF tissue into the definition of "a genuine primary
cell"; if you use it, pass `--filter disease=normal`.

Always `--inspect` first. HLCA carries both the CELLxGENE CL `cell_type` and the
authors' curated `ann_level_1..5` hierarchy, and they are not interchangeable.

## Honest limitations

- Everything is demonstrated on simulations, not real tissue.
- **Power is the binding constraint, and lines matter more than studies.**
  Measured on HLCA across ciliated, AT2 and AT1: the smallest detectable shift
  is 0.26-0.32 score units with 5 lines and 0.20-0.23 with 10, while increasing
  the reference beyond 7 studies buys nothing. See the measured table in `DESIGN.md`. The power model
  assumes line-to-line variance equals study-to-study variance, so treat those
  numbers as an optimistic bound.
- The reference-density bias (trap 4) is characterised but not yet corrected.
- The line-level false-positive rate is estimated from a handful of replicate
  experiments and needs proper characterisation.
- The study-level null is bimodal when the reference has few studies.
- scVI and scTOP adapters are specified but not yet implemented.
- No perturbation prediction, by deliberate choice — see `ROADMAP.md`.

## License

MIT.
