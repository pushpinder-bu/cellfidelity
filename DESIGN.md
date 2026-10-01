# Design and pre-registered validation

## What this is actually claiming

Not that engineered-cell fidelity scoring is new — it is not. See the prior-art
table in `README.md` and the citations in `REFERENCES.md`. The claims here are
narrower:

1. **Scores of this kind are routinely computed with the cell as the unit of
   inference, and that is wrong.** It inflates significance by hundreds of
   orders of magnitude. Demonstrated in `analysis/01_pseudoreplication.py`:
   p = 3.7e-263 on data where the true gap is zero.
2. **The honest alternative is usually underpowered** with the data people
   actually have, and saying so is more useful than another score.
3. **Which representation you pick changes the answer**, and in lung the
   foundation models are not the strong choice.

## The confound, and why it is normalised rather than removed

iPSC-derived cells differ from primary cells along two kinds of axis at once:
biological (immaturity, incomplete specification, off-target identity) and
technical (dissociation, chemistry, depth, ambient RNA, donor, fresh vs frozen,
lab, year). Every technical axis is perfectly confounded with the comparison of
interest, because being iPSC-derived entails a different protocol. Batch
correction applied across the comparison of interest removes the biology too.

So: define the perfect score as the confound. For a query cell `q` and target
primary type `T` — collect primary `T` cells from many studies, hold one out,
split it in half; one half defines the **null** (distances from genuine primary
cells of an unseen study to the reference), and `q` scores as the fraction of
null distances at least as large as its own.

A population indistinguishable from real cross-study primary cells scores
Uniform(0, 1). Shortfall is measured in units of "how different do real labs
already look from each other".

This is a reframing of kBET's logic (null for whether a difference exceeds batch
variation) with two differences: the null is across studies *of the same
biological cell type*, so "perfect" means indistinguishable from a new primary
study rather than well-mixed; and it is per-cell and directional.

## Unit of replication

**One line is not a sample size.** A differentiation carries one batch draw;
the cell-level score is largely a readout of where that draw landed. Simulations
with the true gap set to zero gave independent lines median scores with sd ~0.3
spanning 0.04-0.96, and 20-33% false-positive calls.

`study_level_null` scores each genuine primary study *as if it were a foreign
population* — excluded from the reference entirely, exactly like an engineered
line. `score_lines` scores lines under the identical protocol, including
matching the reference size. `line_level_test` compares the two with a one-sided
Mann-Whitney U and refuses a verdict below three lines.
`naive_vs_line_level` runs both analyses side by side; that contrast is the
headline result.

Practical consequence: prefer **several independent lines or differentiations
with a few thousand cells each** over one line with 50,000 cells. The second
design cannot answer the question at any depth. See `data/README.md` for why
this is hard to satisfy with available public data.

## Representations

Baselines lead. Three 2026 benchmarks found foundation models no better than
HVG/PCA or scVI at assigning cells to reference types, and VCBench found PCA+kNN
beat every foundation model specifically on lung.

| representation | fit to data? | fold handling | role |
|---|---|---|---|
| HVG + PCA | yes | refit per fold | headline |
| scVI | yes | refit per fold | headline |
| scTOP | no (projection) | direct | headline |
| UCE | no (frozen) | direct on precomputed vectors | comparator |
| SCimilarity | no (frozen) | direct on precomputed vectors | comparator |

Every result is computed under all five and reported as concordant or not.
Disagreement is a finding.

**Atlas leakage.** No foundation model publishes a cell-level training manifest,
and HLCA is in CELLxGENE. UCE and SCimilarity may have been trained on the
reference being scored against; a fidelity score inflated by memorisation is the
main scientific risk to the frozen-model path. PCA, scVI and scTOP are immune.

## Pre-registered thresholds

Fixed in `cellfidelity/validation.py::THRESHOLDS` before any real data is
scored. Changing them after seeing results invalidates the exercise.

| check | criterion | if it fails |
|---|---|---|
| null calibrated | positive control median in [0.40, 0.60], p > 0.01 | uninterpretable; fix first |
| metric has power | different cell type scores <= 0.10 | metric is useless; stop |
| gap detected | query separated from positive control by >= 0.15 | report "no gap beyond batch" as the finding |
| depth independence | abs(Spearman rho) between depth and fidelity <= 0.30 | score is a depth readout |

## Validation plan

| id | question | status |
|---|---|---|
| V1 | does the gap exceed cross-study variation among real primaries? | implemented, passes on synthetic |
| V2 | do more mature samples score higher (time course, engraftment)? | needs real data; GSE137811, GSE200886 |
| V3 | do isogenic mutant/corrected pairs differ in the known direction? | needs real data; GSE160801, GSE272862 |
| V4 | do negative controls collapse and held-out primaries score 0.5? | implemented, passes |
| V5 | is the score independent of sequencing depth? | implemented, not yet run on real data |

V3 is the strongest test available: an isogenic pair shares donor, protocol, lab
and often sequencing run, so the batch confound is removed by construction and
any score difference is biology. It is also the one place where n = 1 line is
defensible, because the comparison is within-line.

## Three traps found during validation

**Embedding-fit asymmetry.** Fitting a learned representation once on the full
reference lets the held-out study shape the basis while the query does not. The
query is partially projected onto the reference manifold and scores 0.74 against
a true gap of zero. Fixed by refitting per fold. Frozen embeddings are immune.

**Scale mismatch between effects.** A gap specified as a unit vector while batch
effects have norm `batch_scale * sqrt(n_programs)` is invisible at any plausible
setting. The real-data analogue is assuming a maturation deficit is large
relative to protocol differences. It generally is not. At `gap_scale = 1.0` — a
shortfall exactly as large as a typical between-study difference — detection
succeeds in roughly half of 5-line experiments. That is the honest power
statement.

**Bimodal study-level null.** Each study pair contributes a near-binary value,
because it asks which of two single batch draws landed further from the
reference. With few reference studies the null is coarse and power is poor. Many
studies are not optional.
