# Design and pre-registered validation

## The problem this is built around

iPSC-derived cells differ from primary cells along two kinds of axis at once:

- **biological** -- immaturity, incomplete specification, off-target identity
- **technical** -- dissociation, 10x chemistry, depth, ambient RNA, donor,
  fresh vs frozen, lab, year

Every technical axis is perfectly confounded with the comparison of interest,
because *being iPSC-derived* entails a different protocol. No amount of batch
correction removes this, and batch correction applied across the comparison of
interest will happily remove the biology too.

## The move

Do not attempt to remove the confound. Define the perfect score as the
confound.

For a query cell `q` and target primary cell type `T`:

1. Collect primary `T` cells from many studies.
2. Hold out one study `i`. Split it in half.
3. One half defines the **null**: distances from genuine primary `T` cells,
   from a study the reference has never seen, to the reference.
4. Score `q` as the fraction of null distances at least as large as `q`'s.

A population indistinguishable from real cross-study primary cells scores
Uniform(0, 1). Shortfall is measured in units of "how different do real labs
already look from each other".

### Why a percentile and not a distance

A distance is in arbitrary embedding units and is not comparable across
representations, cell types, or datasets. A percentile against a null made of
real primary cells is comparable across all of them, and its null hypothesis is
stated rather than assumed.

### Why the distribution and not the mean

A single number hides the shape. Uniformity of the whole score distribution is
the actual claim being tested, so the KS statistic against Uniform(0, 1) is
reported alongside the median.

## Unit of replication

**One line is not a sample size.** A differentiation carries one batch draw;
the cell-level score is largely a readout of where that draw landed. Simulations
with the true gap set to zero gave independent lines median scores with sd ~0.3
spanning 0.04-0.96, and 20-33% false-positive calls.

So the null must be built at the same level. `study_level_null` scores each
genuine primary study *as if it were a foreign population* -- excluded from the
reference entirely, exactly like an engineered line -- and `score_lines` scores
lines under the identical protocol, including matching the reference size.
`line_level_test` then compares the two with a one-sided Mann-Whitney U and
refuses to return a verdict below three lines.

Practical consequence for data selection: prefer **several independent lines or
differentiations with a few thousand cells each** over one line with 50,000
cells. The second design cannot answer the question at any depth.

## Representations

The contribution is the calibration, not the model. Every result must be
computed in at least three representations and reported as concordant or not.

| representation | fit to data? | fold handling |
|---|---|---|
| HVG + PCA | yes | must refit per fold |
| scVI | yes | must refit per fold |
| UCE | no (frozen) | score precomputed vectors directly |
| SCimilarity | no (frozen) | score precomputed vectors directly |

If the ranking is the same in HVG+PCA as in UCE, the foundation model added
nothing, and the README says so.

## Pre-registered thresholds

Fixed in `cellfidelity/validation.py::THRESHOLDS` before any real data is
scored. Changing them after seeing results invalidates the exercise.

| check | criterion | if it fails |
|---|---|---|
| null calibrated | positive control median in [0.40, 0.60], p > 0.01 | uninterpretable; fix before reading anything |
| metric has power | different cell type scores <= 0.10 | metric is useless; stop |
| gap detected | query separated from positive control by >= 0.15 | report "no gap beyond batch" as the finding |
| depth independence | abs(Spearman rho) between depth and fidelity <= 0.30 | score is a depth readout; fix before interpreting |

## Validation plan

| id | question | status |
|---|---|---|
| V1 | does the gap exceed cross-study variation among real primaries? | implemented, passes on synthetic |
| V2 | do more mature samples score higher (time course, engraftment)? | not started, needs real data |
| V3 | do isogenic mutant/corrected pairs differ in the known direction? | not started, needs real data |
| V4 | do negative controls collapse and held-out primaries score 0.5? | implemented, passes |
| V5 | is the score independent of sequencing depth? | implemented, not yet run on real data |

V3 is the strongest test available, because an isogenic pair shares donor,
protocol, lab and often sequencing run. The batch confound is removed by
construction, so any score difference is biology.

## Two traps found during validation

Both were discovered on synthetic data, which is the reason to have it.

**Embedding-fit asymmetry.** Fitting a learned representation once on the full
reference lets the held-out study shape the basis while the query does not. The
query is then partially projected onto the reference manifold and scores higher
than it should: 0.74 against a true gap of zero. Fixed by refitting per fold.
Frozen pretrained embeddings are immune.

**Scale mismatch between effects.** A "gap" specified as a unit vector while
batch effects have norm `batch_scale * sqrt(n_programs)` is invisible at any
plausible setting. In real data the analogue is assuming a maturation deficit is
large relative to protocol differences. It generally is not. The simulator now
expresses gaps in units of batch effect, and `gap_scale = 1.0` -- a shortfall
exactly as large as a typical between-study difference -- is detected in only
about half of 5-line experiments. That is the honest power statement.
