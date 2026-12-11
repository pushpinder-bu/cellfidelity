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

## Six traps found during validation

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

**Reference density changes the answer, and flips its sign.** The calibrated
percentile is not scale-free with respect to how many reference cells each study
contributes for the target cell type. Scoring gap-free engineered lines against
a study-level null:

| cells per study per cell type | line score minus study null |
|---|---|
| 30 | **+0.51** |
| 100 | +0.39 |
| 200 | **-0.17** |

With a sparse reference the learned basis is fit on too few cells, distances
become noisy, and the median over a 150-cell query behaves differently from the
median over a 30-cell null. The bias is large enough to invent or erase a
fidelity gap on its own, and it is not detectable from within a single analysis.

Practical requirement: **the reference needs many studies *and* adequate cells
per study for the specific target cell type.** AT2 in HLCA is comfortable. Rarer
targets, transitional states, and anything where the reference annotation is
thin are exactly where this will silently mislead. Characterise the density
curve for each target type before interpreting its score. Frozen pretrained
embeddings should be less exposed, since no basis is fit -- that is a testable
prediction and worth running as its own experiment.

**The percentile is a calibrated yes/no, not a magnitude.** Measured on real
data (SFTPC I73T iAT2 vs primary AT2, HLCA core, Oct 2026):

| population | distance past null median | fidelity score |
|---|---|---|
| primary study, held out | 0.15 spreads | 0.374 |
| engineered, four populations | 1.10-1.36 spreads | 0.013-0.023 |

An **eightfold** difference in displacement becomes a **twenty-fivefold**
difference in score. The percentile counts null mass, and in the tail there is
almost none, so a moderate displacement reads as a catastrophic score. Nothing
here is saturated -- only ~26% of engineered cells lie beyond the null's
maximum -- so these are genuine measurements, just on a severely compressed
scale.

Consequence: a score of 0.02 does not mean "twenty-five times worse" than a
score of 0.5, and reporting tail scores as effect sizes overstates the gap by a
large factor. Use the score to answer *is this population inside the range of
genuine primary variation?* and report `n_spreads` from
`replication.distance_diagnostics` when the question is *by how much?*. This
applies to every percentile-style fidelity score in the literature, not only
this one.

**Corollary: fold-to-fold scatter swamps the comparison, and pairing removes
it.** Marginal `n_spreads` estimates carry an SD of ~0.28-0.33 across folds,
larger than the entire range separating the four engineered populations
(0.26). Subtracting two populations *within* a fold cancels the shared choice
of held-out studies and drops the SD to 0.04-0.08 -- enough to resolve a
difference an order of magnitude smaller than the marginal noise. Always
compare within fold; see `replication.paired_within_fold`, which deliberately
reports no p-value because folds are re-draws of one dataset rather than
independent replicates.

## Measured: composition vs identity on a real isogenic pair (Oct 2026)

GSE160801, SFTPC I73T, scored against 22,401 HLCA primary cells spanning 23
annotated types (target AT2 at 800 cells/study, other types at 100; 7 studies
usable for folds; `analysis/06_composition.py`).

**The real-data positive control passed.** A held-out primary AT2 study, pushed
through the identical selection pipeline, came back **98.2% on-target, 1.1%
out-of-distribution, n_spreads -0.036**. Every engineered row is read against
that, not against 100%.

| population | on-target | OOD | target vote | n_spreads all | n_spreads on-target |
|---|---|---|---|---|---|
| primary (held out) | 0.982 | 0.011 | 0.983 | -0.036 | -0.044 |
| mutant d30 | 0.445 | 0.265 | 0.481 | 1.033 | 0.715 |
| corrected d30 | 0.464 | 0.337 | 0.549 | 1.071 | 0.756 |
| corrected d113 | 0.478 | 0.325 | 0.589 | 1.097 | 0.917 |
| mutant d113 | 0.672 | 0.253 | 0.754 | 0.956 | 0.807 |

**Three findings.**

**1. A quarter to a third of engineered cells match nothing.** OOD runs
25-34% against 1.1% for the anchor -- not "matching the wrong type", but further
from the entire 23-type primary lung reference than 99% of genuine primary AT2
cells. This number has now held across three complete reference redesigns
(equal-cap/majority-vote, two-cap/plurality, and the fold-floor fix), which is
why it is the one quoted first. Off-target cells go overwhelmingly to `Basal`.

**2. The day-113 genotype difference is predominantly identity, not
composition.** Paired within fold:

| contrast | all cells | on-target only |
|---|---|---|
| d30: corrected - mutant | 0.038 +/- 0.044, 1/8 folds negative | 0.042 +/- 0.066, 3/8 negative |
| d113: corrected - mutant | 0.141 +/- 0.040, 0/8 negative | **0.111 +/- 0.019, 0/8 negative** |

Restriction removes only 21% of the d113 gap, and the residual is measured
*more* precisely than the whole-culture version (5.7x its SD versus 3.5x). The
d30 contrast is noise in both readouts.

**3. Depth is unlikely to be driving it.** The corrected arm has the higher
OOD fraction and the larger distance at *both* timepoints, while the library
depth difference between arms **flips sign** between them (d30: corrected
13,472 vs mutant 14,978; d113: corrected 24,399 vs mutant 18,353). A common
cause that reverses while the effect does not is not a common cause. This
weakens the depth confound without discharging it -- depth could still act
non-linearly -- but it is no longer the leading explanation.

### What this does *not* establish

Two clones, one differentiation each per timepoint. A stable, reproducible
difference between **clone B2 and clone C11** is exactly what was measured; that
it is attributable to the *SFTPC genotype* rather than to clone-to-clone
variation is not shown and cannot be shown from this design. Clonal variation
between iPSC lines is large and well documented, and separating it from a
genotype effect is precisely what the line-level argument in this repository
exists to demand. This dataset is a real-data illustration of that argument, not
an exception to it.


**n_spreads assumes the null has spread.** The unit divides by the null's
10-90% width, which is fine when that width is a meaningful fraction of the
distances involved and useless when it is not. Measured on UCE embeddings:
primary AT2 cells sit so close together that the null's width was **0.0064
against a median of 0.107 -- 6%**. Dividing by a denominator that small, which
also varies between folds, gave the *anchor* `n_spreads` **1.68 +/- 7.19** -- a
standard deviation four times the estimate, on the one population whose answer
should be zero. The number still looks like a measurement.

Both diagnostics now compute this ratio per fold, report it as
`null_scale_ratio`, and warn below 0.10.

**Paired within-fold differences are exempt**, and this is the second
independent argument for pairing. Two populations compared inside one fold share
that fold's denominator, so it cancels in the subtraction. In the same UCE run
the marginal SDs ran 3.3-7.2 while the paired SDs stayed at 0.058-0.069.

Expect this wherever the reference is tightly packed, which is most pretrained
embeddings. Report bounded quantities -- the composition fractions, the
percentile -- for magnitude there, and keep `n_spreads` for the paired contrast.


## Measured: does it replicate in a representation not fit on the reference?

UCE (4-layer, 1280 dims, cosine) on the identical cell set -- 29,738 cells, zero
dropped, row order unchanged -- scored with nothing fit anywhere
(`analysis/07`, `08`).

**The anchor behaves identically in both representations.**

| | HVG+PCA | UCE |
|---|---|---|
| anchor on-target | 0.982 | 0.987 |
| anchor OOD | 0.011 | 0.003 |
| anchor n_spreads | -0.036 | -0.045 |

This is the result that licenses the rest. It also closes the leakage worry: UCE
trained on public atlases that plausibly include HLCA, so an implausibly good
anchor would have been a symptom rather than a success. It is not inflated.

**The finding replicates and strengthens.**

| | HVG+PCA | UCE |
|---|---|---|
| engineered on-target | 0.445-0.672 | **0.058-0.230** |
| engineered OOD | 0.253-0.337 | **0.547-0.890** |

A representation fit on nothing puts *more* of the engineered population outside
the primary reference, not less. So "a substantial fraction of these cells have
no counterpart in primary lung tissue" is not an artifact of HVG+PCA, and
HVG+PCA was the conservative choice.

**The day-113 clone contrast replicates.** Paired within fold, on-target cells:

| | HVG+PCA | UCE |
|---|---|---|
| d113: corrected - mutant | +0.111 +/- 0.019, 0/8 negative | +0.167 +/- 0.069, 0/5 negative |
| d30: corrected - mutant | +0.042 +/- 0.039, 3/8 negative | -0.040 +/- 0.058, 2/4 negative |

Same sign, same ordering, comparable magnitude, in two spaces with nothing in
common. d30 is noise in both -- so the sign flip in the d30 row is two noisy
estimates of zero, not a contradiction. (The *all-cells* d30 contrast does flip
sign between representations; it is downstream of marginal `n_spreads`, which
trap 6 says not to read here.)

**What still does not change.** Two clones, one differentiation each per
timepoint. Replicating across representations rules out the representation; it
does not manufacture a second differentiation. The contrast remains B2 versus
C11, not corrected versus mutant.


## Crossed line x cell-type designs

When the same line is differentiated to several target types, the line carries
one shared batch draw across all of them, so it can be estimated and subtracted:
`fidelity(line i, type j) = 0.5 + line_i + type_j + residual`. See
`cellfidelity.design`. The model is anchored at 0.5 rather than the grand mean,
because the scores are already percentile-calibrated and a panel of mostly-poor
cell types would otherwise make a poor type look average.

**The additive form is an assumption, and on the one public crossed dataset it
fails for lineage purity (9 Dec 2026).** `analysis/21_crossed_composition.py`
fits `line + protocol` to the on-target fraction in Naas et al. 2025 (GSE277968:
eight lines, four protocols, 69 organoids). Residual SD 24.1 points on 23 df
against 4.4 points between two independent experiments of the same line, a ratio
of 5.4; 7.2 on the logit scale; 3.8 to 6.2 inside each of the three capture
blocks; twelve rank reversals. Three consequences for anything built on this
section:

1. The synthetic validation below shares the model's assumption, so it could not
   have found this.
2. With one differentiation per line × type, interaction and noise are the same
   term. **Two independent differentiations per cell is the minimum** that lets
   the model say which it is looking at.
3. `type_j` remains estimable as an average over lines, but its standard error
   is set by the interaction, not by the residual noise, and it should be
   reported that way.

Limits: composition only, on the authors' labels, in brain. The error term rests
on four differences from one line. The calibrated identity score is untested.

Status on synthetic data (`analysis/02_crossed_design.py`, 5 lines x 5 types):
a large gap (2.0x batch) is recovered with no false positives among three
gap-free types; a moderate gap (1.5x batch) is **not** detected -- the effect is
in the right direction but the interval includes zero. Expect to need more lines
than feels necessary, and measure ICC_line on real data before designing
anything around it.

## Measured on real data: study count vs power

First real-data result, 6 Oct 2026. HLCA core, ciliated lineage
(`ann_level_3`, nasal excluded), 10,317 cells across 10 studies capped at 1,500
each, HVG+PCA, 5 reps per rung.

**Calibration holds everywhere.** The cell-level positive control ran 0.487 to
0.509 and the study-level null mean 0.489 to 0.503 across the whole ladder,
including at three studies. Neither readout drifts. Whatever else limits this
method, miscalibration of the null is not it.

**Bimodality falls with study count** — 0.60 at k=3, 0.40 at k=5, 0.21 at k=7,
0.20 at k=10 — as predicted, and it is what drives the power curve.

**Smallest detectable shift, in score units** (lower is better; a faithful
population scores 0.5):

| reference studies | 3 lines | 5 lines | 10 lines | 20 lines |
|---|---|---|---|---|
| 3 | — | — | — | — |
| 5 | 0.520 | 0.420 | 0.285 | 0.205 |
| 7 | 0.395 | 0.315 | 0.220 | 0.165 |
| 9 | 0.420 | 0.320 | 0.240 | 0.175 |
| 10 | 0.400 | 0.315 | 0.220 | 0.165 |

Two conclusions, both of which change the project's design guidance:

**Seven reference studies is enough.** The curve is flat from k=7 onward — going
to 9 or 10 buys nothing measurable. This matters because AT2 has exactly 7
studies at >=100 cells, which the density QC flagged as "marginal". It is not
marginal; it sits at the plateau.

**Lines are the binding constraint, not studies.** At k=10, going from 5 to 10
lines improves the detectable shift from 0.315 to 0.220, while going from 7 to
10 studies improves it by nothing. Spend effort on independent differentiations,
not on finding more reference atlases.

### All three lineages, measured

AT2 and AT1 run 6-7 Oct 2026, same settings. Study counts match the density QC
exactly: AT2 keeps 7 studies, AT1 keeps 5, after dropping those below 100 cells.

| lineage | studies | bimodality | 3 lines | 5 lines | 10 lines | 20 lines |
|---|---|---|---|---|---|---|
| ciliated | 10 | 0.20 | 0.400 | 0.315 | 0.220 | 0.165 |
| AT2 | 7 | 0.20 | 0.405 | 0.315 | 0.230 | 0.165 |
| AT1 | 5 | 0.11 | 0.325 | 0.260 | 0.200 | 0.155 |

Calibration holds in all three: positive control 0.488-0.515, study-level null
mean 0.486-0.509, no drift anywhere on any ladder.

**The plateau replicates.** AT2 at its 7 studies lands on 0.315 / 0.230, within
a grid step of ciliated at 7 *and* at 10. Two independent lineages agreeing that
k=7 is sufficient is much stronger evidence than the single ciliated curve.

**AT1 is the best-powered lineage, not the worst.** This inverts the prediction.
AT1 was flagged as the thin one -- 7,937 cells, 5 studies -- and it returns the
smallest detectable shift of the three. The reason is visible in the null:
AT1's study-level null has bimodality 0.11 and sd 0.186, against 0.20/0.234 for
ciliated. AT1 cells from different studies simply look more alike than ciliated
cells do, and a tighter null needs a smaller shift to clear it. Study count was
never the binding constraint; cross-study biological consistency is.

A caveat that cuts the other way: AT1's null may be tight *because* AT1 are
chronically under-captured. If only the most robust AT1 survive dissociation,
the reference describes "AT1 that survive dissociation" rather than AT1, and it
is homogeneous for a technical reason. That would give real power against the
wrong target. Worth checking whether AT1 per-study capture rate correlates with
dissociation protocol before leaning on this lineage.

### Design specification

Across all three lineages at their available study counts, **10 independent
lines detect a shift of 0.20-0.23 score units**; 5 lines detect 0.26-0.32. Ten
lines is the number to design around. More reference studies are not worth
chasing.

### The assumption this rests on

The power calculation draws simulated lines *from the study-level null itself*
and shifts them down. That assumes line-to-line variance equals study-to-study
variance. If independent iPSC lines are more variable than independent primary
studies -- which is plausible, given clone-to-clone variation on top of
differentiation batch -- the real power is worse than this table says. The
numbers are therefore an optimistic bound until line-level variance is measured
directly from the engineered data, which is what the crossed design does.

## Showing it: the identity map

Every readout above is a table. Tables are the right object to argue from and
the wrong object to hand a bench scientist, who reads flow plots for a living.
`analysis/09_identity_map.py` draws the composition decomposition in that
grammar: one dot per cell, a gate drawn on a control, and the fraction of each
population inside the gate.

The control is a **held-out primary study** -- real primary cells of the target
type from labs that contributed nothing to the reference they are scored
against -- pushed through the identical classifier on every fold. The gate is
the 95% containment contour of those control cells. The headline is then the
number a flow panel reports: *what fraction of this sample falls inside the
gate drawn on the control*. It is not a new statistic. It is `frac_on_target`
and the null percentile, drawn.

Three decisions in it are load-bearing.

**The y axis is a percentile, not a distance.** Each fold fits its own
embedding, so raw k-NN distances from different folds are not on one scale and
averaging them across folds mixes units -- the same mistake trap 6 caught in
`n_spreads`. Each cell's distance is converted to its percentile against that
fold's own null *before* averaging. The axis then means one thing everywhere:
50% is an unremarkable primary cell from an unseen lab, 1% is further from the
reference than 99 out of 100 of them. Plotted on a log axis, as a flow plot
would be.

**The gate is fitted in logit space.** Both axes are bounded fractions and both
pile against a bound -- the control's identity vote at 1.0, the engineered
cells' percentile at the floor. A Gaussian kernel on bounded piled-up data
leaks across the boundary and the contour comes out wrong. The kernel is fitted
on logit-transformed coordinates and the contour mapped back.

**The control is scored per cell, by the same code, in the same call.** This is
the fairness rule from `composition.py` applied to the picture: a gate is only
honest if the cells defining it were classified by the classifier that judges
everything else. `composition_diagnostics(return_cells=True)` therefore emits
the anchor as a population in its own right, keyed by reference row index.

### What the figure cannot carry

The gate is two-dimensional, so a cell inside it is indistinguishable from
primary *on these two axes*, not a primary cell. The gate is a density estimate
and carries no error bar; nothing in the figure is a test. The error bars for
this comparison remain the paired within-fold table, and that table is still
what the argument rests on -- the map is how to show it, not what to claim from
it.

One asymmetry is worth stating in any caption. Engineered cells are scored in
every fold; a control cell is scored only in the folds where its own study is
held out, so its coordinates are averaged over fewer folds and its cloud is, if
anything, slightly wider than matched averaging would give. That makes the gate
generous and every engineered percentage conservative, which is the direction
to err in.

A guard fires when more than 80% of control cells sit at an identity vote of
1.0: the gate then has no width on x and the figure is reading the percentile
axis alone. That is the expected behaviour against a reference of few,
well-separated types, and a sign of a reference that is not posing a real
classification question.

## Is "no match" a property of the cell, or of the type it resembles?

The OOD threshold is calibrated on the **target** type's null and then applied
to every query cell. That is what makes "no match" mean something — it is set
by real primary cells, per fold, rather than chosen — but it is calibrated on
one type and applied to all of them.

If primary basal cells are intrinsically more scattered in this reference than
primary AT2 cells, a genuinely basal-like engineered cell clears an
AT2-calibrated line for the wrong reason, and "matches nothing" is really
"matches something variable". The measured instance that makes this worth
checking: 25–34% of engineered cells were OOD, and the off-target cells that
were *not* OOD went overwhelmingly to `Basal`. If `Basal` is the type the
threshold is unfair to, an unknown part of that fraction is misattributed.

`analysis/10_ood_calibration.py` runs real primary cells of **every** annotated
type, from studies the reference has never seen, through the identical rule.
Three numbers per type:

- `frac_ood` — nominally `1 - ood_quantile` for the target type, by
  construction. Any other type materially above that is a type the threshold is
  unfair to.
- `label_recall` — among the cells the rule was willing to name, how often it
  named them correctly. If this is low for `Basal`, then `off-target: Basal` is
  a direction, not an identification, and must stop being written as one.
- `frac_called_target` — a real primary cell of another type called *on-target*.
  The false-positive rate of the on-target gate, which the on-target fraction
  quoted for any engineered population silently contains.

### The thresholds were fixed before the first run

In `validation.THRESHOLDS`: nominal 1%, a 5% ceiling for any non-target type, a
50% floor for label recall, a 10% ceiling for leakage into the on-target call.
They are pre-registered because the tempting failure mode here is to look at the
basal number first and then decide what counts as fair.

### Two details that decide whether the answer means anything

**Where the query cells come from.** Both held-out studies supply query cells
for non-target types — neither is in the reference, so neither is circular. For
the target type only the *second* held-out study is used, because the first one
**is** the null: scoring it against its own threshold returns the nominal rate
by construction and proves nothing.

**The folds mirror rather than replay `analysis/06`.** Same construction, same
floors, its own draws. The question is the distribution of per-type rates under
this rule, not the reproduction of one run's fold assignments.

### If a type is flagged, the fix is not to loosen the threshold

Loosening it would make every number incomparable with the runs already done.
The fix is to report the OOD fraction alongside the per-type rates, so a reader
can see what the rule costs each type, and to restate the headline as "match
nothing *under a threshold calibrated on AT2*".

### What the check cannot do

Every query cell is annotated by the atlas, so this measures the rule against
*the reference's own* idea of each type. A type whose HLCA annotation is itself
a grab-bag looks unfairly treated when it is the annotation that is loose —
which is why `Rare` is excluded by default. And it is a check on held-out
primary cells; it says nothing about a cell state absent from the atlas, which
is the case the engineered populations are actually in.

### Measured, 13 Oct 2026: it is not type-neutral, and the shape says why

AT2, the target, came back at **1.3%** against a nominal 1% — the machinery is
calibrated, so the rest of the table is readable. Fifteen of twenty-two
non-target types then cleared the pre-registered 5% ceiling, `Basal` among them
at 11.0%.

The pre-registered rule did its job. But the *shape* of the failure is not the
one the check was written to expect:

| | |
|---|---|
| target `AT2` | 1.3% |
| median non-target type | **7.0%** |
| immune types (mast, DC, B, T, mono, macro) | 4.5–7.3% |
| `Basal`, `AT1` | 11.0%, 10.8% |
| fibroblast / myofibroblast / activated SM | 19.3–31.2% |

A per-type heterogeneity problem looks like a few named types standing above a
floor near nominal. This is a **floor at 7% lifting everything**, with a genuine
excess on top for one family. Mast cells, dendritic cells and B cells are not
heterogeneous in any interesting sense and sit nowhere near AT2 in expression
space; they have no biological reason to be at 7%.

**The leading explanation is reference density, not heterogeneity.** The target
type is capped at 800 cells per study and every other type at 100 — an 8×
asymmetry, introduced deliberately in trap 4 because equal caps starved the
target reference. The OOD statistic is a k-NN distance, k-NN distance depends on
local reference density, and the threshold sits at the 99th percentile where a
modest shift in distance becomes a large shift in exceedance. So the threshold is
calibrated in a dense region and applied in sparse ones, and every non-target
type is lifted together.

Two observations that do not fit density alone, and belong on the record:

- The fibroblast family (19–31%) is split across four `ann_level_3` labels, so
  that *region* of the reference carries ~400 cells per study rather than 100 —
  more density than the types at 7%, and the highest rates anyway. Activated
  stress response and myofibroblasts are **states**, not settled identities.
  That is heterogeneity, honestly earned.
- `Basal` and `AT1` sit ~4 points above the floor. Some of that is likely real.

**What it costs the headline.** For each engineered population, take the
composition of the cells the rule was willing to name and ask what OOD rate a
genuine primary culture of that composition would have produced, using these
per-type rates:

| population | observed OOD | expected if primary | attributable |
|---|---|---|---|
| mutant d30 | 26.5% | 5.1% | 19% |
| corrected d30 | 33.7% | 4.2% | 12% |
| corrected d113 | 32.5% | 4.1% | 13% |
| mutant d113 | 25.3% | 2.3% | 9% |

**Nine to nineteen per cent**, assuming generously that every off-target cell is
basal-like. Four fifths of the OOD fraction is not explained by the rule's
type-dependence. The finding stands; the word "nothing" needs a footnote.

The honest restatement, which is what goes in any figure caption: *a quarter to
a third of engineered cells have no match in a 23-type primary lung reference
under a threshold calibrated on AT2, against 1.1% for a held-out primary AT2
study and a 7% floor for primary cells of other types.*

### Three fixes, and one diagnostic still to run

1. `None` — `ann_level_3`'s unannotated bucket — is now excluded by default
   alongside `Rare`, in both `06` and `10`. It can never vote for the target and
   `off-target: None` names nothing. **This changes the reference, so `06`, `08`
   and `10` must be re-run together and earlier numbers are not comparable.**
2. A type seen in fewer than `--min-folds` folds is reported as *not assessable*
   rather than flagged. The first run put `Smooth muscle FAM83D+` on the unfair
   list from 39 cells in one fold with no standard deviation at all.
3. `excess_over_floor` is reported beside `frac_ood`, because the floor and the
   excess are different quantities with different fixes.

Still to run: the same check with **equal caps**, which separates the two
explanations. The target's own rate stays near nominal either way — its null is
computed in whatever reference it is given. The non-target types are the
readout, and the prediction is recorded here before the run: *if density is the
driver they converge toward nominal; if heterogeneity is, the same types stay
high.* `BALANCED=1 qsub scripts/run_ood_calibration.qsub`.

The balanced run is a diagnostic, not a replacement. The unequal caps exist
because equal ones break the density the distance depends on. The question is
what the current caps cost, not whether to abandon them.

### A separate finding in the same table

`Secretory` cells are called **on-target for AT2 14.2% of the time** — real
primary secretory cells passing the AT2 gate. That is the first measurement of
the on-target gate's false-positive rate, it is above the pre-registered 10%
ceiling, and it means every on-target fraction this project quotes contains some
secretory-like contamination. It is small next to the 44–67% figures, and it is
not zero.

### Trap 8: a diagnostic that moves the instrument cannot measure the specimen

The balanced-caps run was supposed to separate reference density from genuine
heterogeneity. It did not, and the reason is worth more than the question it
failed to answer.

Setting `--max-per-study-target` down to the other types' cap does not equalise
density. **The other types were already at their cap**: their reference changed
by a median of 2.1% between the two runs, while the target's fell 87% (4,025 →
525 cells per fold). So the run did not raise anyone; it starved the target. And
in starving the target it changed two things the measurement depends on:

- **the null that defines the threshold** — from ~500 cells to ~100;
- **the embedding** — `HVGPCA` is refit per fold, and a reference that is 4%
  target selects different highly-variable genes and different components than
  one that is 26% target.

Measured consequence: every non-target rate rose by a median **1.5×** with its
own density unchanged, and the median non-target type went 7.3% → 13.4%. The
comparison is uninterpretable.

**The canary was in the design and it died.** The unbalanced report predicted,
in writing, that *"the target's own rate stays near nominal either way — its
null is computed in whatever reference it is given, so it is calibrated by
construction."* It came back at **4.8% ± 6.5%**, against 1.5% ± 2.1%. That claim
was wrong, and its being wrong is the finding.

The density question is still open. The run that would answer it **raises
`--max-per-study-other`** toward the target's cap and leaves the null and the
target's reference alone. It is memory-hungry — the reference is densified — and
is not scheduled.

### Trap 9: a 99th percentile needs points in the tail

The OOD threshold is the `ood_quantile` of the null distances. With `n_null =
500` the 0.99 quantile sits on about the fifth-largest observation, and with the
~100 the balanced run left it, on the largest. That is not a threshold, it is an
order statistic with a long tail, and because the OOD rate is convex in the
threshold near the tail the noise does not average out — it biases the mean
upward as well as widening it.

The evidence is the target type itself, which should be the most stable row in
the table:

| null cells | target OOD rate |
|---|---|
| ~500 | 1.5% ± 2.1% |
| ~100 | 4.8% ± 6.5% |

The fold SD exceeds the mean in both. It exceeds the mean for 6 of 20 non-target
types as well.

Two consequences, both now in the code:

1. `ood_type_calibration` warns when the null carries fewer than `10/(1-q)`
   cells, which is ~1,000 at `q = 0.99`. Neither run met it.
2. `--n-null` defaults to 800 rather than 500 in `analysis/10`. The cells were
   already loaded and subsampling them away bought nothing. **It must match the
   `analysis/06` run being calibrated**, so the next set is run with
   `N_NULL=800` throughout.

### What the first run actually supports, read with its own spread

The pre-registered rule is applied to the mean, as written, and flags 16 of 20
types. Subtracting one fold-to-fold SD — a **second read, reported beside the
rule and never instead of it** — leaves two:

| | |
|---|---|
| above 5% on the mean | 16 of 20 |
| above 5% by more than one fold SD | **`SM activated stress response`, `Fibroblasts`** |
| fold SD ≥ mean | 6 of 20 |

One SD, not a standard error. Folds are re-draws of one dataset, not independent
replicates, so dividing by √n_folds would claim replication this design does not
have — the objection this repository makes to cell-level p-values, applied to
itself.

Both survivors are fibroblast-lineage **states** rather than settled identities,
which is the answer a lung biologist would have given in advance. And the type
that mattered for the headline — **`Basal`, at 0.113 ± 0.089** — is *not*
reliably above the line. The attributable-fraction bound computed earlier used
Basal's point estimate of 11%, so that bound (9–19%) is an upper one in two
senses now, not one.

## Measured, 13 Oct 2026: the band between "no match" and "indistinguishable"

The identity map ran on GSE160801 with `None` excluded. Two things came out of
it, and the second is the more important.

**First, the finding replicates under the changed reference.** Paired within
fold, on-target: d113 **+0.110 ± 0.021, 0/8 negative** (was +0.111 ± 0.019);
d30 +0.045 ± 0.066, 3/8 negative. Dropping `None` from the reference moved
nothing. The anchor is 98.3% on-target, 1.1% OOD.

**Second, the gate is effectively one-dimensional, and saying so leads somewhere
better.** The degenerate-gate guard fired: **91% of control cells sit at an
identity vote of 1.0**. The picture looks two-dimensional and is reading the
percentile axis alone, because against a 22-type HLCA reference the target type
is not competing with anything for a real primary AT2 cell's neighbours.

So the honest readout is the one-dimensional one, and it exposes a population
neither existing number can see. The control's 5th-percentile cell sits at
**9.8%** of the cross-study null — 95% of real held-out primary cells are at
least that close to the reference. Then:

| population | called on-target | of those, below the control floor | = share of all cells |
|---|---|---|---|
| primary (held out) | 98.3% | 3.9% | 3.8% |
| mutant d30 | 48.8% | 36.7% | 17.9% |
| corrected d30 | 51.3% | 49.9% | 25.6% |
| mutant d113 | 74.2% | 64.3% | 47.7% |
| corrected d113 | 53.1% | **79.3%** | **42.1%** |

A cell in that band has nearest primary neighbours that vote for AT2 **and** sits
further from the reference than 95% of real primary AT2 cells. It is not
unmatched — it is above the no-match threshold, so `frac_ood` cannot see it —
and it is not acceptable either, so `frac_on_target` counting it as a success is
misleading. Between a quarter and a half of every engineered population lives
there, against 3.8% of the control.

That is the sharpest sentence this project has produced, and it costs nothing
new: it is the same per-cell table, read on one axis instead of two.

### Gate percentages now carry a spread

`--gate-bootstrap` (default 20) resamples the control, refits the gate, and
recomputes every percentage: control 95 ± 0%, engineered 4 ± 1% to 16 ± 3%. It
measures one source of variation — which control cells defined the gate — and
nothing about folds or biology. Added because trap 9 was a tail statistic
reported without its spread, and this was the next one.

### A discrepancy to expect between the two tables

`analysis/09` reports a **consensus** call per cell (the modal call across
folds); `analysis/06`'s summary reports the **mean per-fold fraction**. A cell
on-target in 5 of 8 folds counts as 1.0 in the first and 0.625 in the second, so
consensus inflates whichever call is dominant: corrected d113 reads 53.1%
on-target in the map and 49.0% in the composition table. Both are right and they
are different estimands. Quote the composition table for a fraction; quote the
map for a per-cell call.

## Measured, 13 Oct 2026: UCE — the control replicates, the ranking saturates

The identity map and the composition decomposition were run on the same cells in
UCE's 1,280-dimensional frozen space. Four things, in order of how much they
change.

**1. The control is identical in both representations.** 98.7% on-target, 0.33%
OOD, **95.05 ± 0.36% inside its own gate**, and 4.3% of its on-target cells
below the control floor — against 98.3% / 1.1% / 95.0 ± 0.4% / 3.9% in HVG+PCA.
Two representations with nothing in common put the same held-out primary study
in the same place. That is what licenses reading anything else.

**2. The d113 contrast replicates.** Paired within fold, on-target:
**+0.167 ± 0.069, 0/5 folds negative**, against +0.110 ± 0.021, 0/8 in HVG+PCA.
Same sign, same ordering, comparable magnitude, unrelated spaces.

**3. The band statistic saturates and must not be used to rank.**

| | HVG+PCA | UCE |
|---|---|---|
| control, on-target below floor | 3.9% | 4.3% |
| engineered, share of on-target below floor | 36.7–79.3% | **98.6–100.0%** |
| engineered, in gate | 4–16% | **0.0–3.0%** |

`mutant_d30` is literally 100.0% and 0.0%. A statistic pinned at its bound has
no dynamic range left: it still says *that* the engineered populations are
outside, and it can no longer say which is further. **Quote the UCE band as
evidence of the gap; rank populations with the HVG+PCA one.** The same caution
the percentile earned in trap 5, in a new place.

**4. The d30 whole-culture contrast flips sign, confidently, between
representations.**

| d30: corrected − mutant | mean | folds negative |
|---|---|---|
| HVG+PCA, all cells | +0.037 ± 0.046 | 2/8 |
| UCE, all cells | **−0.472 ± 0.264** | **8/8** |
| HVG+PCA, on-target only | +0.045 ± 0.066 | 3/8 |
| UCE, on-target only | −0.040 ± 0.058 | 2/4 |

This **supersedes** the earlier note that "d30 is noise in both, so its sign flip
is two noisy estimates of zero." On the *on-target* statistic that holds — both
sit near zero with folds split either way. On the *whole-culture* statistic it
does not: two unrelated representations give confident and opposite answers.

The explanation is in the composition. At d30 the cultures are 83–89% OOD in
UCE; the whole-culture median is then dominated by cells that match nothing, and
where unmatched cells land is exactly what a representation is free to disagree
about. Restricting to on-target cells removes them and the two representations
agree again — on nothing, which is the right answer for d30.

**That is the strongest available argument for the on-target restriction**, and
it arrived by accident: the restriction is not just a composition control, it is
what makes the comparison representation-independent.

### Trap 6 had a hole, now closed

The null-scale guard watches the *denominator* and fires below 0.10. In this run
`null_scale_ratio` was **3.45** — nowhere near it — while the dynamic-range
anchor came back at **1.68 ± 7.19** across folds. Nothing warned.

The direct test is whether the estimate survives its own spread, so
`distance_diagnostics` now carries `unstable = n_spreads_sd > |n_spreads|` and
warns by name. A row flagged `unstable` is not a high number or a low one; it is
not a measurement, and it must not be ranked, compared or quoted. Paired
within-fold differences stay exempt — both populations share a fold's
denominator, so it cancels.

### The control is a vertical line, and the mock-up that said otherwise was wrong

A layout mock-up made before the first real run drew the control's identity vote
from a smooth distribution, so the control appeared as a broad cloud. It is not
one. Measured:

| | at identity vote exactly 1.0 | scattered off the line |
|---|---|---|
| control, HVG+PCA | 91.2% | 350 of 4,000 |
| control, UCE | 94.1% | 236 of 4,000 |
| engineered | 0.1–6.4% | the rest |

The x axis asks what fraction of a cell's 15 nearest primary neighbours carry
the target label. A real primary AT2 cell, scored against a primary lung
reference, has all fifteen. There is nothing for it to be confused with, so the
answer is 15/15 for nine in ten control cells and they stack into one column.

**This is not a property of the representation.** Both spaces give the same
answer to within three points. It is the degenerate-x condition the gate's own
guard warns about: the x axis separates engineered from primary perfectly well
(0.1–6.4% against 91–94%), and it cannot spread the control out, so the gate has
no width there and the figure is reading the y axis alone.

Two drawing fixes follow from it, both in `analysis/09`:

1. **The contour is drawn to x = 1.** The kernel is fitted on logit-clipped
   coordinates and logit(1) is infinite, so the gate stopped a hair short of 1.0
   while the points were plotted at exactly 1.0 — and the figure showed the
   control's dominant column sitting *outside the control's own gate*. The clip
   is undone for display, on x only. Verified numerically first: 99.7% of the
   cells the gate includes already fell inside the drawn region, so the
   percentages were right and only the picture was wrong.
2. **The control floor is drawn as a horizontal line**, labelled. A contour over
   a degenerate axis is a tall thin sliver visible only at its waist, which is
   why the UCE gate reads as two small blobs floating above the data. The flat
   line says the same thing legibly: everything below it is further from the
   primary reference than 95% of real primary cells.

A mock-up is for arguing about layout. It should never be the thing a result is
compared against, and one built on a distribution nobody had measured was a
liability rather than a help.

### The gate is not drawn when it would enclose nothing

A contour is a claim that the control occupies a *region*. When 91–94% of
control cells sit at an identity vote of exactly 1.0, it occupies a line, and a
contour drawn around it adds a shape the data has not got. On UCE it broke into
two disconnected blobs floating above the points — worse than adding nothing,
because a reader looks for the cluster it implies.

`analysis/09` now decides from the data. `--gate auto` (the default) draws the
two-dimensional gate only when the control's identity vote is spread; otherwise
it draws the flat **control floor** and reports the one-dimensional statistic:
*cells at least as close to the primary reference as the 95% of real held-out
primary cells above the floor*. `--gate on` forces it back for a reference where
the target type genuinely competes with a near neighbour.

The headline numbers change with the statistic, because they are different
statistics:

| | % in gate (2-D) | % above control floor (1-D) |
|---|---|---|
| primary (held out) | 95 ± 0 | 95 ± 0 |
| corrected d30 | 10 ± 2 | 34 ± 2 |
| mutant d30 | 10 ± 2 | 44 ± 3 |
| corrected d113 | 4 ± 1 | 15 ± 2 |
| mutant d113 | 16 ± 3 | 28 ± 3 |

**Neither bar chart is an inferential comparison.** Both are marginal: they carry
the fold-to-fold variation that the paired within-fold table removes by sharing
a denominator. The floor statistic separates the d30 arms by 10 points while the
paired test calls d30 noise (+0.045 ± 0.066, 3/8 folds negative) — that gap is
the fold noise, not a finding. Quote the figure for the gap against primary;
quote the paired table for any comparison between engineered arms.

## Measured, 14 Oct 2026: the ladder — PROVISIONAL, pending the depth control

GSE193716, pooled by arm, HVG+PCA, QC'd export. Reference 22 types, 8/8 folds.

| arm | on-target | OOD | n_spreads (all) | above control floor |
|---|---|---|---|---|
| primary (held out) | 95.8% | 1.7% | 0.125 | 95.0 ± 0.5% |
| **primary, fresh** | 96.3% | 2.4% | 0.208 | **98.0 ± 0.2%** |
| **primary, cultured** | 91.7% | 8.2% | 0.647 | **93.2 ± 0.7%** |
| **iAEC2** | 39.7% | 51.2% | 1.582 | **24.4 ± 1.5%** |

Paired within fold, on-target cells only:

| step | difference | folds against |
|---|---|---|
| cultured − fresh — **the cost of being in a dish** | **+0.418 ± 0.190** | 0/8 |
| iAEC2 − cultured — **what is left, about being engineered** | **+0.617 ± 0.204** | 0/8 |
| fresh → iAEC2, total | 1.035 | |

**Roughly 40% of the total gap is the cost of culture and 60% is specific to
being engineered.** That is the number this project existed to produce, and it
is the first time the two have been separated on cells from one batch.

### A second positive control, and it is better than the first

`primary_fresh` scores **above** the held-out HLCA study on every readout — 98.0%
against 95.0% above the floor, 96.3% against 95.8% on-target. Freshly sorted
HTII-280+ AT2 from a lab outside the atlas sit at least as centrally in the AT2
reference as the atlas's own held-out study. That is a stronger positive control
than the held-out study itself, because it is genuinely external, and it says
the pipeline is not simply rewarding atlas membership.

The likely reason it *beats* the control: FACS-purified HTII-280+ cells are a
cleaner AT2 population than atlas AT2 annotated out of whole-lung dissociations.

### The two readouts disagree about the proportion, and both are right

The floor statistic puts culture at 5 points (98 → 93) and engineering at 69
(93 → 24); `n_spreads` puts them at 40/60. **The floor statistic is near its
ceiling for both primary arms**, so it cannot resolve a difference between them
— once a population is almost entirely above the floor, moving closer changes
nothing. Use `n_spreads` for the culture step and the floor fraction for the
engineering step, and do not quote a ratio from the saturated one.

### Why this is provisional

1. **Depth tracks the ladder monotonically** — 27.4k, 45.0k, 47.1k median UMI
   for fresh, cultured, iAEC2 — and fidelity gets worse in exactly that order.
   The argument that rescued GSE160801 (the depth difference flips sign while
   the effect does not) is not available: nothing flips. The entire ladder could
   be a depth ladder. `--embedder rank` is the test and it has not run.
2. **n = 2 donors and n = 1 differentiation.** The ±0.19 is fold-to-fold
   variation in the HLCA draw, *not* donor variability — folds are re-draws of
   one reference, not biological replicates. Whether both donors show the
   culture cost is the `--timepoint-col donor` run, also not done.
3. **QC was arm-dependent** and inflated the depth gap (1.72× filtered against
   1.44× unfiltered). The no-QC export exists and has not been scored.

None of the three is a reason to doubt the direction. All three bear on the
size, and the first could remove it entirely.

### Correction, 14 Oct: the calibration and the composition used different references

On 13 Oct `None` — `ann_level_3`'s unannotated bucket — was added to the exclude
list of `analysis/10` and **not** to `analysis/06`, and neither qsub passed
`--exclude-types` at all. So:

| | reference |
|---|---|
| `analysis/10`, the OOD calibration | 21,594 cells, **22** types |
| `analysis/06`, every composition run | 22,401 cells, **23** types |

Two things said at the time are wrong and are corrected here.

1. **"The finding replicates under the changed reference" is false.** The
   reference `06` used never changed. The 13 Oct re-run of GSE160801 gave
   +0.110 ± 0.021 against the same 23-type reference as before, which says the
   fold draws are stable — a much weaker claim than the one made.
2. **The calibration does not audit the composition as quoted.** The 7.3% floor,
   `Basal` at 11.0%, and the 9–19% attributable bound were measured on a
   reference the composition runs never used. The direction of those findings is
   unaffected; the numbers do not transfer until both are re-run together.

The GSE193716 ladder is **not** invalidated by this. All four of its arms were
scored in one run against one reference, so the comparison between them is
internally consistent. What it loses is the audit: the OOD fractions in it have
not been checked by a calibration on the same reference.

Fixes, so it cannot recur:

- `06`'s `--exclude-types` now defaults to `["Rare", "None"]`, matching `10`.
- Both qsubs pass `--exclude-types ${EXCLUDE_TYPES:-Rare None}`, so the two can
  only diverge deliberately.
- `06` writes `n_ref_cells` and `n_ref_types` into its composition CSV, and
  `10 --composition` **refuses to run** when they disagree with its own
  reference rather than quoting a bound across two different ones.

The general lesson, which the qsub header had already stated and the code did
not enforce: *a parameter that must match between two scripts cannot live as a
default in each of them.* Pass it from one place, and make the output carry
enough to prove it matched.

## Measured, 14 Oct: the ladder on the matched 22-type reference

Re-run with `None` excluded, so the composition and the calibration now share a
reference (21,594 cells, 22 types — the fingerprint columns confirm it).

| | 23-type (first run) | **22-type (matched)** |
|---|---|---|
| anchor on-target / OOD | 95.8% / 1.7% | 95.0% / 1.5% |
| fresh on-target / OOD | 96.3% / 2.4% | 91.4% / 7.1% |
| cultured on-target / OOD | 91.7% / 8.2% | 83.3% / 16.5% |
| iAEC2 on-target / OOD | 39.7% / 51.2% | 34.4% / 64.3% |
| cultured − fresh, on-target | +0.418 ± 0.190, 0/8 | **+0.220 ± 0.139, 1/8 against** |
| iAEC2 − cultured, on-target | +0.617 ± 0.204, 0/8 | **+0.399 ± 0.207, 0/8** |
| culture share of the total | 40% | **36%** |

**The proportion is stable and the magnitudes are not.** Dropping 807
unannotated reference cells moved every arm further out and roughly halved both
steps, while the split between them barely moved. Quote the share; treat a
null-spread magnitude as reference-dependent.

Why the magnitudes move at all, since `n_spreads` is measured against the
target-type-only reference: `HVGPCA` is fitted on the **whole** multi-type
reference, so removing a type changes the genes selected and the components, and
therefore every distance. The reference's composition is an embedding parameter,
not just a labelling choice.

### The saturation problem is gone, and the 1-D ladder is now the better readout

| | share of on-target cells below the control floor |
|---|---|
| primary (held out) | 4.1% |
| primary, fresh | 13.6% |
| primary, cultured | 38.0% |
| iAEC2 | 87.4% |

Monotone, well separated, and nowhere near a bound — unlike the 23-type run
where fresh and cultured sat at 98% and 93% above the floor and could not be
told apart. **This is the figure's headline number now.**

### Correction: "a second positive control, better than the first" is withdrawn

On the 23-type reference `primary_fresh` scored *above* the held-out HLCA study
(98.0% against 95.0% above the floor) and that was reported as a stronger
external positive control. On the matched reference it scores *below* it (83.7%
against 95.0%; 13.6% against 4.1% in the band). The claim was reference-
dependent and does not survive.

What stands: freshly sorted HTII-280+ primary AT2 from a lab outside the atlas
land much closer to the AT2 reference than anything cultured or engineered, and
further from it than a held-out atlas study. The second half of that sentence is
the part that was wrong before.

That is the second claim in two days to flip on a reference change. The standing
rule earns an addition: **before quoting a comparison, check that it survives
the reference choices it was not designed to test.**

### Still provisional

Depth continues to track the arms (27.4k / 45.0k / 47.1k) and the culture step
is now **+0.220 ± 0.139 with 1 of 8 folds against it** — roughly half what it
was and no longer unanimous. `--embedder rank` has still not run, and it is now
plausible that it removes the culture step entirely.

## Trap 10: RankPCA is not a depth control, and was about to be used as one

`RankPCA` was built on the premise that a cell's rank *order* of genes barely
moves when the library is sequenced deeper, so a difference surviving rank
encoding would not be a depth difference. The premise was never tested. It is
wrong, and in the wrong direction.

Test: take one simulated population, split it in two, thin one half to 40% of
its counts. Same biology, 2.5× difference in depth, true gap exactly **zero**.

| encoder | reported gap | truth |
|---|---|---|
| HVGPCA | +2.01 spreads | 0 |
| **RankPCA** | **+3.65 spreads** | 0 |
| RankPCA, ties averaged | +3.11 spreads | 0 |

**The "depth control" is more depth-sensitive than the thing it was controlling.**

Why: depth does not merely reorder the detected genes, it changes *which genes
are detected at all* — 1,268 against 1,106 in that test. A gene that drops out
swings from a nonzero rank score to exactly 0, a larger perturbation than its
log-CP10K going from small to zero. Tie handling is a real but secondary issue
(a shallow cell has 19.7% of its detected genes at a count of exactly 1 against
10.5% for a deep one, and `argsort` orders those arbitrarily by gene index);
fixing it recovers 0.45 spreads of the 3.65 and does not rescue the method.

### What the control actually is

Binomially thin every population **and the reference** to one median library
size. Thinning is the generative model for sequencing less deeply, so it removes
the difference instead of hoping a representation ignores it.

| | as sequenced | thinned to a common depth |
|---|---|---|
| HVGPCA | +2.01 | **+0.10** |
| RankPCA | +3.65 | **+0.18** |

The reference is thinned too. Matching the query populations to each other but
not to the reference only moves the confound: every query would then share a
depth gap against the reference.

`analysis/06 --downsample auto|<UMI>` does this, and the choice is recorded in
the composition CSV and the report header alongside the embedder.

### What this does to the GSE193716 rank run

It validates nothing. The rank run agreed with HVG+PCA to four significant
figures on the paired differences — which read as reassuring and was not: two
instruments with the same bias, one of them worse, agreeing about a
depth-contaminated ladder. **The ladder is still unvalidated against depth**,
and the run that tests it is `--downsample auto`, not `--embedder rank`.

`RankPCA` stays in the library as an alternative representation. Its docstring
claimed depth invariance; that claim is removed. Nothing in this repository may
cite it as a depth control.

## Measured, 14 Oct: the ladder survives the depth control, and grows

`--downsample auto` thinned every population **and the reference** to a common
**4,308 UMI** — set by the reference, which is far shallower than any engineered
arm (fresh 27.4k, cultured 45.0k, iAEC2 47.1k).

| paired, on-target | as sequenced | **depth-matched** |
|---|---|---|
| cultured − fresh | +0.220 ± 0.139, 1/8 against | **+0.282 ± 0.145, 0/8** |
| iAEC2 − cultured | +0.399 ± 0.207, 0/8 | **+0.694 ± 0.231, 0/8** (7 folds) |
| culture's share | 36% | **29%** |

**Both steps got larger and both became unanimous across folds.** The depth
confound was *masking* part of the ladder, not creating it — the opposite of the
failure mode the control was run to catch. The result is stronger than the
version reported without it.

### The finding underneath: the reference is shallower than everything scored against it

Every arm moved *closer* to the reference once depths were matched:

| | as sequenced → depth-matched |
|---|---|
| fresh, on-target | 91.4% → **96.4%** |
| cultured, on-target | 83.3% → **94.2%** |
| iAEC2, on-target | 34.4% → **48.6%** |
| iAEC2, OOD | 64.3% → **38.8%** |

A query sequenced deeper than the reference is pushed away from it for that
reason alone, and every engineered dataset in this project is 6–11× deeper than
the HLCA multi-type reference. **So every absolute fidelity number here, back to
GSE160801, is inflated by a query-versus-reference depth mismatch.** Differences
between arms largely survive it — they share the mismatch — which is why the
paired design kept working. Absolute numbers do not.

### Two things to be careful about

**The target is set by the reference, not by the arms.** 4,308 UMI is a 6–11×
reduction for the engineered data, and the multi-type reference's median is
dragged down by immune cells carrying 100 cells per study each, while the AT2
cells that the distance is actually measured against are deeper. The run answers
"do these differences exist at 4.3k UMI", which is conservative but is not the
same question as "at the depths actually sequenced".

The intermediate control is `--downsample 20000`: it matches the three arms to
each other and leaves the reference alone, testing the ladder among the arms
without paying for the reference's shallowness. Worth running before the numbers
are quoted, because a result that only appears under extreme thinning would be
its own artefact.

**The floor statistic has saturated again.** Depth-matched, the primary arms sit
at 98.4% and 97.8% above the control floor against the control's 94.9%, and the
share of on-target cells below the floor is 0.2% and 1.1% against 2.5%. It
cannot resolve the culture step at all now. Only `iAEC2` stands out, at 28.0%.
Use `n_spreads` for both steps here and quote the floor fraction only for the
engineered arm.

## The ladder, across three depth treatments: confirmed

| paired, on-target | as sequenced | thinned to 20,000 | thinned to 4,308 (auto) |
|---|---|---|---|
| **cultured − fresh** | +0.220 ± 0.139, **1/8 against** | **+0.399 ± 0.196, 0/8** | **+0.282 ± 0.145, 0/8** |
| **iAEC2 − cultured** | +0.399 ± 0.207, 0/8 | +0.627 ± 0.212, 0/8 (7 folds) | +0.694 ± 0.231, 0/8 (7 folds) |
| culture's share | 36% | 39% | 29% |

Both steps are positive in all three, and **unanimous across folds in both
depth-controlled runs**. The 20,000 run matches the three arms to each other and
leaves the reference alone; the 4,308 run matches everything including the
reference. The two controls bracket the question from opposite directions and
agree.

**Do not read the ordering between the three columns.** The culture estimates —
0.220, 0.399, 0.282 — span less than one fold-level SD of each other, so their
ranking is noise. What the three columns establish is that the step is positive
and fold-unanimous wherever depth is controlled, not that any one treatment
gives the right number.

**The defensible statement:** *the cost of culture is +0.2 to +0.4 null-spreads
and accounts for roughly a third of the total gap between freshly sorted primary
AT2 and iAEC2; the remaining two thirds is specific to being engineered.* Both
steps survive matching depth between the arms and matching it to the reference
as well.

### The floor statistic is saturated for the primary arms at every depth

| share of on-target cells below the control floor | as seq. | 20,000 | 4,308 |
|---|---|---|---|
| primary (held out) | 4.2% | 3.3% | 2.5% |
| primary, fresh | 13.6% | 0.7% | 0.2% |
| primary, cultured | 37.6% | 3.2% | 1.1% |
| iAEC2 | 87.4% | 42.9% | 28.0% |

Once depth is controlled, cultured primary cells are indistinguishable from the
control on this statistic (3.2% against 3.3%) while `n_spreads` still resolves
the step. The 37.6% in the as-sequenced column was mostly depth. **Quote the
floor fraction only for the engineered arm; use `n_spreads` for the culture
step.** This also revises the earlier reading of that column, which treated it
as the better readout — it is, only when the populations are not depth-matched
into its ceiling.

### What remains

`n = 2` donors, `n = 1` differentiation. Every ± above is fold-to-fold variation
in the HLCA draw, not donor variation. Whether both PL1 and PL2 carry the
culture cost is the `--timepoint-col donor` run, and it is the last open
question on this dataset.

## The culture cost is present in both donors (14 Oct, depth-matched to 20,000)

| contrast | mean ± fold SD | folds against |
|---|---|---|
| **PL1**: cultured − fresh | **+0.219 ± 0.097** | **0/8** |
| **PL2**: cultured − fresh | **+0.406 ± 0.261** | **0/8** |

Both donors carry it, neither is near zero, and both are fold-unanimous. The
pooled estimate was not one donor's effect averaged with another's absence.

Two donors cannot give a confidence interval and this is not one. What they can
answer is whether the effect is present in both or carried by one, and with n = 2
that is the difference between a result worth writing up and a result with a
caveat attached. It is present in both.

### Culture converges the two donors

| arm | PL1 | PL2 | spread |
|---|---|---|---|
| fresh | 0.218 | 0.056 | **0.162** |
| cultured | 0.436 | 0.461 | **0.025** |

The donor difference lives entirely in the *fresh* baseline. After 21 days in
CK+DCI with MRC5 feeders the two donors land in the same place, and the
difference in their culture steps (+0.219 against +0.406) is a difference in
where they started, not where they ended.

Offered as an observation, not a claim: n = 2, and two points converging is the
sort of thing two points do. But a noise process does not usually reduce a
spread sixfold in one direction, and "culture imposes a common state" is a
testable statement that a third donor would settle.

### GSE193716 is finished

| step | estimate | basis |
|---|---|---|
| cost of being in a dish | **+0.2 to +0.4 null-spreads** | 3 depth treatments, 2 donors, 0/8 folds against throughout |
| cost of being engineered, beyond culture | **+0.6 to +0.7** | 3 depth treatments, 0/8 (7–8 folds) |
| culture's share of the total | **~30–40%** | |

Standing limits, unchanged: the iAEC2 arm is three culture conditions of **one**
SPC2-ST-B2 differentiation, so `n = 1` line for anything about engineered cells;
the culture arm is `n = 2` donors; one shared batch makes the differences
estimable and no single arm's absolute gap estimable.

## GSE160801 depth-controlled (14 Oct): the finding holds, the band statistic does not

Matched pair, both on the current 22-type reference, one variable between them.
`--downsample auto` landed on **4,144 UMI**, again set by the reference.

### The central finding survives cleanly

| paired, on-target | as sequenced | depth-matched |
|---|---|---|
| **d113: corrected − mutant** | +0.118 ± 0.035, 0/7 against | **+0.101 ± 0.022, 0/8 against** |
| d30 | +0.034 ± 0.048, 2/8 against | **+0.005 ± 0.052, 3/8** |

The d113 contrast is unchanged within noise and fold-unanimous in both. It is now
controlled for depth, for representation (UCE), and for composition (on-target
restriction). d30 goes to essentially exactly zero when depth is matched, which
settles it: **d30 is nothing**, and the earlier +0.034 was depth.

### The OOD headline survives with a modest revision

| | as sequenced | depth-matched |
|---|---|---|
| anchor | 1.9% | 2.7% |
| mutant d30 | 33.0% | **29.8%** |
| corrected d30 | 40.2% | **34.5%** |
| corrected d113 | 38.0% | **30.7%** |
| mutant d113 | 30.0% | **26.0%** |

"A quarter to a third of engineered cells match nothing" becomes **26–35%** —
still the right sentence. Much smaller a shift than GSE193716's 64% → 39%, and
the reason is depth: GSE160801's arms are 13.5–24.4k UMI against GSE193716's
27–47k, so there was less inflation to remove.

### The band statistic was badly inflated — third revision, and it is a correction

Share of on-target cells sitting below the control floor, `corrected_d113`:

| | value |
|---|---|
| 23-type reference, as sequenced (first reported) | **79.3%** |
| 22-type reference, as sequenced | 43.8% |
| 22-type reference, depth-matched | **14.9%** |

Against a control of 2.2%. The direction holds — about **sevenfold** the control
— and the magnitude first quoted was five times too large. "Between a quarter
and a half of every engineered population lives there" is wrong; depth-matched
it is **5–15% of on-target cells**, or 3–10% of all cells against the control's
2.1%.

The statistic is real and it is far more sensitive to reference choice and depth
than the readouts around it. **Quote it only from a depth-matched run, and
always beside its control.**

### An inconsistency between the two iPSC-AT2 datasets, unexplained

Both depth-matched to ~4.1–4.3k UMI, same pipeline, same reference, nominally
the same cell type:

| | cells above the control floor |
|---|---|
| GSE193716 iAEC2 (d7 post-passage) | **5.2%** |
| GSE160801 iAT2 (d30 / d113) | **67–78%** |

A fourteenfold difference in the same statistic. Candidate explanations: genuine
protocol and line differences; the much older cultures here (d30/d113 against d7
post-passage); different shared gene spaces (19,892 against 17,649); or the
heavier thinning GSE193716 needed (11× against 3–6×). **No number from one
dataset should be quoted beside a number from the other until this is explained.**
It is the obvious next question and it is cheap: score both exports against one
harmonised gene set in a single run.

## Trap 11: `harmonise` makes the reference depend on which dataset is being scored

Same lab, same differentiation protocol, same pipeline, same reference, matched
depth — and two iPSC-AT2 datasets came back fourteenfold apart (5.2% against
67–78% above the control floor). Protocol is eliminated, so the pipeline has to
be eliminated next, and there is a specific mechanism to eliminate.

`harmonise` restricts the HLCA reference to the genes shared with **whichever
engineered dataset is being scored**: 19,892 for GSE193716, 17,649 for
GSE160801. A different gene set means different highly-variable genes, different
principal components, a different null and a different control floor.

**The two runs never shared a scale.** Nothing in either output said so, and
both reported a statistic that looks absolute and is not.

This is already visible elsewhere in this file and was not followed through:
dropping 807 `None` cells from the reference halved every `n_spreads` magnitude
while leaving the proportions intact, which is the same mechanism at a much
smaller dose. A 2,243-gene difference is a far larger perturbation than 807
cells.

### The rule this earns

**A fidelity score is not comparable across datasets unless they were scored
together.** Within a run — between arms, between populations, against the
held-out control — everything shares the reference, the embedding, the null and
the floor, and the comparisons are sound. Across runs they do not, and the
absolute numbers must not be set side by side.

That belongs in the reporting standard, which is the project's stated
deliverable. It is a rule about how to report a score, found by the score
failing, and it is worth more than any single dataset's number.

### The run that settles it

`scripts/merge_exports.py` intersects several engineered exports onto one gene
set *before* anything touches the reference, so a single `analysis/06` run gives
one reference, one embedding, one null and one floor for all of them. Whatever
difference survives is about the cells.

- **If the gap collapses** → it was the method, and the rule above is the
  finding.
- **If it survives** → it is about the cells, and culture age is the candidate:
  GSE193716's iAEC2 are day 7 after passage of a long-established culture,
  GSE160801's are day 30 and day 113 of differentiation. That is the maturity
  axis (ROADMAP 2) arriving by a different route.

Either way the next step is the same run, and either answer is worth more than
the number it replaces.

## Trap 12: a score depended on which other populations shared the run (15 Oct)

Trap 11 said a score is not comparable across runs because `harmonise` rebuilds
the reference around whichever dataset is being scored. The merged export fixed
the gene set — and two runs over **the same cells, the same reference and the
same gene set** still disagreed.

| `GSE160801_corrected_d113`, 2,853 cells | 7 populations in the run | 5 populations |
|---|---|---|
| band (on-target below the control floor) | **21.5%** | **0.5%** |
| above the control floor | 69.1% | 78.4% |
| called on-target | 64.4% | 54.9% |
| `null_scale_ratio` | 0.4354 | 0.3925 |

A re-run of the first configuration, byte-identical, reproduced itself to within
one point on every statistic (band 21.49 → 20.83, `null_scale_ratio` 0.4354 →
0.4343). So this was not noise. It was deterministic, and the only thing that
had changed was the company the population kept.

### Two bugs, and the second was the serious one

`downsample_to_common_depth` created **one** `default_rng` and consumed it in
dict order, so a matrix's thinning depended on how many matrices preceded it.
That was the one predicted from the outputs.

`composition_diagnostics` was worse: a **single** rng served both the fold study
pairs and every population subsample. The number of entries in `line_data`
therefore decided how much of the stream each fold had eaten, so fold *f+1* drew
a **different pair of held-out studies** — a different null, a different spread,
a different control floor. `null_scale_ratio` moving 0.4354 → 0.3925 while two
identical runs held 0.4354 → 0.4343 is the tell, and it is why the floor moved
nine points rather than one.

### The rule

**Seed by name, never by position.** `io.stable_seed` derives a seed from a
population or matrix name with blake2b — *not* `hash()`, which is salted per
process and would stop a run reproducing itself tomorrow. Fold *f*'s study pair
is a function of `(random_state, f)` alone. Each subsample draws from
`(random_state, fold, key)`.

Regression tests: `tests/test_io.py` (a matrix thinned second in one call and
third in another must come out identical) and
`test_a_score_does_not_depend_on_which_other_populations_are_scored`.

### After the fix

Same two configurations, `results/fix_a` (7 populations, dataset-prefixed names)
and `results/fix_b` (4 populations + the pooled GSE193716 blob, bare names):

| `corrected_d113` | fix_a | fix_b | Δ | Δ before the fix |
|---|---|---|---|---|
| above the control floor | 72.836% | 72.871% | **0.035** | 9.3 |
| band | 23.35% | 22.19% | 1.16 | 21.0 |
| called on-target | 66.95% | 66.35% | 0.60 | 9.5 |
| `n_spreads_on_target` | 0.951 | 0.949 | 0.002 | — |
| `null_scale_ratio` | 0.438 | 0.439 | **0.001** | 0.043 |

The null is now the same null. Held-out primary lands at `n_spreads` −0.002 and
−0.000, a better zero than before the fix.

### Why the residual is not zero, and why that is correct

The seed is the population **name**, and the two runs name the same cells
differently (`GSE160801_corrected_d113_all` against `corrected_d113`). Different
name → different thinning realization → ~1 point. That is the irreducible noise
of simulating a shallower library, and it matches the ~1 point seen between two
byte-identical pre-fix runs. It is not the pathology.

Two consequences:

- **Do not rename a population between runs you intend to compare.** The name is
  part of the seed.
- **~1–2 points is the run-to-run uncertainty on the band and floor statistics**,
  and about 0.01 `n_spreads` against a fold SD near 0.35. Quote them no finer.

A stronger version would seed from a digest of the matrix contents rather than
its name, making renames inert. Cheap, not yet done.

### What this costs retrospectively

`n_spreads` was largely robust throughout (0.976 against 1.025 across the two
pre-fix configurations). The gate, floor and band statistics were not.

**Every band and floor number produced before commit `1e3e5f4` is conditional on
that run's population set and must not be quoted.** That includes the
fourteenfold cross-dataset gap that motivated the merged run: it was measured on
the broken machinery, and part of it was this.

## Measured, 15 Oct: call stability — a readout with no gate, no floor, no control

`frac_ood` is a mean over folds. A cell unmatched in five folds of eight and
on-target in three contributes 0.625, and the population number cannot tell that
apart from five cells always unmatched and three never. Asking instead how often
a cell receives the **same** call across folds (agreement in ≥ 75% of 8):

| population | % stable | folds scored |
|---|---|---|
| GSE193716 primary_fresh | **99.1** | 8 |
| GSE193716 primary_cultured | **97.9** | 8 |
| GSE160801 mutant d30 | 79.4 | 8 |
| GSE160801 corrected d30 | 75.3 | 8 |
| GSE160801 mutant d113 | 74.6 | 8 |
| GSE160801 corrected d113 | 64.0 | 8 |
| GSE193716 iAEC2 | **53.9** | 8 |

Primary and engineered separate with **no overlap**, and the engineered ordering
is the `n_spreads` ordering. What it measures is whether a cell's identity
survives changing which labs the reference is built from — the project's thesis
stated as a per-cell property.

It needs **no gate, no control floor and no control population**, so none of
trap 12's machinery can reach it. That makes it the most robust composition-side
statistic in the repo, and the one to lead with while the band is under
suspicion.

**The held-out primary control is not comparable and must be excluded.** It is
scored only in the folds where its own study is held out — 1 to 3 of 8 here —
and a cell scored once is stable by construction (it reads 99.5%, which means
nothing). `analysis/11` drops any population not scored in every fold and says
so. The comparison rests on `primary_fresh` and `primary_cultured`, which are
query populations scored in all 8.

## Measured, 15 Oct: what the unmatched iAEC2 cells are

At ≥ 75% fold agreement, GSE193716 iAEC2 (4,640 cells) is

| group | n | % | identity vote | null percentile |
|---|---|---|---|---|
| stably on-target | 1,581 | 34.1 | 0.93 | 0.083 |
| stably off-target | 438 | 9.4 | 0.12 | 0.047 |
| stably unmatched | 483 | 10.4 | 0.43 | 0.007 |
| no stable call | 2,138 | 46.1 | 0.63 | 0.024 |

So "31.5% OOD" is 10.4% consistently unmatched plus a large boundary mass. Note
also that even the **confidently on-target** iAEC2 cells sit at the 8th
percentile of the null, against the control's 55th — being called the right type
and being close to a real one are separate facts.

### The boring explanation is dead

| group | median UMI | median genes detected |
|---|---|---|
| on-target | 45,206 | 5,655 |
| off-target | 43,280 | 5,996 |
| unmatched | 44,753 | **6,272** |
| no stable call | 47,529 | 6,100 |

No depth difference, and the unmatched cells detect *more* genes. Not dying, not
empty droplets. (`percent.mito` arrives all-NaN through `merge_exports.py` —
worth fixing, but UMI and gene counts already settle it.)

### They are proliferative NKX2-1+ / SOX9+ distal-progenitor-like lung epithelium

Not off-target endoderm: hepatic, intestinal and neuronal panels are flat to
negative, and **NKX2-1 is retained in 95%** of them (97% on-target).

| gene | log2FC | % expressing, unmatched → on-target |
|---|---|---|
| SFTPC | **−4.22** | 86 → 99 |
| SFTPB | −2.57 | 83 → 99 |
| SFTPA1 | −1.42 | 24 → 66 |
| NAPSA | −0.83 | 56 → 91 |
| LAMP3 | −0.52 | 35 → 79 |
| NKX2-1 | −0.20 | 95 → 97 |
| **SOX9** | **+0.36** | **13 → 52** |
| MKI67 | +0.62 | 44 → 74 |
| TOP2A | +0.73 | 63 → 80 |
| CCNB1 | +0.81 | 68 → 86 |

Panels: proliferation 0.77 against 0.31, AT2 0.48 against 1.51. Top up-genes are
the cycle and cytoskeletal set (TUBA1A/1B/1C, TUBB, STMN1, CENPF, H2AFZ, HMGB2,
UBE2C) with VIM, FN1, SOX4, AREG.

### Why this reframes the readout

HLCA core is an **adult healthy** atlas. It contains no fetal distal tip
progenitor. An NKX2-1+/SOX9+ cycling cell has no counterpart there *by
construction*, so it scores "matches nothing" whether or not anything is wrong
with it.

**`frac_ood` conflates `aberrant` with `absent from the reference`.** That
distinction belongs in the reporting standard. It also reframes the merged
result: iAEC2's unmatched fraction is not a junk fraction, it is a population
with a large proliferative progenitor component being scored against an atlas
with nowhere to put it.

### The off-target cells are a different phenomenon

Top up-genes: **NOTUM +0.98, NKD1 +1.28, SP5 +0.91** — canonical WNT/β-catenin
targets — with VIM +1.71, KRT8, KRT19, DSP, IGFBP5, TGFB2. EMT panel 0.48
against 0.07. iAEC2 maintenance runs on CHIR99021, so a WNT-target-high
subpopulation has an obvious experiment attached. **Hypothesis, not a finding.**

The unstable cells carry the same genes at roughly half the magnitude in both
directions: a continuum, not a fourth state.

### The statistics are not inferential

8,150 of 11,449 genes return FDR < 0.05 — 71% of the tested transcriptome. That
is trap 1 at gene level: 483 against 1,581 cells from **one differentiation of
one line**. Read effect sizes and ranking; the p-values mean nothing. Anything
taken from here into a manuscript needs a sample-level framing.

## Measured, 15 Oct: the universal-signature test — and a correction above

The section above closed with "**`frac_ood` conflates aberrant with absent from
the reference**", and offered as mechanism that HLCA core holds no proliferating
alveolar cell, so a cycling engineered cell has no counterpart by construction.
Then `analysis/11` run on `GSE160801_corrected_d113_all` replicated the
proliferation half and **not** the SOX9 half, and `analysis/12` — panel scores
per population, depth-matched to a common 13,086 UMI — falsified the mechanism
as stated. Both corrections are recorded here rather than by editing above.

| population | %MKI67+ | prolif | glycolysis | EMT | AT2 | stress | frac_ood |
|---|---|---|---|---|---|---|---|
| primary_fresh | **0.26** | 0.03 | 0.70 | 0.13 | 3.88 | **1.01** | 0.019 |
| primary_cultured | **16.07** | 0.22 | 0.69 | 0.03 | 3.20 | 0.70 | 0.027 |
| mutant d30 | 19.28 | 0.25 | 1.51 | 0.68 | 0.95 | 0.70 | 0.159 |
| mutant d113 | 20.55 | 0.28 | 1.41 | 0.64 | 1.85 | 0.66 | 0.162 |
| corrected d30 | 27.30 | 0.33 | 1.44 | 0.61 | 1.13 | 0.68 | 0.223 |
| corrected d113 | 34.07 | 0.46 | 1.43 | 0.39 | 1.34 | 0.56 | 0.180 |
| iAEC2 | **43.99** | 0.59 | 1.02 | 0.33 | 1.11 | 0.55 | 0.315 |

### Correction 1: cycling is mostly the dish, not the engineering

Fresh primary **0.26%** MKI67+ against cultured primary **16.07%** — a 62-fold
rise from putting *the same two donors' cells* in a dish for 21 days. Engineering
adds more (16 → 19–44%) but culture takes the big step. Proliferation is a
**culture** program with an engineered increment, not a signature of being
engineered, and it mirrors the fidelity ladder's own split (+0.19 culture,
+0.70 engineering).

**This reproduces a published result and should be cited as one.** Alysandratos
et al. (*JCI Insight* 2023), the paper GSE193716 comes from, reports "66.5% of
iAEC2s and 18% of cultured 1° AEC2s expressed transcripts associated with active
cell cycling" against 0.1% of preculture cells, and "a continuum of progressively
more proliferative states" inversely associated with maturation. The counts here
(0.26%, 16.07%, 43.99% MKI67+) are the same observation by a single marker. What
this repository adds is Correction 2 below, and the split of the fidelity gap on
a calibrated scale.

### Correction 2: cycling cannot be the cause of "no match"

`frac_ood` against %MKI67+ across the seven populations gives Spearman **+0.96**,
which looks decisive and is not. Two rows kill it:

    cultured primary   16.07% cycling  ->   2.7% no match
    mutant d30         19.28% cycling  ->  15.9% no match

The same cycling rate, six times the OOD. The correlation is carried entirely by
primary cells being both the least cycling and the least unmatched; there is no
dose-response across that boundary. **A cycling cell that keeps its type-defining
program still matches** — cultured primary is 16% MKI67+, AT2 panel 3.20, and
97% on-target.

So the claim above is **too strong and is withdrawn**. Cycling coincides with no
match only when the identity program is *also* damped. The AT2 level is the
dominant term (3.88 / 3.20 primary against 0.95–1.85 engineered); cycling
modulates within the engineered arms.

### What does separate primary from engineered with no overlap

- **AT2 program** 3.88 / 3.20 vs 0.95–1.85 — the dominant term.
- **glycolysis / hypoxia** 0.70 / 0.69 vs 1.02–1.51 — and **cultured primary is
  identical to fresh**, so unlike proliferation this is not a dish effect. On
  this data it is the cleanest candidate for a genuine engineered program.
- **EMT / mesenchymal** 0.13 / 0.03 vs 0.33–0.68, cultured *below* fresh.

Proliferation separates by a hair (0.22 against 0.25) and culture does the work.

### Two things that were not expected

**Stress runs backwards.** Fresh primary carries the highest ISR score in the
table (1.01); every engineered arm sits at 0.55–0.70. Vértesy 2022's
brain-organoid stress program does **not** appear as an engineered signature
here — the most ISR-stressed population is freshly dissociated tissue, which is
a dissociation artifact. A published expectation that does not transfer to this
system, and worth saying so.

**The confound this data cannot resolve.** Cultured primary is 2-D on MRC5
feeders; iAEC2 are 3-D alveolospheres. "Engineered" is confounded with "3-D",
and hypoxic cores in 3-D culture are exactly what would raise a glycolysis
score. Call it a **culture-format** signature until something separates them.

### The durable methodological point

**Being engineered cannot be distinguished from being in a dish without a
cultured-primary arm**, and almost no study has one. GSE193716 does — primary
cells before culture and the cultured P0 progeny of the same two donors — which
is the only reason any of the above is answerable. That is a requirement for the
reporting standard, not a nicety.

Seven populations, nested within two studies and shared batches. No p-values are
reported on purpose.

## Measured, 11 Dec 2026: the company matrix, and a headline withdrawn

**The claim.** From 14 October this document, the README, `REPORTING.md`
question 5 and the abstract submitted on 1 December all said: two same-lab
iPSC-AT2 datasets scored separately sat at 5.2% and 67-78% above the control
floor; scored together on one gene set, 47.2% and 70.5-79.8%; so about two
thirds of the gap was measurement, and a fidelity score is not comparable across
datasets unless they were scored together.

**What was wrong with it.** The two sides were measured on different pipeline
versions. The "together" side was post-`1e3e5f4`. The "separately" side was
pre-fix, and the trap-12 section above had already said so in as many words
("measured on the broken machinery, and part of it was this"). The caveat was
recorded here and never travelled to the three other places the number was
quoted. Nobody re-ran the separate scores.

**The measurement.** `scripts/run_company_matrix.sh`: GSE193716 (A), GSE160801
(B) and a third same-lab dataset, GSE272862 (C), scored alone, in every pair and
all together, one pipeline version, one seed, 4,100 UMI/cell. Cells above the
control floor:

| population | alone | in pairs | all three |
|---|---|---|---|
| A iAEC2 | 56.7 | 51.8 (AB), 56.7 (AC) | 51.8 |
| B mutant d30 | 79.1 | 80.3, 80.3 | 80.3 |
| B mutant d113 | 77.6 | 78.4, 79.2 | 78.4 |
| B corrected d113 | 74.4 | 77.9, 75.0 | 77.9 |
| B corrected d30 | 68.2 | 68.7, 70.8 | 68.7 |
| C mutant d194 | 33.4 | 33.1, 30.0 | 33.6 |
| C corrected d194 | 26.0 | 28.7, 24.1 | 25.7 |
| A primary fresh | 98.0 | 98.2, 98.0 | 98.2 |
| A primary cultured | 97.9 | 97.5, 97.9 | 97.5 |

**iAEC2 scored alone is 56.7%, not 5.2%.** The fourteenfold gap was the seeding
bug. Scoring together moves iAEC2 *down* five points and the GSE160801
populations up by one to four, so it widens the gap rather than closing it.

**Three things the matrix does show.**

1. *Company alone has no effect.* AC shares A's gene set (19,892) and ABC shares
   AB's (17,597). In both, every score for every population is identical to the
   last digit. The trap-12 fix does what it says, on real data.
2. *The floor statistic jitters by about five points for engineered cells, and
   the jitter does not scale with what changed.* A 15-gene difference in the
   shared set (B against BC) moves one population by 2.6 points; a 2,295-gene
   difference (A against AB) moves iAEC2 by 4.9; and re-thinning the three-way
   run to 4,140 instead of 4,100 UMI, with nothing else changed, moves one
   population by 4.6. Primary arms move by under half a point throughout.
   Call stability and on-target fraction jitter similarly, by up to 7.5 and 6.8
   points for one population.
3. *Distance does not.* `n_spreads_on_target` moves by at most 0.062 between any
   two contexts, against a fold-to-fold SD of 0.34-0.45.

**What trap 11 is now.** The mechanism stands: `harmonise` gives separately
scored datasets different gene sets, components, null and floor. Its measured
size, on a pinned pipeline at matched depth, is the statistic's own jitter. It
is a reason to state a tolerance, not a reason to call separate scores
incomparable.

**What is left of the result, and it is not nothing.** Three datasets from one
lab and one protocol, scored together on one scale, span 26% to 80% above the
floor. That spread survives every context. It tracks culture age loosely (day 7
after passage, day 30, day 113, day 194) and is confounded with line and study
throughout. It is the between-study variation of engineered cells, measured on
one scale for the first time in this project, and it is larger than any
engineering-versus-primary contrast this repository has reported an interval
for.

**The seeded re-run of the canonical design** was made the same week:
`merged_seed_a` and `merged_seed_b` are byte-identical, and differ from
`merged_fix_a` by at most 0.005 in any column.

**The lesson is trap 19 applied to ourselves, and one new habit.** A before/after
comparison across a bug fix is not a measurement of anything but the bug. And a
caveat written in one file is not a caveat: when a number is withdrawn, grep for
every place it is quoted, in the same commit.
