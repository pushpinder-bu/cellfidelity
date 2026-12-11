# A reporting standard for engineered-cell fidelity scores

**Written for the reader, not the author.** Twelve questions to ask of any paper
that reports how closely an iPSC-derived or organoid population resembles its
primary counterpart. Each one has a stated threshold, and each one is here
because getting it wrong cost *this* project a result — the trap number points
at the evidence in `DESIGN.md`.

Scope is deliberately narrow. [MIOR](https://doi.org/10.26599/CO.2025.9410020)
(*Cell Organoid*, 2025) already covers provenance, characterisation, QC, culture
and data deposition for organoid research, and its journal requires it from
2026. **MIOR tells you what the cells were. This tells you whether the number
attached to them means anything.** The two are complements.

Two of the twelve are not new. The [ISSCR standards](https://doi.org/10.1016/j.stemcr.2023.08.003)
(2023, recommendation 5.4.2) already require that "the experimental unit should
be defined (what is n?)" and state that for a comparison between lines n is the
number of lines. Questions 1 and 2 apply that to a fidelity score and attach
thresholds. The ISSCR text also says a model should be "benchmarked to native
tissue" and stops there; questions 3 to 12 are about what that benchmark has to
report before its number can be read.

`analysis/19_report_card.py` grades a scoring run against these twelve
automatically where it can, and marks the rest NOT REPORTED — which is what a
reader faces.

---

## The twelve questions

### 1. What is the unit of inference?

**Ask:** was the statistical test run over cells, or over independent
differentiations?

**Threshold.** Cells as replicates → **FAIL**, whatever the p-value.
Lines/differentiations as replicates → pass.

**Why.** On simulated data with *no* biological gap, the cell-level test returns
p = 3.7 × 10⁻²⁶³ and the line-level test p = 0.60. The cell-level test is not
wrong about its own question — "is this dish different from primary tissue",
to which the answer is always yes — it is reported as the answer to a different
one. (Trap 1. It recurs at gene level in differential expression: 8,150 of
11,449 genes at FDR < 0.05 from a single differentiation.)

### 2. How many independent lines or differentiations?

**Threshold.** n = 1 → **FAIL** for any population-level claim; the paper may
report descriptively, with the confound named. 2–4 → **CAUTION**. ≥ 5 → pass.

**Why.** Measured on the Human Lung Cell Atlas, 25 repetitions per point: five
independent lines detect a shift of **0.28–0.33 null-spreads**, twenty detect
0.15–0.20. Below five lines, the design cannot resolve anything smaller than a
third of the full scale however many cells were sequenced.

**In a crossed line × lineage design, count independent differentiations per
line × lineage as well.** With one, a line that fails a single lineage cannot be
told from noise. On the one public crossed dataset the line × protocol
interaction in lineage purity is about five times the experiment-to-experiment
noise (`analysis/21_crossed_composition.py`), so this is not a formality.

### 3. Is the reference named and sized?

**Ask:** which atlas, which release, how many cells and cell types, healthy-only
or not, core or projected extension, and how many cells of the *target* type per
contributing study.

**Threshold.** Any of these missing → **FAIL**. The score is not interpretable
without them.

**Why.** The calibrated percentile is not scale-free in reference density: the
same gap-free lines score **+0.51** at 30 target cells per study, +0.39 at 100,
and **−0.17** at 200. Large enough to invent or erase a gap, and invisible from
inside a single analysis. A projected extension is worse than useless here — it
has had cross-study variation removed by construction, and cross-study variation
is what the null is made of. (Traps 3 and 4.)

### 4. How many studies supply the null?

**Threshold.** < 3 → **FAIL** (the null has no spread to speak of).
3–6 → **CAUTION**. ≥ 7 → pass.

**Why.** Below three studies the "null" reduces to asking which of two batch
draws landed further out. Above about seven, more studies buy nothing — between-
study heterogeneity is a property of the field, not something averaging removes.
Measured on ciliated cells: the detectable shift is flat from 7 to 11 studies
and `study_null_sd` is 0.28 at every study count, unchanged when the null-pair
cap is lifted from 40 to 200.

### 5. If two or more datasets are compared, were they scored on one scale?

**Threshold.** One run, one gene set, one reference, one null, one floor → pass.
Scored separately, but against the same reference, at the same depth, on the
same pinned pipeline, **with the tolerance of the statistic stated** →
**CAUTION**. Scored separately with any of those differing or unstated →
**FAIL**. The shared gene set and the fraction of counts retained from each
dataset must be stated either way.

**Why, and a correction.** This standard used to say that separate scoring
fails outright, on the strength of two same-lab datasets that "disagreed
fourteenfold" when scored apart. **That number was produced by a seeding bug in
our own pipeline (trap 12) and is withdrawn.** Re-measured on the fixed pipeline
across three datasets in every combination (`results/company/`):

- the same populations scored alone and scored together differ by at most
  **4.9 points** on the fraction of cells above the control floor, and by at
  most 0.06 null-spreads on distance;
- a 40-UMI change in thinning depth, with nothing else changed, moves the same
  statistic by up to **4.6 points**;
- which other populations share a run has no effect whatever once the gene set
  is held fixed.

So the mechanism is real — the reference is restricted to the genes shared with
whichever dataset is being scored, and separately scored datasets therefore have
different highly-variable genes, components, null and floor — but on a pinned
pipeline its size is the statistic's own jitter. What makes separately scored
numbers incomparable in practice is everything question 12 asks about. The
honest requirement is to state the tolerance, and nobody does. (Trap 11; the
withdrawn figure is recorded in `DESIGN.md`.)

### 6. How was sequencing depth controlled?

**Threshold.** No control → **FAIL**. Rank transformation offered as the control
→ **FAIL**. Binomial thinning to a stated common depth, *including the
reference* → pass.

**Why.** Depth differences between an engineered arm and an atlas are routine
and large. Ranks are not a depth control — a dropped gene jumping to rank zero
perturbs a distance far more than it perturbs the count it came from. And
thinning is not neutral: it compresses a small difference more than a large one,
which is why a culture-versus-engineering *ratio* moves by 11 points between
depth treatments while the engineering step itself moves by 0.06. Report the
depth. (Trap 10.)

### 7. Is there a held-out primary control, and where does it land?

**Threshold.** No such control → **FAIL**. Present but not reported → **FAIL**.
Present and scoring as indistinguishable from the null centre → pass.

**Why.** Without it there is no evidence the instrument is calibrated at all,
and every trap above is invisible. A genuine primary population of the target
type, from a study held out of the reference, should score as a real primary
cell from an unseen lab — because that is exactly what it is. In the run this
repository ships, it lands at −0.002 null-spreads against a scale on which the
engineered populations sit at 0.69–1.02.

### 8. Is the smallest detectable shift stated?

**Threshold.** Not stated → **FAIL**. Stated, and the reported effect is smaller
than it → the paper is reporting noise.

**Why.** A fidelity gap below the design's resolution is invisible no matter how
many cells were sequenced, and "no significant difference" from an underpowered
design is not evidence of similarity. See question 2 for the measured values.

### 9. Is there a cultured-primary arm?

**Threshold.** Absent, *and* the paper attributes a deficit to being engineered
→ **FAIL**. Absent and the paper claims only a difference from fresh tissue →
**CAUTION**. Present → pass.

**Why. Being engineered cannot be distinguished from being in a dish without
one.** Primary cells cultured from the same donors show a 62-fold rise in
proliferation (0.26% → 16.1% MKI67⁺) and a measurable fidelity cost of +0.19
null-spreads, against +0.70 for the engineering step on top. Almost no published
study includes this arm. Where one exists, the decomposition is possible; where
it does not, every "engineered cells are abnormal in way X" claim has an
unexamined alternative explanation.

### 10. Does the conclusion survive a second representation and a second depth?

**Threshold.** Tested on one gene set, one embedding, one depth → **CAUTION**.
Disagreement between representations reported as a result → pass. Disagreement
tuned away → **FAIL**.

**Why.** Seok et al. (*PNAS* 2013) concluded mouse models poorly mimic human
inflammatory disease; Takao & Miyakawa (*PNAS* 2015) used the same data and
concluded the opposite. The difference was which genes they correlated. A global
similarity score is that manipulable, so the spread across reasonable choices is
part of the result, not noise to be minimised.

### 11. What does "no match" mean in this paper?

**Threshold.** An out-of-distribution or unassigned fraction reported without
distinguishing *aberrant* from *absent from the reference* → **CAUTION**, and
the fraction cannot be read as a defect rate.

**Why.** A cell that matches nothing may be in a state the reference does not
contain — a proliferating epithelial cell, a developmental intermediate — rather
than a failed one. The two are not distinguishable from the score alone, and the
obvious mechanistic explanation can be wrong: cultured primary cells cycle at
16% and are still 97% matched, so cycling does not cause unassignment. Report it
as a named axis, not a verdict. (Trap 13.)

### 12. Can the numbers be reproduced?

**Threshold.** No code → **FAIL**. Code without pinned seeds → **CAUTION**.
Code, seeds and the result tables → pass.

**Why.** Until `9490687` this project's own embedding step called `PCA()`
without `random_state`; scikit-learn's automatic solver chooses a randomized SVD
at that matrix size and draws from the global RNG, so two runs with identical
inputs and identical fold seeds gave different answers. The effect was 0.003 on
a statistic with a fold SD near 0.2 — immaterial to the conclusions, and
completely invisible. A seed that nobody pinned is the easiest thing in this
list to get wrong. (Trap 17.)

---

## Reading a card

**NOT REPORTED grades as a failure**, because that is the reader's actual
situation. A paper that did the right thing and did not say so is, from outside,
indistinguishable from one that did not.

A run that fails questions 1, 2 or 5 is not a weak result — its headline number
cannot be interpreted at all. Failures on 3, 4, 6, 7 or 8 mean the number may be
real but its scale is unknown. Failures on 9, 10, 11 or 12 bound what the number
can be used *for*.

## Where these came from

Every threshold above is a measurement in `DESIGN.md`, and every question is a
mistake made here first. Eighteen traps are recorded in that file; seven of them
only appeared once real data entered the pipeline, which is the argument for
publishing the list rather than the method. The worked example in
`results/report_card_merged_fix_a.md` grades this repository's own canonical run
— including the questions its own output does not yet answer.
