# Roadmap: what is deliberately not in v0

The original concept was three projects in one coat. Each is a separate piece of
work with its own failure modes, and v0 is only the first. This file exists so
the other two can be picked up cold without re-deriving the reasoning.

---

## Project 1 -- fidelity scoring  (v0, in progress)

Covered by `README.md` and `DESIGN.md`. Scope: iAT2 vs primary AT2, calibrated
proximity plus off-target fraction, four representations, V1/V4/V5 validated on
synthetic data, V2/V3 pending real data.

---

## Project 2 -- the maturation axis  (specified, not implemented)

### The idea

A scalar distance says how far short a cell falls. It does not say in which
direction, and "immature" and "off-target" are completely different problems
with the same distance. Define a direction within the primary data and project
onto it.

### Why it is worth doing

It is substantially more batch-robust than a raw distance. Batch effects
orthogonal to the maturation axis do not contaminate the projection. Only the
component parallel to it does -- which is not nothing, since sequencing depth
correlates with detection of maturation markers, but it is a much smaller target
than the full distance.

### How to build it

1. Define the axis **within primary data only**: fetal/developmental lung
   atlas -> adult HLCA, for the same annotated cell type. Candidate
   constructions, in increasing order of assumption:
   - difference of centroids (fetal AT2 -> adult AT2), simplest and most
     interpretable
   - first principal component of the fetal-to-adult trajectory
   - a supervised axis: logistic/linear probe trained to separate fetal from
     adult, using the coefficient vector as the direction
2. Project engineered cells onto it; report position, not distance.
3. Validate with V2: the day-0 -> day-100 iAT2 time course must increase
   monotonically along the axis, and engrafted (in-vivo-matured) cells must sit
   above in-vitro cells.

### Known hazards

- The axis is defined on primary tissue and applied to cultured cells. Culture
  is not a slow version of development, and a cell can be far along the axis
  while being wrong in ways the axis cannot see. Report the proximity score
  alongside, always.
- Fetal and adult data differ by protocol too. Check that the axis is not
  substantially a technical axis by testing whether it separates studies within
  the adult reference.
- A supervised probe trained on frozen embeddings is also the natural place to
  spend deliberate PyTorch effort, if closing that gap is a goal.

---

## Project 3 -- perturbation and variant effects  (data-driven approach parked; mechanistic approach unattempted)

### The original framing

Use the learned representation to predict how perturbing a transcription factor
alters differentiation, and validate on patient-derived lines carrying known
pathogenic variants against isogenic controls.

### Why it is parked

**The field has not shown this works, and this is now confirmed rather than
remembered.** Ahlmann-Eltze, Huber & Anders, *Nat Methods* 22:1657-1661 (2025),
benchmarked scGPT, scFoundation, scBERT, Geneformer, **UCE**, GEARS and CPA
against "no change", additive, mean and linear-regression baselines; the linear
baselines matched or exceeded every deep model. Csendes et al., *BMC Genomics*
2025, found scGPT and scFoundation beaten by the mean of training examples. The
Arc Institute's own Virtual Cell Challenge 2025 wrap-up states that perturbation
models are "not yet consistently outperforming naive baselines across all
metrics", with nearly all entries losing to baseline on MAE. Shipping this as a working feature invites the first competent reader to
check it against a mean-shift baseline and watch it fall over.

**Updated 1 Dec 2026 -- the reason has changed, the conclusion has not.** That
paragraph said "nobody beats the baseline". As of CellGemma (Wang et al., Google
DeepMind report, 1 Dec 2026; see `REFERENCES.md`) somebody does: 48.9% of
achievable signal against 32.7% for mean-shift across 32 held-out settings,
beating it on every setting individually, with prospective wet-lab validation.

**The parking still holds, for a different reason.** CellGemma wins by being
handed the empirical population-mean shift as a prior and learning only the
cell-specific residual -- which requires a population mean response *per
perturbation across many contexts*. That is what 15,905 perturbations across 235
cell lines buys. For iPSC-derived lung there is no public equivalent at any
order of magnitude; "the mean response to NKX2-1 knockout across iPSC lines" is
not a quantity anyone has measured. The method that works needs a corpus this
field does not have.

Two further gaps, independent of corpus size. The *object* is different: there a
perturbation is a drug or CRISPR hit applied to a stable cell state and read out
at 24-96 h, whereas differentiation is a weeks-long trajectory whose endpoint is
the readout, and nothing in that work addresses trajectory-valued outcomes. And
the authors' own stated limitation -- training concentrated in cancer cell lines
and immune cells -- is exactly the domain jump to iPSC-derived epithelium.

So: **do not write that deep perturbation models lose to linear baselines
without naming the exception.** Write that the one method that clears the
baseline does so by conceding it, and needs training data this field has not
generated.

**No single model does both jobs.** UCE (now published in *Nature*, July 2026)
is encoder-only with no generative decoder. It has a small MLP head used during
pretraining to predict binary expressed/not-expressed for masked genes, but it
cannot synthesize expression profiles, so it cannot do in-silico perturbation. Geneformer can
(delete a gene from the rank-value encoding, measure the embedding shift) but its
zero-shot embeddings are weaker. The premise "build one model of cell identity,
then perturb it" assumes an object that does not currently exist. Any honest
version runs two models and says so.

### What is parked is one school, not the question

Everything above is about **data-driven** perturbation prediction: learn a
post-perturbation expression profile from Perturb-seq, apply it to a new
context. That is what loses to linear baselines, and that is what is parked.

**Mechanistic logic-model control is a separate school and the critique above
does not reach it.** Brahmana et al., *PNAS* 2026 (NUDGE, see `REFERENCES.md`)
take a hand-curated Boolean GRN and return the minimal set of nodes whose state
must be flipped for a *single time step* so the network's own update rules carry
it to the target attractor. The output is a discrete intervention set, not a
transcriptome, so it is not measurable on the benchmarks that sank the deep
models — and equally, it does not answer what those benchmarks ask. Its own
weaknesses are different ones: it needs a curated GRN of a quality that does not
exist for human iPSC→AT2, it assumes synchronous update and discrete state, and
every validation in the paper is post-hoc recapitulation of known biology.

So the state of play is: data-driven perturbation prediction is parked on
evidence; mechanistic control is **unattempted for want of a lung GRN**, which is
its own multi-month project and not a v0 item. Do not read this section as "the
perturbation question is closed".

One framing from that work is worth keeping even if the method is never run.
**Temporary vs permanent intervention**: an in-silico knockout — Geneformer
rank-deletion included — is a permanent clamp, whereas directed differentiation
is a sequence of transient cues (CHIR pulses, dox-inducible TFs, timed
Wnt/BMP/FGF windows). The operator does not match the biology. NUDGE reports
that across 63 literature networks where permanent single-node control reached
the target, only 8 did so without destroying functional phenotypes or creating
**de novo attractors** — states with no counterpart in the natural dynamics.
That is a named mechanistic candidate for a specific kind of off-target
identity, and it is testable against the v0 fidelity score on constitutive-TF
overexpression lines. Reuse this framing if the variant-effect work ever moves
from diagnosis (does the score rank disease lines correctly?) to engineering
(which nodes, for which window, with the protocol doing the rest?).

### What a defensible version would look like

Not a feature. A benchmark:

1. Pick perturbations with published ground truth in this system -- NKX2-1 is the
   obvious candidate for lung lineage.
2. Predict with Geneformer in-silico deletion.
3. Predict with a mean-shift baseline and a linear baseline.
4. Report all three on the same axes. If the foundation model loses, that is the
   result and it is publishable.

STATE is now published (Adduri et al., *Cell* 2026) but it is a
perturbation-response model, not a fidelity-scoring embedding, and it is trained
on cell-line Perturb-seq -- the domain jump to "which TF changes lung
differentiation trajectory" is large. Virtual Cell Challenge 2026 closed
5 Nov 2026; results not checked here.

**Add CellGemma as a fourth arm if this benchmark is ever run.** Weights are to
be released Apache 2.0 (`huggingface.co/google/cellgemma-e4b`), it accepts
gene-defined targets zero-shot via a STRING interactome sentence, and it is the
only published model that clears mean-shift -- so "the foundation model loses"
is a weaker result without it. Note the asterisk: it pretrains on CZ CELLxGENE
and HCA, so HLCA is in its training data, same as UCE and SCimilarity.

### The variant-effect test

"If a model cannot predict how a pathogenic variant changes differentiation, it
has not learned cell identity" is the right instinct and essentially the open
problem of the field. The achievable weak version belongs in v0, not here: do
disease lines and isogenic controls separate in the embedding, and does the
fidelity score rank them in the known direction? That is V3, and it needs no
perturbation model at all.

---

## Prior art — checked 1 Oct 2026

No longer "to check". See `REFERENCES.md` for the full list and
`README.md` for how this repo positions against it. Summary: foundation-model
fidelity scoring of in vitro cultures is published (PNAS 2026), organoid-to-atlas
mapping with on/off-target fractions is published including iPSC lung
(HOCA/HLOCA, Nat Genet 2025), cross-study fidelity scoring for cell engineering
is published (PACNet 2023), null-based "exceeds batch variation" is published
(kBET), and calibrated per-cell p-values with abstention are published
(conformal annotation, Bioinformatics 2025).

What remains unoccupied is the line-level pseudoreplication argument, which is
now this repository's headline.

---

## Project 4 — adjudicate the stress controversy in lung (proposed, not built)

### What this replaced, twice

First the plan was to adjust fidelity scores for a protocol dose estimated from
dissociation stress as a negative control outcome. That was falsified: the stress
program is present in engineered cells and absent in primary tissue, so it is
affected by the exposure and fails the negative-control requirement.

Then the plan was to treat stress as a *mediator* of the fidelity gap, on the
strength of Bhaduri's transplantation result. Reading the papers themselves
showed that **Gruffi and Bhaduri directly contradict each other** on exactly this
point -- Gruffi finds stress confined to a subpopulation and explicitly *not*
affecting specification; Bhaduri finds it pervasive and impairing specification.
A mediation framing silently picks a side. See `REFERENCES.md`.

### The actual opportunity

The disagreement is unresolved in brain and untested in lung, and a calibrated
fidelity score is the instrument for settling it.

**The experiment.** Score engineered-cell fidelity twice: once on all cells, and
once after Gruffi-style removal of the stressed subpopulation. Gruffi ships the
algorithm, so this is a preprocessing switch rather than new method work.

- If removal **largely closes the gap**: stress is a confined, removable artifact
  in lung, Gruffi's view holds, and a meaningful share of published iPSC
  "immaturity" is a subpopulation that should have been filtered.
- If removal **barely moves the gap**: the deficit lives in the unstressed cells,
  which is either Bhaduri's pervasive-stress view or genuine immaturity, and the
  two can be separated by whether the residual gap tracks the stress score.

Either outcome is a result, the prediction is pre-registered, and it runs on
existing public data.

### The dataset: GSE211997, read properly

Ma et al., *Cell Stem Cell* 2023 (GSE211998 / GSE211997). The structure recorded
here earlier was wrong — it came from a secondary summary, and the paper itself
says something different. There is **no 2x2**.

What GSE211997 actually contains: **six tracheas, all post-transplant**, analysed
six weeks after transplantation into human donor cell recipients —

- two primary BC recipients
- two KOLF2 iBC recipients
- two BU3-NGPT iBC recipients

No in-vitro arm in this accession. So Bhaduri's transplantation claim — that the
in-vivo environment rescues iPSC-derived cells specifically — **cannot be tested
from this dataset**, because there is nothing to compare the transplanted cells
against within it.

### Why it is still the right dataset

Both arms were cultured, transplanted into mouse trachea, harvested at six weeks
and dissociated together. **The protocol confound between engineered and primary
is matched by design.** That is rare, and it is the central problem this whole
repository exists to handle. Almost every other engineered-vs-primary comparison
available confounds cell origin with handling: the primary cells came out of a
person and went into a tube, the engineered cells spent months in culture. Here
they did not.

Three valid uses follow.

**1. A real-data positive control.** Transplanted primary BC should score near
the null — they are genuine primary basal cells. If they do not, the scorer is
not reading "engineered"; it is reading "cultured and put in a mouse". Every
validation in `DESIGN.md` to date is synthetic or leave-one-study-out within
HLCA. This is the first test of the scorer against real cells that *should* pass
and have been through the same hands as the cells that might not.

**2. The stress test with handling matched.** Both arms were dissociated
identically, so any difference in the stress program is intrinsic to the cells
rather than a difference in how they were treated at harvest. That is exactly the
condition the Gruffi/Bhaduri question needs and almost never gets: elsewhere, the
engineered arm is both engineered and more roughly handled, and the two cannot be
told apart. Score each arm before and after Gruffi removal.

**3. A real-data illustration of the pseudoreplication argument.** KOLF2 and
BU3-NGPT are two independent lines. If they disagree with each other by more than
the primary arm disagrees internally, that is line-level variance demonstrated on
actual engineered cells rather than on the simulator — the headline claim of this
repository, shown rather than argued.

### What it cannot do

**Two lines.** This repository's own stated minimum is three and its
recommendation is ten (`analysis/03_study_count_calibration.py`, and the refusal
in `replication.line_level_test`). **Line-level inference is off the table for
this dataset.** Use it to illustrate the variance, not to test a hypothesis
about it. Anything presented from GSE211997 is demonstration and validation, not the
inferential result.

Two recipients per arm also means the donor-mouse effect is not separable from
the line effect. And the xenograft caveat stands: human cells in a mouse airway,
scored against a human lung reference.

### Open item: GSE211996

Worth checking whether GSE211996 carries a human **in-vitro** arm. If it does, an
in-vitro vs post-transplant contrast becomes assemblable and Bhaduri's claim
becomes testable after all.

The trade-off is explicit. Combining accessions means the in-vitro and
post-transplant cells were not processed together, which **would trade the
design's best feature — matched handling — for the comparison you wanted.** If
that route is taken, report it as two separate analyses with the confound named,
not as one 2x2.

Basal is already validated here: 10 studies in HLCA, usable, and the nasal
exclusion is handled.

---

## Project 5 — calibration for stability, if the field goes dynamical (speculative)

scTOP is physics-inspired (order parameters, attractor networks), and its authors
are reportedly moving toward dynamical-systems treatments of cell identity. That
direction asks a question this repository structurally cannot: not *where* a cell
sits, but whether it sits there **stably**. A cell at the correct coordinate in a
shallow basin is one that drifts -- and for a cell therapy, remaining the right
cell type for years is the point.

Useful fact: **the relevant statistics are computable from a snapshot.**
Critical-transition theory predicts that a system near a bifurcation shows rising
variance, rising within-module correlation, and a gene module that decouples from
the rest (the dynamical-network-biomarker criterion). These are properties of a
*population*, not of trajectories. Mojtahedi et al. (*PLoS Biol* 2016) showed
cell-fate decisions carry these signatures.

It also offers a second route into the stress controversy: pervasive landscape
flattening (Bhaduri) predicts elevated variance across the whole population,
whereas a separate stressed attractor (Gruffi) predicts bimodality with normal
within-mode variance.

**Two cautions.** Landscape inference from snapshots is badly underdetermined and
RNA velocity's problems are well documented -- do not build on it. And
variance-based indicators inherit this project's central confound: a sample with
more ambient RNA has higher variance.

**The strategic position, which is the same one this repository has held
throughout.** Do not build a landscape inference method in competition with the
group that invented the framework and employs the physicists. Build the thing
they will need and will not build: the **held-out-study null applied to a
stability statistic** rather than a position statistic. How much does
within-population variance differ between two genuine primary studies? Without
that number, any reported stability difference has no error bar. Supply the
inference, not the metric -- as with scTOP.

---

## Project 6 — is there a shared "engineered" direction? (specified, not implemented)

### The question

Engineered cells may carry a program that is about *being made in a dish* rather
than about which cell type they were made into: culture metabolism, Matrigel,
media, proliferation, dissociation handling, residual developmental state. If
such a program exists it is present in iAT2, iAT1, iBC and iCiliated alike, and
every fidelity score in this repository is partly reading it.

### Why it cannot be answered with one lineage, and can with four

With a single lineage the "engineered" axis is **perfectly confounded with being
engineered**. Any direction that separates iAT2 from primary AT2 is, by
construction, the iAT2-minus-primary-AT2 direction. There is nothing to
estimate: the axis *is* the outcome. This is the same identification failure
that killed the protocol-dose adjustment in project 4, and it is why
"regress out the engineered signature" is not a coherent instruction.

Four lineages break the confound, because the shared component is what is common
across four *different* cell-type contrasts. Compute

```
v_AT1  = centroid(iAT1)      - centroid(primary AT1)
v_AT2  = centroid(iAT2)      - centroid(primary AT2)
v_BC   = centroid(iBC)       - centroid(primary basal)
v_Cil  = centroid(iCiliated) - centroid(primary ciliated)
```

in a shared gene space, and ask whether the four are parallel -- pairwise cosine
similarity, with a null from permuting lineage labels.

- **High similarity.** A single direction in which every engineered lineage
  departs from its primary counterpart, independent of target identity. That is
  the in-vitro program, *estimated* rather than assumed, and its gene loadings
  are nameable and checkable against known culture, cell-cycle, hypoxia and
  dissociation programs.
- **Low similarity.** Each lineage fails in its own way and "the in vitro
  signature" does not exist as one thing. Equally publishable, and it closes the
  question rather than leaving it to be re-asked every time a score looks odd.

### The confound that will bite, and the only fix

The four engineered samples almost certainly share a batch, and the primary
references share theirs. A shared direction across the four lineages is
therefore equally consistent with **"this batch minus that batch"** as with
"cultured minus primary". Within one engineered batch the two are not separable
by any amount of cleverness.

The fix is this repository's standing move: estimate the shared direction in
**two or more independent engineered datasets** -- different lab, different
protocol, different chemistry -- and ask whether the directions agree with each
other. Agreement across independent batches is the only evidence that
distinguishes an in-vitro program from a batch draw. Do not report a
single-batch result as an in-vitro signature; report it as a hypothesis with the
replication still owed.

Candidate replication sources: the integrated endoderm-derived organoid atlas
and its neural counterpart (both 2025) carry many protocols and labs in one
space, which is what the second estimate needs. See `REFERENCES.md`.

### What to do with the answer -- and what not to

**Not** regress it out. If a program is present in all engineered cells and
absent in all primary cells it is confounded with the outcome, and removing it
removes the answer rather than a nuisance. The legitimate uses are:

1. **Decompose.** Report what fraction of the fidelity gap lies along the shared
   direction versus orthogonal to it. "Sixty per cent of the distance is the
   shared in-vitro axis" is a finding; a silently corrected score is not.
2. **Condition, do not subtract.** Compare non-cycling engineered cells to
   non-cycling primary cells. That is a matched comparison and it is identified
   -- the same logic as the on-target restriction in `analysis/06_composition.py`.
3. **Balance covariates.** Reweight engineered cells so their depth and
   cell-cycle distribution match the primary reference, then compare. This would
   also have handled the 33% library-depth difference between the SFTPC arms.
4. **Define nuisance programs inside primary data only**, so the program is not
   learned from the engineered-versus-primary contrast it is meant to adjust.

And a framing point that keeps getting lost: cell cycle, stress, hypoxia and
ribosomal load are only "nuisance" relative to a claim. For *is this cell
behaving like an adult AT2?* a population cycling at 20% is **signal**. Adult
AT2 mostly do not divide.

### Do not let a UMAP answer this

Concatenating engineered and primary cells and plotting will show two blobs with
cell type as secondary structure inside the engineered one. That is the expected
result, not a finding -- it is why every organoid-to-primary atlas routes through
scArches or scVI rather than plotting a concatenation. UMAP is a poor instrument
for deciding this (cluster separation is partly the algorithm, minority
populations are squeezed into satellites, between-cluster distances mean
nothing) and an excellent one for communicating it once the number exists.

The quantitative form of "do they separate by origin or by cell type" is a
neighbour-mixing statistic -- for each cell, the fraction of its k nearest
neighbours sharing its cell type versus sharing its origin (LISI / kBET). That
is a defensible number. The picture is the figure that goes beside it.

### Why this is worth doing

It converts the most common hand-wave in the field -- "there is probably some
in vitro signature" -- into a measured direction with a replication requirement
attached, and it does so with public data and no new experiments. It also tells
every other project here how much of its gap is lineage-specific and how much is
the price of the dish.
