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
differentiation trajectory" is large. Virtual Cell Challenge 2026 closes
5 Nov 2026 if you want a current read on the state of the art.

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

### The dataset is better than expected: Ma 2023

Ma et al., *Cell Stem Cell* 2023 (GSE211998 / GSE211997) carries a human arm
alongside the mouse work: **human primary and human iPSC-derived basal cells
transplanted into NSG mice**. That gives a 2x2:

| | in vitro | post-transplant |
|---|---|---|
| **human primary BC** | control arm | control arm |
| **human iPSC-derived BC** | test arm | test arm |

The primary arm is the control that separates "in vivo is better for any
cultured cell" from "in vivo rescues iPSC-derived cells specifically" -- which is
Bhaduri's transplantation claim, testable in a second organ. Crossed with
stress-removal, this is a complete design.

Basal is already validated here: 10 studies in HLCA, usable, and the nasal
exclusion is handled.

**Caveats to settle first.** Human cells in a *mouse* airway scored against a
human lung reference -- the xenograft environment is not human lung. Six weeks
post-transplant, not two years as in the murine arm. And the GEO sample
structure has not been read directly; GSE211997's contents come from a secondary
summary.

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
