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

## Project 4 — stress as a mediator, not a confounder (proposed, not built)

### How this replaced a worse idea

The plan in early October was to treat dissociation stress as a negative control
outcome and adjust fidelity scores for a per-sample protocol dose. A prior-art
search falsified it: Gruffi found the stress signature in every organoid sample
and no fetal sample (both dissociated), and Bhaduri showed organoid stress
*impairs* cell-type specification. Stress is affected by the exposure and sits
causally upstream of the identity readout, so adjusting for it would subtract
the fidelity deficit. See `REFERENCES.md`.

Read together, those two papers say something more useful than "do not adjust":
**stress is a candidate mechanism of the fidelity gap, not a nuisance.** Bhaduri's
transplantation result — stress relieved, specification improved — is a mediation
claim, and it is testable with the apparatus already built.

### The hypothesis

The fidelity gap in engineered cells is mediated, at least partly, by an
in-vitro stress program that in-vivo engraftment relieves.

### A ladder of tests, weakest first

**Tier 1 — association, runs on any engineered dataset.** Score each engineered
sample for (a) calibrated fidelity against its primary reference and (b) the
published organoid-stress signatures (Gruffi, Bhaduri, and the O'Flanagan core
dissociation set as a contrast). Does stress predict fidelity across samples,
lines and timepoints? Correlational, cheap, and it either motivates the rest or
closes it.

**Tier 2 — the engraftment contrast.** Paired in-vitro and post-transplant
samples of the same donor cells. Does engraftment lower stress **and** raise
fidelity, together? This is the direct analogue of Bhaduri's experiment in a
different organ, and it is the test worth doing.

**Tier 3 — formal mediation.** Does the change in stress account for the change
in fidelity? Needs enough paired samples to estimate an indirect effect, which
the available data probably cannot support. State it as the target and report
Tier 2 honestly rather than overreaching.

### The obstacle to solve first: species

The obvious engraftment dataset, Herriges 2023 (GSE200886), is **mouse** — mouse
recipients and mouse ESC-derived donor cells. Our entire calibration rests on
HLCA, a human reference with 11 studies, and the study-count work showed ~7
studies are needed. A mouse lung reference of comparable study depth may not
exist: Tabula Muris and the Mouse Cell Atlas are each a single study, so the
cross-study null cannot be built the same way. scTOP used Mouse Cell Atlas as a
basis, but scTOP needs no cross-study null.

Before committing to Tier 2, establish which of these is true:

1. A human engraftment dataset exists in the CReM depositions — Ma 2023
   (GSE211997) is described as human primary or iPSC-derived basal cells in mouse
   recipients, which would be human donor cells scoreable against HLCA basal, a
   lineage already validated here. **Verify this against the actual GEO records**;
   the description came from a secondary summary, not a data availability
   statement.
2. A mouse lung reference with enough independent studies exists to support the
   null. If not, Tier 2 in mouse needs a different calibration and the
   study-count QC would have to be repeated there.

If neither holds, Tier 1 on human in-vitro data is still worth doing and still
answers whether the association exists.

### What would make this a real result

Tier 1 alone is a correlation and the field has enough of those. The result worth
having is Tier 2 in human cells: that engraftment moves stress and fidelity
together would extend a brain-organoid mechanism to lung, on public data, with a
calibrated fidelity measure rather than a qualitative one. The apparatus built in
September and October is what makes the fidelity half measurable.
