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

## Project 3 -- perturbation and variant effects  (parked, with prejudice)

### The original framing

Use the learned representation to predict how perturbing a transcription factor
alters differentiation, and validate on patient-derived lines carrying known
pathogenic variants against isogenic controls.

### Why it is parked

**The field has not shown this works.** Ahlmann-Eltze, Huber & Anders
(Nat Methods 2025) found deep perturbation-effect predictors do not outperform
simple linear baselines. Benchmarks of foundation models for post-perturbation
prediction have reported they do not beat predicting the mean perturbation
effect. Shipping this as a working feature invites the first competent reader to
check it against a mean-shift baseline and watch it fall over.

**No single model does both jobs.** UCE has no decoder -- it emits an embedding
and nothing else, so it cannot do in-silico perturbation at all. Geneformer can
(delete a gene from the rank-value encoding, measure the embedding shift) but its
zero-shot embeddings are weaker. The premise "build one model of cell identity,
then perturb it" assumes an object that does not currently exist. Any honest
version runs two models and says so.

### What a defensible version would look like

Not a feature. A benchmark:

1. Pick perturbations with published ground truth in this system -- NKX2-1 is the
   obvious candidate for lung lineage.
2. Predict with Geneformer in-silico deletion.
3. Predict with a mean-shift baseline and a linear baseline.
4. Report all three on the same axes. If the foundation model loses, that is the
   result and it is publishable.

Arc Institute's STATE and the Virtual Cell Challenge line of work are the
current generation here, but they are trained on cell-line Perturb-seq and the
domain jump to "which TF changes lung differentiation trajectory" is large.
Verify the current state of that literature before starting -- it moves fast.

### The variant-effect test

"If a model cannot predict how a pathogenic variant changes differentiation, it
has not learned cell identity" is the right instinct and essentially the open
problem of the field. The achievable weak version belongs in v0, not here: do
disease lines and isogenic controls separate in the embedding, and does the
fidelity score rank them in the known direction? That is V3, and it needs no
perturbation model at all.

---

## Prior art to check before claiming novelty

- The brain organoid field asked "how faithful is my organoid" years ago with
  correlation-to-reference methods (Kanton et al. 2019; VoxHunt; the
  Camp/Treutlein line of work). Benchmark against the simple version.
- scArches / Azimuth reference mapping is the incumbent approach. The crisp,
  publishable framing of this whole project is: *does a foundation-model
  embedding beat reference mapping at measuring engineered-cell fidelity?*
  That question has a real answer either way.
- scIB metrics (Luecken et al. 2022) already formalise batch/bio separation.
  Cite, and say what is different here.
