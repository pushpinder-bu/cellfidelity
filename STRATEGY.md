# Strategy: what benchmarking engineered cells actually requires

Written 8 Oct 2026, after the first real-data runs. This is the argument layer:
what the goal is, why the obvious framing is wrong, what is already occupied in
the literature, and what is left. `ROADMAP.md` holds the individual projects;
this holds the reasoning that ranks them.

---

## 1. Fidelity is not the goal. Fitness for purpose is.

"How close is iAT2 to primary AT2" treats similarity as the objective. It is
not. The claim anyone actually needs is *"for question X, this system behaves
like the real tissue; for question Y, it does not."*

The cautionary precedent is the mouse-model controversy. Seok et al. (*PNAS*
2013) concluded that genomic responses in mouse models poorly mimic human
inflammatory disease. Takao & Miyakawa (*PNAS* 2015) used **the same data** and
concluded they greatly mimic it. The difference was which genes were correlated.
A global similarity score is that manipulable — and nobody validates a mouse
model that way in any case. They validate it by whether an intervention that
works in mouse works in human.

Consequences that follow, and that this repository should hold to:

- A single scalar "fidelity" is not a defensible deliverable. A **profile with
  stated scope** is.
- Any global score must come with the gene sets it was computed on, because the
  choice of gene set is where the result lives.
- "Is this a good model system" is not answerable from a resting-state
  transcriptome at all. See §3.

---

## 2. Distance is the weakest readout available. Co-expression is stronger.

Distance in an embedding inherits every problem in `DESIGN.md`: the basis is fit
on the reference, PCA projects out-of-distribution cells silently, depth
structure survives normalisation, and the percentile is a yes/no rather than a
magnitude (trap 5).

**Co-expression preservation** avoids most of that. Instead of "how far is this
population", ask "for each gene, are its top co-expressed partners the same ones
it has in primary tissue". Correlation structure survives batch far better than
mean levels; it needs no shared embedding, no integration, no HVG selection on
the reference, and no UMAP; and it decomposes naturally per gene set, which is
exactly the per-question profile §1 demands.

### What is already occupied — read this before proposing anything here

Werner & Gillis (*PLoS Biol* 2024) did this for neural organoids, at scale: 51
primary datasets and 173 organoid datasets, preserved-co-expression AUROC per
marker set and per GO term, **with the reference distribution built
leave-one-dataset-out across the primary datasets and organoid scores reported
as the percentile within it.**

That last clause matters and was initially misremembered here in conversation:
*they already have the held-out-study null.* "Add a cross-study null to
co-expression preservation" is **not** an available contribution. The error bar
is theirs. See `REFERENCES.md`, which had this right.

Their substantive findings, which are the state of the art to build on:

- Organoid fidelity spans a wide spectrum; most individual datasets fall well
  short of primary, except dividing progenitors.
- Organoids show **elevated off-target co-expression** between cell-type
  markers — independent support for the composition readout in
  `analysis/06_composition.py`.
- ECM and vasculature genes are the worst preserved, consistent with organoids
  lacking vessels and immune cells.
- Dataset size correlates with performance (r = 0.562) — an uncontrolled
  technical confound in their own analysis, and the one place calibration work
  is still owed.

### What is genuinely left

1. **Lung.** The co-expression analysis has been done for neural organoids, not
   for lung. HLCA core plus the public iPSC-lung depositions is the matching
   substrate, and the airway/alveolar split gives a lineage contrast the brain
   work does not have.
2. **The size confound.** Their r = 0.562 is a real problem for anyone reading a
   per-dataset score. Characterising and correcting it is a modest, concrete
   methodological contribution — and it is the same shape as the reference
   density result already in `DESIGN.md`.
3. Nothing else. Do not re-propose the null.

---

## 3. The highest-value change: benchmark on response, not baseline

Comparing *baselines* is the hardest version of the question, because the batch
effect sits entirely inside the comparison. Comparing *responses* is easier and
more relevant, because **the batch effect largely cancels in the difference**.

Expose primary and engineered cells of the same lineage to the same thing —
IL-13, LPS, hypoxia, TGF-beta, a drug — and compare the response vectors. Each
arm is its own control, so lab, chemistry, dissociation and culture baseline all
drop out of the contrast. And it answers the question people are actually
asking: *does it respond like the real thing*, not *does it look like the real
thing at rest*.

This is **not** the perturbation-prediction benchmark literature (PerturBench,
the virtual-cell benchmarks, scArchon). Those ask whether a model can predict a
post-perturbation profile from data. This asks whether a cell culture is a valid
stand-in for a tissue. Different question, far less crowded.

Note the relationship to ROADMAP project 3: data-driven perturbation
*prediction* is parked on evidence. Perturbation *response concordance between
two real systems* is not prediction at all — it needs no model — and nothing in
that critique touches it.

**The practical obstacle is dataset availability**, and it decides whether this
is a project or a wish. Required: public scRNA-seq where primary human lung
cells and iPSC-derived lung cells of the same lineage received a matched
perturbation. If the pairing exists even twice, it is a paper.

### The search was done (13 Oct 2026). It came back negative.

No public dataset carries both arms under a matched exposure. The near misses
say why:

- **GSE193716** has both arms at single-cell resolution, in one batch, and
  **no perturbation** — every arm is a baseline. It is the best dataset in the
  project for a different reason (see `data/README.md`), but it is not this.
- **GSE214762** has a treatment and scRNA-seq, and only one arm.
- Everything else is either primary-only with a perturbation, or engineered-only
  with a perturbation.

So the response-benchmark project cannot be built from public data as stated,
and the honest options are two:

1. **A direction test instead of a response test.** Take a published primary
   disease axis -- the IPF `KRT5-/KRT17+` aberrant basaloid state (Habermann
   2020) is the obvious one -- and ask whether a perturbed engineered population
   moves *along that axis* rather than off it. This needs no matched exposure:
   the primary arm supplies the direction, the engineered arm supplies the
   movement. It is a weaker claim than response concordance and it is testable
   today.
2. **Generate the matched arm.** Out of scope while no new data can be made, and
   the thing to propose when that changes.

This does not retire section 3; it dates it. The design stands, the public data
does not exist yet, and the entry condition is now explicit.

---

## 4. Benchmarking is a vector, and most of the axes are already specified

| axis | question | status |
|---|---|---|
| lineage purity | are they the right cell type at all | **built** — `06_composition.py` |
| identity | are the on-target cells good copies | **built**, calibrated, `04`/`05` |
| maturity | immature, or wrong in a different direction | ROADMAP 2 — GSE137811 |
| pathway integrity | which biology is intact | co-expression, §2 |
| culture program | what does the dish cost, across lineages | ROADMAP 6 |
| stability | will it stay this cell type | ROADMAP 5 |
| response | does it behave like the real thing | §3 — the gap |

Reporting one number where seven axes exist is the field's real problem. Most of
the axes are already specified in this repository; what is missing is §3 and the
packaging in §5.

### Disease is not an eighth axis — it is a reference choice

Comparing IPF-patient iAT2 against *healthy* primary AT2 asks a different
question from comparing it against *IPF* primary AT2, and HLCA core is healthy
only. For disease work the reference must change (Habermann *Sci Adv* 2020, the
IPF Cell Atlas). **Which reference is chosen is the hypothesis**, and it should
be stated as one rather than defaulted into. A disease-reference run is a
different experiment, not a different metric.

---

## 5. The deliverable most worth building is a standard, not an algorithm

The field has no shortage of metrics and no agreement on what to report. A
**minimum reporting standard for engineered-cell fidelity** — composition,
calibrated identity with its null, maturity position, per-pathway integrity, the
representation it was computed in, the reference it was computed against, and an
explicit statement of which questions the system supports and which it does not
— is the kind of artifact that gets adopted and outlives any individual method.
MIAME and MIQE outlived every method paper of their era.

It also fits the author's position. A bioinformatics core director proposing a
reporting standard is credible in a way a competing distance metric is not, and
a core sees many engineered datasets across lineages — which is what a standard
needs in order to be demonstrated rather than asserted.

Concretely: a **report card** generated by this repository's existing scripts,
one page per engineered system, with every number carrying its null.

---

## 6. Ranked plan (revised 13 Oct 2026, after the UCE replication)

The method is validated. It passed a real-data positive control in two
representations with nothing in common, and the central finding replicated and
strengthened. What follows is ranked by information per unit effort, not by
ambition.

### Now — hours each, and they close open questions rather than opening new ones

1. **Name the unmatched cells.** 25-34% of engineered cells (55-89% under UCE)
   match nothing in a 23-type human lung reference. That is a fraction, not a
   finding, until we know what they are. `analysis/06 --cell-calls` writes a
   per-cell consensus keyed by barcode; take `consensus == "ood"` at
   `consensus_frac >= 0.75` into Seurat and test it against the on-target cells.
   This is the step that turns a diagnostic into biology, and it is the one most
   likely to change a protocol.

2. **Close the depth confound with `RankPCA`.** The last uncontrolled difference
   between the SFTPC arms is 33% in library depth. Rank encoding is largely
   depth-invariant; re-run `05` and `06` with it and see whether the d113
   contrast survives. An hour of CPU for the only confound still standing.

3. **The maturity axis (ROADMAP 2).** Promoted, because it is the first
   objection any lung biologist will raise to the headline: *of course they
   score badly, iAT2 are fetal-like and you compared them to an adult atlas.*
   Right now there is no answer to that. GSE137811's day-0 to day-100 time
   course is already in hand, and the question -- immature, or wrong in a
   different direction -- is the one the field actually asks.

### Next — the project's direction

4. **GSE193716, the three-arm control.** Promoted above everything else here,
   because it supplies the term this project has been missing: *the cost of
   being in a dish, measured on cells that are unambiguously the target type*.
   Fresh primary AEC2, their cultured progeny from the same two donors, and
   iAEC2 -- seven libraries, one batch, all sequenced the same day. The middle
   arm is a floor that no engineered population can be expected to beat, and
   every fidelity gap in this repository should be read against it rather than
   against zero. Full design, and its four limits, in `data/README.md`. Run
   `analysis/06 --cell-calls` with the three arms as populations and draw
   `analysis/09`; the ladder is four "% in gate" numbers.

5. ~~Search for matched-perturbation datasets.~~ **Done, negative** (section 3).
   Replaced by the direction test: does a perturbed engineered population move
   along a published primary disease axis? Habermann 2020's IPF aberrant
   basaloid state is the axis; it needs no matched exposure.

6. **GSE211997 positive control.** Transplanted primary BC against the HLCA
   basal null, with handling matched by design. Gates everything in ROADMAP 4.

### Later

7. Co-expression preservation in lung (section 2), as Werner & Gillis applied to
   a new organ plus their dataset-size confound.
8. The report card and reporting standard (section 5).
9. ROADMAP 5 and 6 when a second engineered dataset appears.

### Explicitly not next

**Another representation.** Two already agree. A third mostly characterises the
third. `RankPCA` is the exception only because it is a targeted control for a
named confound rather than a fourth opinion on the same question --
and it is an hour, not a GPU day. Cell2Sentence was assessed and declined on
those grounds; see `REFERENCES.md`.

### A standing rule, earned the hard way

Three confident framings in this project did not survive contact with the
sources: the original fidelity-metric pitch, the percentile novelty claim, and
the stress-as-mediator pivot. A fourth -- "co-expression preservation has no
error bar" -- was caught in the same hour it was made, by this repository's own
`REFERENCES.md`.

**Check `REFERENCES.md` before claiming anything is unoccupied.** It is more
reliable than memory and more reliable than a web summary.
