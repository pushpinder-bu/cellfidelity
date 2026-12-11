# Festival of Genomics & Biodata London 2027 — cellfidelity poster abstract (draft, 17 Nov 2026)

> **Correction, 11 December 2026 — read before quoting anything below.**
> The opening claim of the submitted abstract (Version B) does not survive
> re-measurement. "5% against 67-78% … scored together, 47% against 71-80% …
> two-thirds of that gap was measurement" compared runs made before and after
> the trap-12 seeding fix. On the fixed pipeline the same populations score
> **56.7% against 68-79% alone and 51.8% against 69-80% together**
> (`results/company/`, `analysis/23`). The fourteenfold gap was a seeding bug.
> Against the seeded re-run (`results/merged_seed_a`): the two distance steps
> reproduce (+0.19 and +0.70); call stability for the iPSC-derived cells is
> 53.0% where the abstract says 54%, and 49-53% across the company contexts, so
> quote it as "about half". Proliferation and the power numbers come from other
> runs and are unaffected. The text below is kept as submitted.


Event: 27–28 Jan 2027, ExCeL London. **Poster abstract deadline: 7pm GMT (2pm ET), Fri 4 Dec 2026.** Submitted via an in-person poster ticket link on https://festivalofgenomics.com/london/poster-zone; reviewed within 4 weeks; in-person attendance required (no digital posters); six posters get a 10-min main-agenda slot. Eligibility: research institution / pharma / charity / healthcare employer only, no dual affiliation with a technology provider. Word limit not stated on the page — check the form or ask info@frontlinegenomics.com.

**Title:** Separating the cost of culture from the cost of engineering: replicate-aware, calibrated fidelity scoring of iPSC-derived alveolar cells

**Abstract (248 words):**

Comparing iPSC-derived cells to primary tissue in single-cell embeddings is routine; deciding whether a measured gap is real is not. Fidelity scores are usually tested with cells as replicates. In simulations with no true biological gap, this gives p = 3.7 × 10⁻²⁶³, against p = 0.60 when differentiation lines are the unit of replication.

We present cellfidelity, an open-source framework that scores engineered cells as percentiles against a null built from primary cells of studies held out of the reference (Human Lung Cell Atlas core), with paired within-fold contrasts, sequencing-depth controls and an out-of-distribution readout. A held-out primary AT2 study scored 98% on-target in both HVG-PCA and the frozen UCE foundation-model embedding, and the main contrasts replicated across the two representations.

Applied to a public dataset (GSE193716) in which fresh primary AT2 cells, their cultured progeny from the same donors and iPSC-derived AT2 cells were sequenced together, the framework decomposes the fidelity gap. Culture alone accounts for roughly a third of it, in both donors; the remainder is specific to engineering. Both steps held in every cross-validation fold and under every depth treatment. Proliferation rose 62-fold with culture alone (0.26% to 16% MKI67+), making it largely a dish effect, whereas a damped AT2 program and elevated glycolysis separated engineered from primary cells. Across three lung lineages, power was limited by lines rather than reference studies: five lines detect only shifts of 0.26–0.32 score units.

Without a cultured-primary arm, being engineered cannot be distinguished from being in a dish.

---

## Open items before submitting

- GSE160801 and GSE193716 are public CReM datasets (Alysandratos et al. 2021, 2023): courtesy heads-up to the authors and settle co-authors or acknowledgement — not a permission blocker.
- Engineered arm is n = 1 line (one SPC2-ST-B2 differentiation); culture arm is n = 2 donors. State this on the poster.
- Glycolysis signal is confounded with 3-D vs 2-D culture format; call it a culture-format signature.
- Cite prior art on the poster: Werner & Gillis, PLoS Biol 2024; scTOP (Development 2023).
- README still says "v0, synthetic data only" — update before sharing the repo link.

## Deliberately left out of the abstract

- SOX9 distal-progenitor finding (did not replicate in GSE160801).
- "Cycling explains the unmatched cells" (withdrawn in DESIGN.md, 15 Oct).
- SFTPC I73T mutant vs corrected d113 contrast (clone vs clone, not genotype; candidate poster panel).

## Alternative venue

ISCB-UK 2027, Glasgow, 20–22 Apr 2027 — abstract deadline 16 Feb 2027, 275 words.

---

## Revised abstract — Version A (17 Nov, 245 words, public data only; in-house TGFβ data kept out)

Comparing iPSC-derived cells to primary tissue in single-cell embeddings is routine; deciding whether a measured gap is real is not. Fidelity scores are usually tested with cells as replicates. In simulations with no true biological gap, this gives p = 3.7 × 10⁻²⁶³, against p = 0.60 when differentiation lines are the unit.

We present cellfidelity, an open-source framework that scores engineered cells against a null built from primary studies held out of the Human Lung Cell Atlas, with paired within-fold contrasts, sequencing-depth controls and a gate-free call-stability readout. A held-out primary AT2 study scored 97–99% on-target in both HVG-PCA and the UCE foundation-model embedding.

Applied to GSE193716, where fresh primary AT2 cells, their cultured progeny from the same two donors and one iPSC-derived AT2 line were sequenced in one batch, the framework decomposes the fidelity gap. Culture accounts for roughly 20–40%, in both donors; the remainder is specific to engineering. Both steps held in every fold of every depth-controlled run. 98–99% of primary cells received a stable identity call, against 54% of iPSC-derived cells. Proliferation rose 62-fold with culture alone (0.26% to 16% MKI67+), whereas a damped AT2 program and a culture-format glycolysis signature separated engineered from primary cells. Across lung lineages, power was limited by lines, not reference studies: five lines detect only shifts of 0.26–0.32.

We propose a minimum reporting standard: lines as replicates, the reference stated, and a cultured-primary arm, without which being engineered cannot be distinguished from being in a dish.

## To-do before submission (deadline 7pm GMT / 2pm ET, Fri 4 Dec)

Every item below either confirms or replaces a number in Version A. Target: numbers frozen by Mon 30 Nov, submit Wed 2 Dec.

### Week 1 (17–20 Nov) — the numbers that are currently inconsistent
- [ ] **Culture share → one number.** Run the cultured − fresh and iAEC2 − cultured contrasts on the canonical merged run (`results/merged_fix_a`, post-`1e3e5f4`), pooled and per donor (PL1, PL2), at both depth treatments. Replaces "roughly 20–40%" (merged run says ~22%; the GSE193716-only runs said 29–39%).
- [ ] **Re-confirm on post-trap-12 runs:** "in both donors" and "every fold of every depth-controlled run". The donor and depth tables in DESIGN.md are dated 13–14 Oct; check which commit they came from.
- [ ] **Ciliated power, all repetitions, CSV saved.** Table says 0.315 / 0.220, saved rep 0 says 0.425 / 0.275. Settles "five lines detect 0.26–0.32". Fallback: quote AT2 + AT1 only.

### Week 2 (23–25 Nov; Thanksgiving 26th)
- [ ] **Call stability:** confirm 99.1 / 97.9 / 53.9% are from the canonical run, held-out control excluded.
- [ ] **Anchor 97–99% on-target:** 0.982 / 0.987 are pre-merge, 0.968 is merged HVG-PCA. Confirm the range or quote one representation.
- [ ] **Prior-art check for "we propose a minimum reporting standard"** — search for existing organoid / iPSC-derived cell benchmarking or reporting guidelines; update REFERENCES.md. Soften to "we outline" if one exists.
- [ ] *Optional, adds a sentence:* scTOP on the stably unmatched iAEC2 cells (same reference). Lower-but-AT2-topped would make the projection-vs-kNN difference a measured result.

### Week 3 (30 Nov – 2 Dec) — submission
- [ ] Courtesy note to the GSE193716 / GSE160801 authors (Alysandratos et al.); settle author list and acknowledgement.
- [ ] Repo shareable: README no longer says "v0, synthetic data only"; push from a real terminal.
- [ ] Final pass: swap in confirmed numbers, re-count words (≤250 in the form's counter), one colleague read.
- [ ] Submit by Wed 2 Dec. Form also asks "Who would you like to hear speak?" — answer drafted in chat.

---

## Revised abstract — Version B (23 Nov, 250 words): leads with comparability

**Title:** Fidelity scores are not comparable across studies: replicate-aware,
calibrated scoring of iPSC-derived alveolar cells

**Abstract (250 words):**

Fidelity scores for iPSC-derived cells are published as though they were comparable between studies. They are not. Two datasets from one lab, one differentiation protocol and one cell type, scored separately against the Human Lung Cell Atlas, disagreed fourteenfold on the same statistic: 5% against 67-78% of cells indistinguishable from primary. Scored together on a common gene set, 47% against 71-80%. Two-thirds of that gap was measurement.

We present cellfidelity, an open-source framework that scores engineered cells as percentiles against a null built from primary studies held out of the reference, with paired within-fold contrasts, binomial-thinning depth controls, and a gate-free call-stability readout.

Applied to GSE193716, where fresh primary AT2 cells, their cultured progeny from the same donors, and iPSC-derived AT2 cells were sequenced in one batch, it separates two costs. Being in a dish: +0.19 null-spreads. Being engineered, beyond that: +0.70, stable to 0.06 across every depth treatment and grouping. 99% of primary cells received a stable identity call against 54% of iPSC-derived cells, with no overlap. Proliferation rose 62-fold with culture alone (0.26% to 16% MKI67+), so cycling is largely a dish effect.

Power is limited by lines, not atlas size: five lines detect only shifts of 0.28-0.33, while reference studies beyond seven buy nothing. The best public dataset for this question, and the only one with a cultured-primary arm, still has one engineered line. That is why the field's inferences outrun its data.

Without a cultured-primary arm, being engineered cannot be distinguished from being in a dish.

### Why this differs from Version A

1. **The hook is the comparability result, not pseudoreplication.** The
   p = 3.7e-263 / 0.60 contrast is arresting but it is simulated, and the
   batch-confound framing is the field's working consensus (README). The
   fourteenfold disagreement between two same-lab datasets is measured, is new,
   and invalidates a comparison readers make routinely. The simulation belongs
   on the poster, where there is room for a figure.
2. **The title no longer promises a decomposition.** Culture's share is the
   least stable quantity in the analysis -- 22-34% depending on thinning, a
   threefold difference between the two donors, one fold against -- so a title
   built on it commits to defending the weakest number at the poster. The
   engineering step (0.633-0.696 across every run) is what holds, and the two
   costs are now given as values rather than as a ratio.
3. **n = 1 is stated as the argument.** A paper arguing for lines as the unit of
   replication demonstrating on one engineered line looks like an oversight if
   unmentioned and like the motivation if named.
4. **The calibration sentence is cut.** "97-99% on-target in both HVG-PCA and
   UCE" cost ~30 words, told the reader nothing actionable, and was wrong:
   the merged HVG-PCA runs give 96.0-97.5% (`analysis/16`).

### Every number, and where it comes from

Reproduce with `python analysis/16_abstract_numbers.py results/`.

| claim | value | source |
|---|---|---|
| separate-run floor statistic | 5.2% vs 67-78% | pre-merge single-dataset runs, `DESIGN.md` -- superseded as a fidelity estimate, correct as "the number you would have published" |
| merged floor statistic | 47.2% vs 70.5-79.8% | `results/merged_fix_a/identity_band_merged_fix_a.csv` |
| culture step | +0.192, 0/8 folds against | `results/merged_fix_a`, `analysis/16` |
| engineering step | +0.696, 0/8; 0.633-0.696 across four runs | all four merged runs, `analysis/16` |
| call stability | 99.1 / 97.9 / 53.9%, engineered 53.9-79.4% | `composition_merged_fix_a_cells.csv.gz` |
| proliferation | 0.26% -> 16.07% MKI67+ | `analysis/12`, depth-matched |
| power, five lines | 0.28-0.33 | `study_count_{AT1,AT2}_n25`, `study_count_ciliated_nonose` |
| reference plateau | no gain past ~7 studies | `study_count_ciliated_cap200` (cap 40 -> 200 unchanged) |

### Still open before 4 December

- Courtesy note to the GSE193716 / GSE160801 authors; author list.
- Confirm the form's word counter agrees at 250, and whether it counts the title.
- One colleague read.
- Ciliated power is quoted airway-only (`--exclude tissue=nose`); that run was
  recovered from a job log after a wall-clock kill and covers k=10/9/7 only. The
  claim does not depend on the missing low end, but say so if asked.

---

## Version C (11 Dec 2026): what the poster will say

**Not submitted.** The abstract in the programme is Version B, unchanged, by
PSB's decision: the poster presents the corrected result and says plainly that
it differs from the abstract. This section is the record of what changed and
the text the poster is built from.

### What happened, in order

| date | event |
|---|---|
| 14 Oct | Two same-lab datasets, scored in separate runs, come back at 5.2% and 67-78% of cells above the control floor. `scripts/merge_exports.py` is written to score them in one run. |
| 15 Oct | Trap 12 is found and fixed (`1e3e5f4`): populations in one run shared a random stream, so a population's band and floor statistics depended on what else was in the run. `DESIGN.md` records that the fourteenfold gap "was measured on the broken machinery, and part of it was this". |
| 15 Oct | The merged run, made after the fix, gives 47.2% and 70.5-79.8%. The pre-fix separate numbers and the post-fix merged numbers are set side by side as "separately" and "together". |
| 23 Nov - 1 Dec | Version B is written around that comparison and submitted. Its source table labels the separate numbers "superseded as a fidelity estimate, correct as the number you would have published". |
| 8 Dec | While preparing a third dataset, the mismatch between the two sides is noticed. A seven-context matrix is designed to measure the separate scores on the fixed pipeline. |
| 11 Dec | The matrix is in (`results/company/`). Scored alone on the fixed pipeline, the same cells are at **56.7%**, not 5.2%. The claim is withdrawn in the README, `REPORTING.md`, `DESIGN.md` and here. |

**The error was not in a calculation.** Every number was computed correctly from
the run it came from. The error was comparing across a bug fix and calling the
difference a property of the method, and then quoting the comparison in four
places while its caveat lived in one.

### Title

The programme will carry the submitted title, *Fidelity scores are not
comparable across studies: replicate-aware, calibrated scoring of iPSC-derived
alveolar cells*. The poster adds a line under it:

> *We tested our own headline. It was a seeding bug. Here is what is left.*

### Text (258 words)

Fidelity scores for iPSC-derived cells are compared between studies as a matter
of routine. We set out to show that they should not be, and our first
demonstration was wrong. Two datasets from one lab and one protocol, scored
separately against the Human Lung Cell Atlas, disagreed fourteenfold: 5% against
67-78% of cells indistinguishable from primary. The disagreement came from a
random stream shared between populations within a run. With that fixed, three
same-lab datasets scored alone, in every pair and together at one depth give
57% against 68-79% alone and 52% against 69-80% together. Which populations
share a run has no effect. The statistic has about five points of jitter for
engineered cells, as readily from 40 UMI of depth as from 2,300 genes, and under
half a point for primary cells. What differs is the cells: three datasets from
one lab span 26-80% on one scale.

cellfidelity scores engineered cells as percentiles against a null built from
primary studies held out of the reference, with depth controlled by binomial
thinning and every draw seeded. In GSE193716, where fresh primary AT2 cells,
their cultured progeny and iPSC-derived AT2 cells share one batch, being in a
dish costs +0.19 null-spreads and being engineered a further +0.70. Nearly all
primary cells receive a stable identity call; about half of iPSC-derived cells
do.

Power is limited by lines, not atlas size: five lines detect shifts of
0.28-0.33, and reference studies beyond seven add nothing. One unpinned seed
moved a published-looking number fourteenfold. Report the seed, the depth, and
the tolerance.

### Every number in Version C, and where it comes from

| claim | value | source |
|---|---|---|
| the withdrawn figure | 5% vs 67-78% | pre-`1e3e5f4` single-dataset runs, `DESIGN.md` |
| scored alone, fixed pipeline | 56.7% vs 68.2-79.1% | `results/company/{A,B}/identity_band_*.csv` |
| scored together | 51.8% vs 68.7-80.3% | `results/company/ABC/identity_band_company_ABC.csv` |
| company has no effect | 0.000 change, A vs AC and AB vs ABC | `results/company/company_nuisance.csv` |
| jitter, engineered | up to 4.9 points (2,295 genes), 4.6 (40 UMI) | same |
| jitter, primary | under 0.4 points | `results/company/company_summary.csv` |
| three datasets on one scale | 25.7-80.3% | `results/company/ABC` |
| culture step, engineering step | +0.19, +0.70 | `results/merged_seed_a`, `analysis/16` |
| call stability | 98-99% primary; 49-53% iPSC-derived across contexts | `results/company/company_matrix.csv` |
| power | 0.28-0.33 at five lines; plateau near seven studies | unchanged from Version B |

Reproduce the first seven rows with `python analysis/23_company_matrix.py results/company`.
