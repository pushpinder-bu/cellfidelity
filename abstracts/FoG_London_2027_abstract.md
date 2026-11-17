# Festival of Genomics & Biodata London 2027 — cellfidelity poster abstract (draft, 17 Nov 2026)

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
