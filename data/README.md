# Data

No data is committed. Everything here is public. Accessions verified 1 Oct 2026;
confirm per-sample details on each GEO series page before relying on them.

## Primary reference

**Human Lung Cell Atlas** (Sikkema et al., *Nat Med* 2023,
[10.1038/s41591-023-02327-2](https://doi.org/10.1038/s41591-023-02327-2))

- CELLxGENE: https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293
- GitHub: https://github.com/LungCellAtlas/HLCA
- **Core:** 584,900 cells, 107 donors, **14 datasets**, healthy only.
- **Full/extended:** ~2.3-2.4M cells, 486 individuals, **49 datasets**.

**Batch key: `dataset`.** The HLCA metadata documentation describes it as
"Variable used for batch correction and data integration. Often corresponds to
study." Also available: `study`, `sample`, `donor_id`, `sequencing_platform`,
`core_or_extension`. Use `dataset`, not `sample` or `donor_id` — a donor nested
inside one protocol is not a batch axis and produces a null that is far too
narrow.

**Caution on atlas leakage.** HLCA is in CELLxGENE, and no single-cell
foundation model publishes a cell-level training manifest. UCE and SCimilarity
may have been trained on this exact reference. Any score from a frozen model
must be reported alongside the PCA/scVI score, which cannot be contaminated.

## Engineered cells (CReM, Boston University)

| paper | accession | notes |
|---|---|---|
| Hurley et al., *Cell Stem Cell* 2020, [10.1016/j.stem.2019.12.009](https://doi.org/10.1016/j.stem.2019.12.009) | **GSE137811** | iAEC2 differentiation time course, 14 samples, days 15/17/21/25/29/31. Predominantly **one line (BU3 NGST)**. |
| " | **GSE137805** | lentivirally barcoded lineage tracing, 4 samples |
| " | **GSE137799** | long-term alveolosphere culture; the independent-line validation |
| Burgess, Huang, Bawa, et al., *Cell Stem Cell* 2024, [10.1016/j.stem.2024.03.017](https://doi.org/10.1016/j.stem.2024.03.017) | **GSE221342/3/4, GSE246243** | iAT1. **Two lines: BU3 NGAT and SPC2-ST-B2**, one per series |
| Ma, Thapa, Le Suer, et al., *Cell Stem Cell* 2023, [10.1016/j.stem.2023.07.014](https://doi.org/10.1016/j.stem.2023.07.014) | **GSE211998** (SuperSeries, 22 samples) | airway basal; out of v0 scope |
| Herriges, Yampolskaya, Thapa, et al., *Cell Stem Cell* 2023, [10.1016/j.stem.2023.07.016](https://doi.org/10.1016/j.stem.2023.07.016) | **GSE200886** (SuperSeries, 18 samples) | alveolar engraftment, mouse recipients; V2 |
| Alysandratos et al., *Cell Reports* 2021, [10.1016/j.celrep.2021.109636](https://doi.org/10.1016/j.celrep.2021.109636) | **GSE160801** (SuperSeries, 7 samples) | **SFTPC I73T + gene-corrected isogenic pair**, d30/d113/d114. The V3 dataset. |
| (related) | **GSE272862** | SFTPC C121Y + corrected pair, SPC8 line — a second isogenic pair |

## The replication problem, stated plainly

This repository's central claim is that the independent **line** is the unit of
inference, and that three is the minimum for any power. The available CReM data
does not comfortably meet that bar within any single study:

- Hurley time course: predominantly one line
- Burgess iAT1: two lines
- Alysandratos: one patient background plus its isogenic correction

**Pooling independent differentiations across papers is therefore necessary**,
giving roughly BU3 NGST, BU3 NGAT, SPC2-ST-B2, SPC2, RUES2 and ABCA3 depending
on which series are used. This confounds line with study, protocol and year —
but that confound is precisely the variation the method is designed to measure,
so pooling is defensible provided it is stated rather than hidden.

It also means the honest expected outcome of v0 is a wide interval, possibly
one that does not exclude "no detectable gap". That is a result, and the repo is
framed so it reads as one.

## Developmental reference (project 2, not yet used)

A human fetal lung atlas, to define the fetal -> adult maturation direction.

## Harmonisation notes

- Keep raw counts: UCE and SCimilarity need them, and so does V5 downsampling.
- Map gene symbols to each model's vocabulary explicitly and record the fraction
  unmapped per dataset. A silently different mapping between query and reference
  is a fidelity gap that is not real.
- Record line and differentiation identity for every cell. It is the unit of
  replication and most GEO sample titles encode it.
