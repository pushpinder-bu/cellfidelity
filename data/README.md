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
| (related) | **GSE272862** | *SFTPC* C121Y + gene-corrected, SPC8 line, **day 194**, CK+DCI+Y. Two libraries, one per genotype (`GSM8413755` corrected, `GSM8413756` mutant), per-sample 10x `.h5`. One clone and one channel per genotype, so **not** a second identified isogenic contrast — a third same-lab iAT2 dataset. `scripts/fetch_gse272862.sh`, `prepare_gse272862.py`. |
| Alysandratos, Garcia-de-Alba, Yao, Bawa, et al., *JCI Insight* 2023, [10.1172/jci.insight.158937](https://doi.org/10.1172/jci.insight.158937) | **GSE193716** | **three arms in one batch**: fresh primary AEC2, their cultured progeny, and iAEC2. See below — this is the controlled comparison the whole repository has been missing. |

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

## GSE193716 — the three-arm control

**Why it matters more than anything else in this table.** Every fidelity number
in this repository so far compares *engineered cells in a dish* with *primary
cells from a tissue*, and that comparison confounds two things: being engineered,
and being in a dish. GSE193716 breaks the confound, because it contains the
missing middle term.

Seven 10x libraries, **all prepared in parallel and sequenced on the same day**:

| arm | n | what |
|---|---|---|
| primary, pre-culture | 2 | FACS-purified HTII-280+ AEC2, donors PL1 and PL2, cryopreserved, sorted live |
| primary, cultured | 2 | P0 progeny of **those same two donors**, 21 days with MRC5 fibroblasts in CK+DCI on inserts, sorted EPCAM+ |
| iAEC2 | 3 | SPC2-ST-B2 (SFTPC-tdTomato), harvested day 7 post-passage: feeder-free 3D, 3D on inserts, 3D on inserts + MRC5 (sorted EPCAM+) |

Verify the per-sample mapping on the GEO series page before use; the arm
descriptions above are from the paper's methods, not from the sample sheet.

### The decomposition this licenses

Against the HLCA AT2 held-out-study null, three gaps:

```
gap(fresh primary)                    -> the handling / dissociation / lab floor
gap(cultured primary) - gap(fresh)    -> the cost of being in a dish, measured
                                         on cells that are unambiguously AT2,
                                         PAIRED WITHIN DONOR
gap(iAEC2) - gap(cultured primary)    -> what is left that is specifically about
                                         being engineered
```

The second row is the one nothing else in this project can supply. It is a
within-donor paired contrast on real primary AT2 cells, so there is no question
of whether the cells "are" the target type — only of what culture does to them.
Whatever that costs is a floor that no engineered population can be expected to
beat, and every fidelity gap reported anywhere should be read against it.

The same logic says what the figure is: run `analysis/06 --cell-calls` with all
three arms as populations and draw `analysis/09`. Four panels — HLCA held-out
anchor, fresh primary, cultured primary, iAEC2 — and the ladder is the four
"% in gate" numbers.

### What it cannot support

- **The iAEC2 arm is one line.** Three libraries, three culture conditions, one
  SPC2-ST-B2 differentiation. They are conditions, not independent
  differentiations, so `n = 1` line for anything about engineered cells. This is
  the repository's own central argument applied to its own best dataset.
- **The culture arm is `n = 2` donors.** Paired, which helps, and two, which is
  two.
- **One batch cuts both ways.** Within the dataset, batch is matched across all
  three arms by design — that is what makes the *differences* estimable. But all
  seven libraries share one batch draw relative to HLCA, so no single arm's
  absolute gap is estimable. Report differences between arms, never one arm's
  number on its own. This is the paired-within-fold rule, and the machinery for
  it already exists.
- **"Cost of culture" means cost of *that* culture** — 21 days, CK+DCI, MRC5
  feeders. The iAEC2 arms use different media. The comparison is not of two
  identical environments.

### A useful coincidence

The iAEC2 line here is **SPC2-ST-B2** — the same clone that is the *corrected*
arm of GSE160801. The d113 identity gap already measured on that clone can
therefore be read directly against this dataset's cultured-primary floor, rather
than against a different line.
