# Data

No data is committed. Everything here is public; this file records what to pull
and why, so the analysis is reproducible from sources.

## Primary reference

**Human Lung Cell Atlas** (Sikkema et al., Nat Med 2023), via CELLxGENE.

Chosen not for cell count but for provenance metadata: it carries study/dataset
labels across many labs with harmonised annotation. That `study` column is the
batch axis the entire null is built over. A reference without real multi-study
provenance cannot be used with this method.

Requirement: **many studies**. The study-level null is bimodal and
underpowered when the reference contains few of them.

## Developmental reference (project 2, not yet used)

A human fetal lung atlas, to define the fetal -> adult maturation direction.

## Engineered cells

CReM depositions in GEO, all public:

| dataset | use |
|---|---|
| iAT2 directed differentiation + alveolosphere time course (Hurley et al. 2020) | primary query population; V2 ordering |
| iAT1 (Burgess et al. 2024) | second lineage, out of v0 scope |
| airway basal (Ma et al. 2023) | second lineage, out of v0 scope |
| engraftment / in-vivo maturation (Herriges et al. 2023) | V2: engrafted should outscore in-vitro |
| SFTPC I73T mutant + isogenic corrected (Alysandratos et al.) | V3, the strongest validation available |

Accessions to be filled in from the published depositions.

## Selection criterion that matters most

Prefer **several independent lines or differentiations** over a single line with
many cells. The fidelity score's uncertainty is dominated by line-level batch
variation, not by cell count, so one deeply sequenced line cannot answer the
question at any depth. Record line and differentiation identity for every cell;
it is the unit of replication.

## Harmonisation notes

- Keep raw counts. UCE and SCimilarity need them, and so does depth downsampling
  in V5.
- Map gene symbols to the model's expected vocabulary explicitly and record the
  fraction unmapped per dataset. A silently different mapping between query and
  reference is a fidelity gap that is not real.
- Preserve the real provenance label as `study`. A sample or donor id nested
  inside one protocol is not a batch axis and will produce a null that is far
  too narrow.
