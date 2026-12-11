# Committed results

Everything here derives from **public data only**: GSE193716 and GSE160801 from
GEO, scored against the Human Lung Cell Atlas core. It is committed so that the
numbers in the README, `DESIGN.md` and any abstract can be checked without
re-running the pipeline, which needs the atlas and several CPU-hours.

```bash
python analysis/16_abstract_numbers.py results/     # every headline number
python analysis/18_power_figure.py results/ results/fig_power_calibration.png
```

Per-cell tables (`composition_*_cells.csv.gz`) are gzipped — 2.6 MB each
uncompressed. `analysis/16` reads either form.

## Scoring runs

All four score both datasets together on one 20,538-gene set against a
21,594-cell / 22-type HLCA core reference, HVG+PCA, post-`1e3e5f4` (the trap-12
fix; **anything from before that commit is superseded and not here**).

| directory | grouping | depth |
|---|---|---|
| `merged_fix_a` | pooled arms | thinned to 4,140 UMI/cell — **the canonical run** |
| `merged_pooled_20k` | pooled arms | thinned to 20,000 |
| `merged_donor_auto` | per donor (PL1, PL2) | thinned to 4,140 |
| `merged_donor_20k` | per donor | thinned to 20,000 |

The per-donor runs append the donor to every population name. GSE160801 has no
donor column, so its populations become `*_nan` — harmless, since both ladder
contrasts are inside GSE193716, but it means **the per-donor runs are not
name-comparable to `merged_fix_a`** and must be read within themselves
(see trap 12).

## Study-count calibration

HLCA only; no engineered data involved.

| directory | lineage | reps | notes |
|---|---|---|---|
| `study_count_AT1_n25`, `study_count_AT2_n25` | AT1, AT2 | 25 | |
| `study_count_ciliated_n25` | ciliated | 25 | null pairs capped at 40 |
| `study_count_ciliated_cap200` | ciliated | 25 | cap lifted to 200 — the plateau is unchanged, so it is heterogeneity, not sampling |
| `study_count_ciliated_nonose` | ciliated, airway only | 25 | `--exclude tissue=nose`; **recovered from the job log** after a 12-hour wall-clock kill, so it carries k=10/9/7 only and no figure |

`study_count_AT1`, `study_count_AT2` are the superseded 5-repetition runs, kept
because `DESIGN.md` quotes them.

## Preserved co-expression (`coexpression_AT2_v3`)

`analysis/20`, AT2, HLCA core plus GSE193716 and GSE160801. Six atlas studies
supply the null alongside one external primary source (GSE193716's fresh arm);
every population equalised to 1,529 cells and thinned to 4,455 UMI.

**Read `ladder_steps.csv` beside `source_pair_null.csv`, never alone.** The
preservation difference between two populations has no scale until you know how
much two sources that should not differ actually do. Across 21 source pairs the
sign fraction sits a median 15.4 points from 50; the fresh-to-cultured step
deviates 6.5 points and cultured-to-iAEC2 15.3. **Both are inside that spread**,
so neither is separable from two primary lung datasets disagreeing. **This axis
is recorded as a negative result.** The module and the source-pair null are kept
because the machinery is reusable, but the ladder steps are not a measured
culture-versus-engineering split and must not be quoted as one.

`per_gene_auroc.csv.gz` is one column per population so any difference can be
tested gene by gene. `saturation_sweep.csv` shows the curve still climbing at
4,000 cells, so 1,529 is below the knee and absolute values are depressed.

## Crossed line × protocol composition (`crossed_naas`)

`analysis/21`, on Naas et al. 2025 (GEO GSE277968; brain organoids, eight lines ×
four protocols). **No reference atlas and no scoring run are involved**: this is
the fraction of each organoid's cells carrying the label of its protocol's own
target region, on the authors' annotation.

| file | what it holds |
|---|---|
| `sample_annotation_counts.csv` | cells per organoid sample × annotation, with line, protocol, organoid, 10x channel and block. Everything else is derived from this |
| `on_target_by_organoid.csv`, `on_target_by_line_protocol.csv` | the on-target percentages |
| `crossed_fit_summary.csv` | the additive fit under three target definitions, two scales and five scopes |
| `additive_residuals.csv` | fitted and residual per line × protocol |
| `crossed_composition.md`, `fig_crossed_composition.png` | the report and its figure |

The summary table was extracted from the deposited Seurat object with
`scripts/extract_seurat_metadata.py`; the object itself is not committed.
**Read the residual against the experiment-level noise, which stands on four
differences from one line.** The 34 organoid pairs are reported and are not the
error term: two organoids from one differentiation are not two differentiations.

## What is not here

`results/private/` is gitignored and stays on the SCC. It holds everything
derived from the unpublished in-house TGF-beta dataset, including the direction
test. A pseudobulk centroid is still derived data; none of it belongs in a
public repository.

## `merged_seed_a` — the canonical design, bit-reproducible (11 Dec 2026)

`merged_fix_a` predates the commit that seeded the embedding (`9490687`).
`merged_seed_a` is the same design re-run after it, and was run twice:
`merged_seed_b` is **byte-identical** to it in the summary, fold, per-cell and
band tables (`scripts/check_reproducible.py`), so only one copy is kept. Against
`merged_fix_a` the largest change in any column is 0.005. Fingerprint: 21,594
reference cells, 22 types, 11 studies, 17,597 shared genes, HVG+PCA, 4,140
UMI/cell. `merged_fix_a` remains the directory the abstract's numbers were taken
from; nothing differs between the two beyond the third decimal.

## `company/` — does a score depend on what it is scored with? (11 Dec 2026)

`scripts/run_company_matrix.sh`, tabulated by `analysis/23_company_matrix.py`.
Three same-lab iPSC-AT2 datasets — A = GSE193716, B = GSE160801, C = GSE272862
— scored alone (`A`, `B`, `C`), in every pair (`AB`, `AC`, `BC`) and together
(`ABC`), all thinned to 4,100 UMI/cell. `probe/` is `ABC` at 4,140, the run that
set the depth. Each context holds the same five files as a merged run.

Start with `company_matrix.md` and `fig_company_matrix.png`. The short version:
a population's score does not depend on its company; the floor statistic has
about five points of jitter for engineered populations; and **the "fourteenfold"
cross-dataset gap this repository reported from October was a seeding bug**, not
a property of separate scoring. `GSE272862` is two libraries, one per genotype,
day 194; its genotype mapping is taken from GEO's sample records and nothing in
the counts confirms it.

## `signature_cytosig_habermann/` — can a ligand library name the driver of an axis? (11 Dec 2026)

`analysis/24_signature_ranking.py`, public data only: the within-donor
`AT2 -> X` axes from Habermann et al. 2020 (GSE135893, ILD donors) ranked
against CytoSig's 43 cytokine response signatures (Jiang et al. 2021; fetched
from the authors' repository, not redistributed here). One known answer, fixed
before the run: TGF-β for the `AT2 -> KRT5-/KRT17+` axis. It ranks first of 43
in the full fit and in all five donor folds, leading the runner-up by 0.044; in
no other axis does the top signal lead by more than 0.009. That is a recovered
known answer, not a finding — it says the instrument works on this atlas.

## `signature_collectri_habermann/` — the same test with transcription-factor regulons (11 Dec 2026)

`analysis/24 --regulons`, public data only: the Habermann axes against
CollecTRI's signed TF -> target lists (Mueller-Dott et al. 2023, Zenodo
10.5281/zenodo.8192729, CC BY 4.0; not redistributed here). The pass rule was
committed before the run (`ddac5d3`): a named TF in the top ten of all TFs
tested, in every donor fold. **Neither public known answer passes.** YAP/TEAD
for `AT2 -> AT1`: best is YAP1 at rank 13 of 769 (folds 9 to 14). SMAD for
`AT2 -> KRT5-/KRT17+`: best is SMAD4 at rank 13 (folds 11 to 22). Both are in
the top 2% and neither is clear of the field; the top of each list is a small
regulon leading by almost nothing. Restricting the genes to those shared with a
second dataset moves SMAD4 to rank 6, so the verdict also depends on the gene
universe. The rule is not being moved after the fact: **the regulon library is
not a validated instrument for these two axes**, and nothing it ranks for an
unknown direction should be read as a candidate.

Not part of the test, and so not evidence for it, but recorded because a
reader will see it in the table: FOXJ1 ranks first of 769 for both ciliated
axes with a large lead, E2F4 first for proliferating cells, TP63 third for
basal, and NKX2-1 766th for `AT2 -> AT1`. The method can find a transcription
factor whose regulon is large and specific. CollecTRI's YAP and TEAD regulons
hold 6 to 25 targets, which was stated in advance as the likeliest way to fail.

## `signature_speed2_habermann/` — a measured YAP signature, and why it does not transfer (11 Dec 2026)

`analysis/24` against SPEED2's 16 measured pathway signatures (Rydenfelt et al.
2020; converted by `scripts/speed2_to_matrix.py`, not redistributed). Rule
committed before scoring (`288adf7`): the named pathway first of 16, every
donor fold. **Neither public known answer passes.** For `AT2 -> AT1` the Hippo
(YAP/TAZ activity) signature is not merely not first, it is **negative**. For
`AT2 -> KRT5-/KRT17+`, TGFb is fourth.

The reason is visible in the same table. SPEED2's YAP signature comes from
YAP/TAZ knockdowns in dividing cancer cell lines, where losing YAP stops
proliferation. It ranks first, by a wide margin, for the **proliferating
epithelial cell** axis, and cell-cycle genes sit at the 97th percentile of its
gene weights. AT1 differentiation is a cell leaving the cycle, so the signature
points the wrong way. The response was measured; it was measured in the wrong
kind of cell.

Taken with the two libraries above: a signature lookup recovered TGF-β from measured
ligand responses, and failed for YAP twice, once because the gene list was nine genes long and once because
the measured response was mostly something else. Two signals are an anecdote.
But the assumption every such lookup rests on -- that a response measured
elsewhere transfers -- held for one and visibly failed for the other.
