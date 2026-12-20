# cellfidelity

Calibration, replication structure and study design for engineered-cell
fidelity scores.

Comparing iPSC-derived cells to primary tissue in a single-cell embedding is
routine. Deciding whether the difference you measure is real is not. This
repository is about the second problem.

## The claim

**A fidelity score means nothing without a yardstick.**

The usual readout is a label-assignment score: the share of engineered cells
whose nearest primary neighbours carry the target label. Measured against
primary cells captured in the same experiment, that score does not separate
them. In every reference composition tested here, the best engineered
population scores *above* the worst primary one — so the number cannot answer
the question it is being asked.

Calibrating the same cells against held-out primary donors separates them
with no overlap, under every composition tested.

But no absolute fidelity percentage is a property of the cells. It moves with
a reference-assembly choice that nobody reports: how many cells per donor are
admitted for the target type versus every other type. What survives that
choice is the **ordering**, and the **separation from a primary control
scored in the same run**. That is why this code requires such a control
rather than offering one.

Three things follow, and they are the repository's actual opinions:

1. **Equal per-population caps.** This repository's own former default —
   800 cells per donor for the target type and 100 for every other — stacks
   the nearest-neighbour vote about 8:1 toward the target. That flatters every
   query population, and in the one comparison here with primary and
   engineered cells in the same capture it erased the difference between them
   entirely. Unequal caps are now refused unless you pass
   `--allow-unequal-caps`, which a cap-sensitivity run legitimately does
   (`cellfidelity.io.check_caps`).
2. **A wrong-lineage negative control, scored in the same run.** A required
   input, not an option.
3. **Report where your control landed.** A gate drawn on a control that does
   not resolve is not a measurement, and the code refuses to headline one
   (`analysis/09_identity_map.py`, `gate_verdict`).

The quantitative demonstration of the first paragraph is in preparation and
uses data that is not yet public, so the numbers are not in this repository
yet. What *is* here is the machinery, the failure record, and the public
demonstrations below.

> **Status.** Research code supporting a method in preparation. Not peer
> reviewed. The scores it produces are not comparable across different
> references, and are meaningful only beside the controls described above.

---

## 1. The problem: fidelity scores are pseudoreplicated

The cells within one differentiation share a genetic background, a batch draw
and a protocol run. They are not independent replicates of the question being
asked, which is about the *protocol*, not about one dish.

On simulated data where the engineered lines have **no biological gap at all** —
they differ from primary cells only by a batch draw, as every real
differentiation does — the two analyses disagree completely:

| test | n | p-value | verdict |
|---|---|---|---|
| naive, cells as replicates | 2,000 cells | **3.7 × 10⁻²⁶³** | "highly significant fidelity gap" |
| line-level, lines as replicates | 5 lines | 0.60 | nothing here |

The naive test is not wrong about its own question. Pooled engineered cells
genuinely do differ from the reference — every differentiation does. It is
answering *"is this dish different from primary tissue"* and reporting the
answer as if it were *"is this protocol less faithful than primary tissue"*.

`python analysis/01_pseudoreplication.py`

## 2. The fix: crossed line × cell-type designs

Every line carries one batch draw, and that draw is confounded with the
biological question. But when the **same line is differentiated to several
target cell types**, the draw is shared across all of them, so it can be
estimated and subtracted:

```
fidelity(line i, type j) = 0.5 + line_i + type_j + residual
```

A line whose iAT2 *and* iBasal *and* iEndo all score low ran a technically
different differentiation — that lands in `line_i` and says nothing about any
protocol. A line whose iAT2 alone scores low has a genuine, lineage-specific
fidelity gap — that lands in `type_j`. The other lineages from the same line are
an internal control for the batch draw, so you stop having to assume the
cross-study null covers the directions a new protocol moves in.

This only works because the scores are percentile-calibrated per cell type
first. Raw projection scores against different references are not on a common
scale and must not go into this model — the calibration is what makes the
crossed design legal.

**Checked against real crossed data, the additive form does not hold for lineage
purity.** Naas et al. (*Cell Reports* 2025) ran eight pluripotent lines through
four brain-organoid protocols. On the fraction of cells that reach the
protocol's own target, a `line + protocol` model misses by 24 percentage points
against about 4 points of experiment-to-experiment noise, with outright rank
reversals: some lines fail one protocol and succeed at the next
(`analysis/21_crossed_composition.py`, `results/crossed_naas/`). So read the
model above as a first-order description that was validated only in a simulation
sharing its assumption. **A crossed design needs at least two independent
differentiations per line × lineage**, or an interaction of that size is
indistinguishable from noise. Whether the calibrated identity score behaves the
same way is untested; that needs a reference atlas this repository does not have
for brain.

`python analysis/02_crossed_design.py` — recovers a 2.0×-batch gap in one
lineage with no false positives among three gap-free lineages, at 5 lines × 5
types. A 1.5×-batch gap is **not** detected at that size.

## 3. The calibration: a null for the axis

Scores are reported as a percentile against a null built from genuine primary
cells of the same type, from a study held out of the reference. A perfect score
means "indistinguishable from a real primary cell observed in a study the
reference has never seen" rather than an arbitrary distance threshold.

Also reported: an **off-target / out-of-distribution fraction**, the most
batch-robust of the readouts.

### Relation to scTOP

[scTOP](https://doi.org/10.1242/dev.201873) (Yampolskaya, Herriges, Ikonomou,
Kotton & Mehta, *Development* 2023) supplies an intuitive, reproducible identity
axis with no fitting and no hyperparameters. This repository is intended as a
**calibration layer on top of it, not a replacement**: scTOP gives the
coordinate, this gives the null, the uncertainty and the replication unit.

The two limitations it motivates are the ones the scTOP authors state
themselves — that scores "exhibit extreme sensitivity to small changes in the
choice of reference basis" when cell types are not sufficiently different, and
that a reference basis of labelled types must be known in advance. A
null-calibrated percentile is **one-class**: it asks only whether a cell falls
inside the cross-study distribution of genuine primary AT2, and never has to
discriminate AT2 from AT1. That is a direct answer to the stated limitation
rather than a workaround, and it is the main methodological claim here.

## Where this sits relative to published work

Fidelity scoring of engineered cells is not new, and the batch-confound framing
is the field's working consensus rather than an insight of ours.

| work | what it already does |
|---|---|
| [Werner & Gillis, PLoS Biol 2024](https://doi.org/10.1371/journal.pbio.3002912) | **per-cell-type percentile against a leave-one-study-out primary distribution** — the calibration here is not new |
| [Fujii et al., PNAS 2026](https://doi.org/10.1073/pnas.2520482123) | foundation-model fidelity scoring of in vitro cultures vs biopsies |
| [HOCA / HLOCA, Nat Genet 2025](https://doi.org/10.1038/s41588-025-02182-6) | endoderm organoid atlas incl. iPSC lung, on/off-target % and distance-to-atlas |
| [HNOCA, Nature 2024](https://doi.org/10.1038/s41586-024-08172-8) | organoid-to-primary mapping with per-cell-type presence scores |
| [scTOP, Development 2023](https://doi.org/10.1242/dev.201873) | parameter-free identity axis; explicitly used to assess engineered-cell fidelity |
| [PACNet, Stem Cell Reports 2023](https://doi.org/10.1016/j.stemcr.2023.06.008) | cross-study-comparable fidelity scoring for cell engineering |
| [kBET / scIB, Nat Methods 2022](https://doi.org/10.1038/s41592-021-01336-8) | null-based test for whether a difference exceeds batch variation |
| [Conformal scRNA-seq annotation, Bioinformatics 2025](https://doi.org/10.1093/bioinformatics/btaf521) | calibrated per-cell p-values with abstention on unseen types |
| [MIOR, Cell Organoid 2025](https://doi.org/10.26599/CO.2025.9410020) | **minimum-information reporting standard for organoid research** — provenance, QC, culture and data deposition; required by that journal from 2026 |

**The claim here is narrow, and narrower than it was.** The percentile
calibration is *not* novel — Werner & Gillis published the same construction
(per-cell-type percentile against a leave-one-study-out primary distribution)
for neural organoids in 2024. Calibrated per-cell scores also exist in better
founded form as conformal prediction (Bioinformatics 2025).

A reporting standard for organoid research now exists — MIOR (2025) covers
provenance, characterisation, QC, culture and data deposition, and is mandated
by its journal from 2026. It does **not** address how fidelity to a primary
reference should be scored, replicated or tested, nor what the unit of inference
is. What this repository offers sits alongside it rather than competing with it:
lines as replicates, the reference stated, and a cultured-primary arm.

What appears to be unoccupied is the **inferential design**: treating the
calibrated per-population fidelity score as the *response variable* in a crossed
line × lineage model that separates differentiation batch from lineage-specific
gaps, and the attendant argument that scores in this literature are
pseudoreplicated at the cell level. The calibration is the enabling measurement,
not the contribution. Full citations in `REFERENCES.md`.

## Representations

Baselines lead. Three 2026 benchmarks found single-cell foundation models no
better than, and often worse than, HVG+PCA or scVI at assigning cells to
reference types, and [VCBench](https://doi.org/10.64898/2026.06.18.733146) found
PCA+kNN beat every foundation model **on lung** specifically.

| representation | fit to data? | role |
|---|---|---|
| HVG + PCA | yes, refit per fold | headline |
| scVI | yes, refit per fold | headline |
| scTOP | no (projection onto reference basis) | headline |
| UCE | no (frozen) | comparator |
| SCimilarity | no (frozen) | comparator |

Disagreement between them is a reportable result, not a problem to tune away.

**Atlas leakage** is a live risk for the frozen models: none publishes a
cell-level training manifest, and HLCA is in CELLxGENE, so UCE and SCimilarity
may have been trained on the reference they are being scored against. The PCA,
scVI and scTOP paths are immune.

## Sixteen traps, and where each was found

The first nine were found in simulation, before touching real data — which is
the argument for having a simulator with a known answer. Traps 10-16 were found
only once real data was in the pipeline, which is the argument for not stopping
at simulation. `DESIGN.md` carries all sixteen with the evidence; the four that
change how you *use* this code are below, and three more are summarised after
them.

1. **Pseudoreplication** — the cell-level test manufactures significance (above).
2. **Embedding-fit asymmetry** — fitting a learned representation once on the
   full reference lets the held-out study shape the basis while the query does
   not, inflating query fidelity from a true 0.50 to 0.74. Refit per fold.
   Frozen embeddings are immune.
3. **Scale mismatch** — a gap specified without reference to the batch scale is
   invisible. In real terms: a maturation deficit is rarely large relative to
   protocol differences.
4. **Reference density flips the sign** — the calibrated percentile is not
   scale-free in how many reference cells each study contributes for the target
   type. Scoring gap-free lines against the study-level null gives **+0.51** at
   30 cells per study per cell type, +0.39 at 100, and **−0.17** at 200. Large
   enough to invent or erase a gap, and invisible from within a single analysis.
   Characterise the density curve per target lineage before interpreting a score.

And from real data:

5. **Score datasets on one scale, and know the scale's jitter** (trap 11).
   `harmonise` restricts the reference to the genes shared with whichever
   engineered dataset is being scored — 19,892 genes for one run, 17,649 for
   another — so separately scored datasets do not share a gene set, a null or a
   control floor. Measured on the fixed pipeline, that moves the floor statistic
   by up to five points for engineered cells, which is also how far it moves
   with a 40-UMI change in thinning depth. (An earlier version of this item said
   "fourteenfold"; that was a seeding bug, trap 12, and is withdrawn.)
   `scripts/merge_exports.py` puts everything in one run and removes the
   question.
6. **Ranks are not a depth control** (trap 10). RankPCA was about to be used as
   one. Binomial thinning (`io.downsample_to_common_depth`) is the control;
   report `downsampled_to` with every number.
7. **Seed every draw by name, never by position** (trap 12). A score once
   depended on which *other* populations shared the run — the same 2,853 cells
   gave a 21.5% band in one run and 0.5% in another, because one RNG was
   consumed in dict order. `io.stable_seed` derives seeds from names.
   Consequence: **do not rename a population between runs you intend to
   compare.** `tests/test_io.py` is the regression.

## Status

**v0.2 — validated on simulations, applied to public data.** The inferential
design was developed and checked against simulations with known ground truth,
then run on two public iPSC-derived lung datasets scored together against the
HLCA core: GSE193716 (fresh primary AT2, their cultured progeny from the same
two donors, and iAEC2, sequenced in one batch) and GSE160801 (*SFTPC* I73T
mutant and gene-corrected iAT2 at day 30 and day 113). See `data/README.md` for
accessions and `DESIGN.md` for the full record.

The crossed line x lineage design remains **unexercised on real data** — no
public dataset differentiates one line to several lung lineages with a primary
comparator for each. That is the design's main claim and it is still a
simulation result.

## What it found on real data

All four numbers below come from one run — `results/merged_fix_a`, both datasets
on a common 20,538-gene set, thinned to 4,140 UMI/cell, HLCA core reference of
21,594 cells and 22 types — and `analysis/16` recomputes every one of them from
the CSVs with the source directory printed beside it.

**The ladder: culture costs less than engineering, and both are positive.**
Within GSE193716's single batch, `cultured - fresh` is **+0.19 null-spreads**
and `iAEC2 - cultured` is **+0.70**, both 0/8 folds against. Culture accounts
for 22-34% of the total depending on the depth treatment; the engineering step
is stable to 0.06 across every run we have. Reproduced in both donors
separately, though they differ threefold (+0.11 and +0.30) because their *fresh*
baselines differ by more than the effect — one donor's fresh sample is
indistinguishable from a held-out primary and the other's is not.

**Call stability separates primary from engineered with no overlap, and needs no
threshold.** The fraction of cells whose identity call agrees in at least 6 of 8
folds: fresh primary 99.1%, cultured primary 97.9%, engineered 53.9-79.4%. It
uses no gate, no control floor and no reference to a control population, so the
seeding bug of trap 12 cannot reach it — which is why it is the readout we lead
with on the composition side.

**The cross-dataset gap this section used to report was our own bug.** Until
11 December 2026 it said that two same-lab datasets sat at 5.2% and 67-78% of
cells above the control floor when scored separately, 47% and 71-80% when scored
together, and that two thirds of the gap was therefore measurement. The
"separately" numbers came from runs made before the trap-12 seeding fix.

Re-measured on the fixed pipeline — three same-lab datasets, scored alone, in
every pair and all together, one seed, one depth (`results/company/`,
`analysis/23_company_matrix.py`):

| | iAEC2 (GSE193716) | iAT2 (GSE160801) |
|---|---|---|
| scored alone | **56.7%** | 68.2-79.1% |
| scored together | **51.8%** | 68.7-80.3% |
| *as previously reported, alone* | *5.2%* | *67-78%* |

Scoring together does not close the gap; it widens it by about five points.
What moved a number fourteenfold was a random stream shared between populations
in one run, not the choice of gene set. What the matrix does establish:

- **Company alone has no effect at all.** Where adding a dataset leaves the
  shared gene set unchanged, every score is identical to the last digit.
- **The floor statistic has about five points of jitter for engineered cells.**
  It moves that much when the shared gene set changes, and as much again when
  the thinning depth changes by 40 UMI. Differences smaller than that on this
  statistic are not readable. Primary arms move by under half a point.
- **Distance is steadier:** at most 0.06 null-spreads between any two contexts.

The two same-lab datasets still differ by 17 to 29 points when scored together,
and a third (day 194) sits at 26-34%. That is a difference between cultures, not
between runs.

**Being engineered cannot be distinguished from being in a dish without a
cultured-primary arm.** Cycling rises 62-fold with culture alone (0.26% to 16.1%
MKI67+ in the same two donors). That is a reproduction, not a finding: the
dataset's own paper (Alysandratos et al., *JCI Insight* 2023) reported 0.1%, 18%
and 66.5% of cells cycling across the same three arms, and the inverse relation
between proliferation and maturation. What is added here is that the cycling
difference *cannot* explain unmatched cells: cultured primary cycles at 16% and is still
97% matched. A damped AT2 program and a culture-format glycolysis signature are
what separate engineered from primary. Almost no published study has a
cultured-primary arm; GSE193716 does, and that is the single control this
reporting standard asks for.

## The reporting standard

[`REPORTING.md`](REPORTING.md) is the deliverable this project is actually for:
**twelve questions to ask of any paper reporting a fidelity score**, written for
the reader rather than the author, each with a stated threshold and each one a
mistake made here first. It is narrow by design —
[MIOR](https://doi.org/10.26599/CO.2025.9410020) (*Cell Organoid* 2025) already
covers provenance, QC and deposition for organoid research. MIOR says what the
cells were; this says whether the number attached to them means anything.

`analysis/19_report_card.py` grades a run against all twelve, automatically
where the outputs allow and NOT REPORTED otherwise — which counts as a failure,
because that is the reader's position.

```bash
python analysis/19_report_card.py results/merged_fix_a \
  --reference "HLCA core, healthy only (584,944 cells), ann_level_3" \
  --unit fold --n-lines 1 --n-null-studies 7 --detectable-shift "0.28-0.33" \
  --code-url github.com/pushpinder-bu/cellfidelity --seeds-pinned \
  --out results/report_card_merged_fix_a.md
```

The worked example — [`results/report_card_merged_fix_a.md`](results/report_card_merged_fix_a.md)
— grades this repository's own canonical run: **seven pass, four caution, one
fail.** It fails question 2 because the engineered arm is one line, and it is
cautioned on question 1 for the same reason. Two of the cautions are gaps in
*this pipeline's own output*: the per-study reference density and the number of
studies supplying the null are printed to the job log and never reach a table.
A standard whose author exempts himself is not a standard.

**Run the same command with no declarations at all** — the position of a reader
with only the deposited files — and the same run scores **five pass, one
caution, six not reported**. Five of the twelve questions cannot be answered
from outputs alone, however good the analysis was. That gap between 7/4/1 and
5/1/6 is the whole argument for a reporting standard: it is not a measure of
whether the work was done well, it is a measure of whether anyone else can tell.

## Reproducing the numbers

```bash
# every number above, recomputed from the result CSVs, with provenance
python analysis/16_abstract_numbers.py results/

# the power curves: reference studies plateau, lines do not
python analysis/18_power_figure.py results/ results/fig_power_calibration.png
```

`analysis/16` prints the run directory beside each figure it reports, so any
number can be traced to a CSV and a commit in one step. Scoring runs themselves
go through the SGE wrappers in `scripts/` (`run_composition.qsub`,
`run_study_count.qsub`), each of which echoes its resolved parameters, the
interpreter version and the commit into its log — an unset variable falling back
to a default in silence has cost this project three runs.

## Install and run

```bash
conda env create -f env/environment.yml
conda activate cellfidelity
pip install -e .

make test                                  # 37 tests, CPU, ~60s
python analysis/01_pseudoreplication.py    # the problem
python analysis/02_crossed_design.py       # the fix
```

On the BU SCC, create the environment under `/projectnb` rather than `$HOME` —
`env/README.md` has the specifics, plus an SGE submission script in
`scripts/run_density_qc.qsub`.

Core dependencies are numpy / scipy / scikit-learn / pandas only; `anndata` and
`matplotlib` are needed for the density QC. **Nothing in this package imports
torch.** UCE and SCimilarity embeddings are generated separately on a GPU node
and loaded as `.npy` through `embeddings.Precomputed`, which keeps a broken
foundation-model install from taking down the analysis.

### Reference density QC — run this first

```bash
python analysis/00_reference_density.py --h5ad hlca_core.h5ad --inspect
python analysis/00_reference_density.py --h5ad hlca_core.h5ad \
    --cell-type-col ann_level_3 --study-col dataset --outdir results/density_core
```

Use the **HLCA core** (584,900 cells, 14 datasets, healthy only), not the full
atlas. The extension was mapped onto the core with scArches, which removes
cross-study batch variation by construction — and cross-study batch variation is
exactly what the null is made of, so a null built from projected cells is
artificially narrow and biases toward finding gaps everywhere. The full atlas
also mixes IPF, COVID and CF tissue into the definition of "a genuine primary
cell"; if you use it, pass `--filter disease=normal`.

Always `--inspect` first. HLCA carries both the CELLxGENE CL `cell_type` and the
authors' curated `ann_level_1..5` hierarchy, and they are not interchangeable.

## Honest limitations

- The crossed line x lineage design is demonstrated on simulations only; no
  public dataset exercises it (see Status).
- **The engineered arm is n = 1 line** (one SPC2-ST-B2 differentiation) and the
  culture arm is n = 2 donors. Nothing here establishes a population-level
  estimate for either; the contrasts are estimable, the absolute gaps are not.
- The *SFTPC* genotype contrast reproduces as an estimator (+0.094 +/- 0.027,
  0/8 folds) but is **not identified** — one clone per genotype, one 10x channel
  each, so genotype is perfectly confounded with capture. Reported descriptively
  with the confound named, never with an interval.
- **Power is the binding constraint, and lines matter more than studies.**
  Measured on HLCA across AT1, AT2 and ciliated, 25 repetitions per point: the
  smallest detectable shift is **0.28-0.33 score units with five lines** and
  0.15-0.20 with twenty, while increasing the reference past about seven studies
  buys nothing — the plateau survives lifting the null-pair cap from 40 to 200,
  so it is between-study heterogeneity, not an artefact of sampling.
  `analysis/18` draws both curves. The power model assumes line-to-line variance
  equals study-to-study variance, so treat the numbers as an optimistic bound.
- The reference-density bias (trap 4) is characterised but not yet corrected.
- The line-level false-positive rate is estimated from a handful of replicate
  experiments and needs proper characterisation.
- The study-level null is bimodal when the reference has few studies.
- The scTOP adapter is implemented (`embeddings.SCTOPAdapter`); scVI is
  specified and not yet implemented, so every real-data number here is HVG+PCA
  unless it says otherwise.
- Culture's share of the gap is **not resolvable to better than 22-34%**: it
  moves ~11 points between depth treatments because thinning compresses a small
  difference more than a large one. The engineering step is stable to 0.06
  across every run. Quote engineering as a value and culture as a range.
- No perturbation prediction, by deliberate choice — see `ROADMAP.md`.

## License

MIT.
