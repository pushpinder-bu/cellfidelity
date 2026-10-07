# Study-count calibration — AT1

_Generated 2026-10-07 from `/restricted/projectnb/crem-bioinfo/reference_data/HLCA/hlca_core_healthy_584944.h5ad`_

_4,860 cells, 5 studies, capped at 1,500 cells per study, studies below 100 cells dropped_

## The question

The density QC found cells-per-study is comfortable in this reference
but studies are scarce. This measures what that costs: how few studies
the null tolerates, and what effect size survives at the count each
lineage actually has.

![study-count calibration](fig_study_count_AT1.png)

**Figure.** (A) Both calibration readouts against reference study count;
0.5 is correct for each. (B) The smallest shift in score units that
5 independent lines can detect at alpha=0.05, 80% power,
bootstrapped from the empirical study-level null at each count.

## Results

|   n_studies |   rep |   cell_pc_median |   cell_pc_ks |   study_null_mean |   study_null_sd |   study_null_bimodality |   min_detectable_shift |   n_null_pairs |   shift_n3 |   shift_n5 |   shift_n10 |   shift_n20 |
|------------:|------:|-----------------:|-------------:|------------------:|----------------:|------------------------:|-----------------------:|---------------:|-----------:|-----------:|------------:|------------:|
|           3 |     2 |            0.515 |        0.073 |             0.49  |           0.179 |                   0.133 |                 nan    |              6 |    nan     |     nan    |       nan   |     nan     |
|           5 |     2 |            0.488 |        0.066 |             0.504 |           0.186 |                   0.11  |                   0.26 |             20 |      0.325 |       0.26 |         0.2 |       0.155 |


## Reading this

- `cell_pc_median` and `study_null_mean` must both sit near 0.5. Drift
  means the null is miscalibrated at that study count and no score
  computed there can be believed.
- `study_null_bimodality` is the fraction of study-level scores outside
  [0.2, 0.8]. It rises as studies are removed, because each pair reduces
  to asking which of two single batch draws landed further out.
- `shift_n3/5/10/20` is the headline: the smallest detectable shift
  with that many independent lines. A value of 0.30 means a fidelity gap
  below 0.30 score units is invisible to the design, however many cells
  are sequenced. `NaN` means nothing in the grid was detectable, which
  at low study counts is the honest answer rather than a failure.
- A calibrated population scores 0.5, so a required shift above ~0.45
  means only a near-total collapse is detectable. Read that as the
  design being underpowered, not as the cells being fine.

## At the 5 studies this lineage has

- positive control: 0.488 (want 0.5)
- study-level null mean: 0.504 (want 0.5)
- bimodality: 0.11
- **minimum detectable shift: 0.260**
