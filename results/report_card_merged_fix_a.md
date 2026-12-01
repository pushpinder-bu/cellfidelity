# Fidelity report card — `merged_fix_a`

Graded against the twelve questions in [`REPORTING.md`](../REPORTING.md). 
**NOT REPORTED counts as a failure**, because that is what a reader faces.

**7 pass · 4 caution · 1 fail or not reported**

| # | Question | Verdict |
|---|---|---|
| 1 | Unit of inference | caution |
| 2 | Independent lines or differentiations | **FAIL** |
| 3 | Reference named and sized | caution |
| 4 | Studies supplying the null | pass |
| 5 | Datasets scored together | pass |
| 6 | Depth control | pass |
| 7 | Held-out primary control | pass |
| 8 | Smallest detectable shift stated | caution |
| 9 | Cultured-primary arm | pass |
| 10 | Robustness across representation and depth | pass |
| 11 | What 'no match' means | caution |
| 12 | Reproducible | pass |

---

### 1. Unit of inference — caution

Contrasts are paired within reference fold, so the reference draw is the replicate unit, not the line. Valid for 'does this estimator reproduce', not for a population-level claim about the protocol.

### 2. Independent lines or differentiations — **FAIL**

n = 1. No population-level claim is estimable. Report descriptively, with the confound named.

### 3. Reference named and sized — caution

HLCA core, healthy only (584,944 cells), ann_level_3; 21,594 cells, 22 types. **Per-study density for the target type is absent from this run's output.** Runs after `b924a72` carry it; re-run to clear this. Reference density can flip the score's sign (trap 3), so it belongs in the table.

### 4. Studies supplying the null — pass

7 studies, **declared on the command line — this run's output does not carry it**. At or above the plateau; more would not help.

### 5. Datasets scored together — pass

2 datasets (GSE160801, GSE193716) share one run: one reference of 21,594 cells, one embedding, one null, one floor.

> Shared gene set and retained-count fraction are in the merge log, not in this table — state them alongside.

### 6. Depth control — pass

Binomial thinning to 4140 UMI/cell, reference included; representation `hvgpca`.

> Thinning is not neutral: it compresses small differences more than large ones, so a *ratio* of two steps is depth-dependent even when each step is not.

### 7. Held-out primary control — pass

Lands at -0.002 null-spreads, on a scale where the other populations sit at 0.13–1.02. On-target 96.8%.

### 8. Smallest detectable shift stated — caution

0.28-0.33 null-spreads at five lines (measured, `analysis/03`). **With fewer lines than that, no effect below it is interpretable** — check it against every effect quoted from this run.

### 9. Cultured-primary arm — pass

Present: GSE193716_primary_cultured_all. The engineering step can therefore be separated from the culture step.

### 10. Robustness across representation and depth — pass

4 companion runs: depths ['20000', '4140'], representations ['hvgpca']. Disagreement between them is reported rather than minimised.

> `merged_donor_20k` — 20000 UMI, hvgpca

> `merged_donor_auto` — 4140 UMI, hvgpca

> `merged_fix_a` — 4140 UMI, hvgpca

> `merged_pooled_20k` — 20000 UMI, hvgpca

### 11. What 'no match' means — caution

An out-of-distribution fraction is reported (1.9%–31.5%). **It conflates aberrant with absent-from-the-reference and cannot be read as a defect rate** (trap 13). Report it as a named axis.

### 12. Reproducible — pass

Code at github.com/pushpinder-bu/cellfidelity; seeds pinned; result tables committed. Regenerate with `analysis/16`.

---

## The run

| population                     |   n_cells |   frac_on_target |   frac_off_target |   frac_ood |   mean_target_vote |   fidelity_all |   n_spreads_all |   fidelity_on_target |   n_spreads_on_target |   n_spreads_all_sd |   n_spreads_on_target_sd |   n_folds_on_target |   null_scale_ratio | top_off_target_label   | embedder   |   downsampled_to |
|:-------------------------------|----------:|-----------------:|------------------:|-----------:|-------------------:|---------------:|----------------:|---------------------:|----------------------:|-------------------:|-------------------------:|--------------------:|-------------------:|:-----------------------|:-----------|-----------------:|
| primary (held out)             |       800 |            0.968 |             0.02  |      0.012 |              0.969 |          0.537 |           0.015 |                0.555 |                -0.002 |              0.223 |                    0.216 |                   8 |              0.438 | Secretory              | hvgpca     |             4140 |
| GSE160801_mutant_d30_all       |       800 |            0.498 |             0.343 |      0.159 |              0.48  |          0.097 |           0.975 |                0.138 |                 0.686 |              0.454 |                    0.335 |                   8 |              0.438 | Basal                  | hvgpca     |             4140 |
| GSE160801_corrected_d30_all    |       696 |            0.517 |             0.26  |      0.223 |              0.54  |          0.088 |           1.022 |                0.124 |                 0.729 |              0.447 |                    0.328 |                   8 |              0.438 | Basal                  | hvgpca     |             4140 |
| GSE193716_iAEC2_all            |       800 |            0.523 |             0.161 |      0.315 |              0.641 |          0.062 |           1.251 |                0.082 |                 1.022 |              0.516 |                    0.379 |                   8 |              0.438 | Basal                  | hvgpca     |             4140 |
| GSE160801_corrected_d113_all   |       800 |            0.569 |             0.251 |      0.18  |              0.615 |          0.08  |           1.083 |                0.093 |                 0.951 |              0.465 |                    0.383 |                   8 |              0.438 | Basal                  | hvgpca     |             4140 |
| GSE160801_mutant_d113_all      |       800 |            0.726 |             0.112 |      0.162 |              0.757 |          0.095 |           0.963 |                0.106 |                 0.841 |              0.428 |                    0.346 |                   8 |              0.438 | Basal                  | hvgpca     |             4140 |
| GSE193716_primary_fresh_all    |       800 |            0.967 |             0.014 |      0.019 |              0.977 |          0.38  |           0.149 |                0.391 |                 0.135 |              0.186 |                    0.178 |                   8 |              0.438 | Monocytes              | hvgpca     |             4140 |
| GSE193716_primary_cultured_all |       800 |            0.971 |             0.002 |      0.027 |              0.981 |          0.254 |           0.344 |                0.26  |                 0.327 |              0.263 |                    0.243 |                   8 |              0.438 | AT1                    | hvgpca     |             4140 |

## Call stability (gate-free; held-out control excluded)

| population | % stable |
|---|---|
| GSE193716_primary_fresh_all | 99.1% |
| GSE193716_primary_cultured_all | 97.9% |
| GSE160801_mutant_d30_all | 79.4% |
| GSE160801_corrected_d30_all | 75.3% |
| GSE160801_mutant_d113_all | 74.6% |
| GSE160801_corrected_d113_all | 64.0% |
| GSE193716_iAEC2_all | 53.9% |
