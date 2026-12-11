# Composition vs identity — company_probe

_Generated 2026-12-08_

_Reference: 21,594 primary cells, 22 cell types, 11 studies; target `AT2`; 17,597 shared genes; embedder `hvgpca`; depth `4140`_

## Why

A whole-culture fidelity score answers two questions at once: are the
target cells good copies, and how many of the cells are the target
type at all. A culture can score badly for either reason, and the two
call for opposite responses.

![composition](fig_composition_company_probe.png)

**Figure.** *A*: what each population's cells match in a reference
spanning every annotated primary type. *B*: distance past the
reference over all cells (grey) and over on-target cells only (blue).
A long connector means restriction moved the population a lot --
its gap was substantially composition.

## Numbers

| population                     |   n_cells |   frac_on_target |   frac_off_target |   frac_ood |   mean_target_vote |   fidelity_all |   n_spreads_all |   fidelity_on_target |   n_spreads_on_target |   n_spreads_all_sd |   n_spreads_on_target_sd |   n_folds_on_target |   null_scale_ratio | top_off_target_label   |   n_ref_cells |   n_ref_types |   n_null_studies |   n_studies_in_reference |   n_studies_too_thin |   n_target_cells |   target_per_study_min |   target_per_study_median |   target_per_study_max |   min_target_per_study | embedder   |   downsampled_to |
|:-------------------------------|----------:|-----------------:|------------------:|-----------:|-------------------:|---------------:|----------------:|---------------------:|----------------------:|-------------------:|-------------------------:|--------------------:|-------------------:|:-----------------------|--------------:|--------------:|-----------------:|-------------------------:|---------------------:|-----------------:|-----------------------:|--------------------------:|-----------------------:|-----------------------:|:-----------|-----------------:|
| primary (held out)             |   800.000 |            0.968 |             0.021 |      0.012 |              0.968 |          0.535 |           0.014 |                0.553 |                -0.002 |              0.223 |                    0.216 |                   8 |              0.436 | Secretory              |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE272862_corrected_d194_all   |   635.000 |            0.158 |             0.281 |      0.561 |              0.254 |          0.016 |           1.764 |                0.069 |                 1.106 |              0.644 |                    0.402 |                   8 |              0.436 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE272862_mutant_d194_all      |   800.000 |            0.167 |             0.331 |      0.501 |              0.344 |          0.025 |           1.578 |                0.063 |                 1.121 |              0.597 |                    0.350 |                   8 |              0.436 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE160801_mutant_d30_all       |   800.000 |            0.503 |             0.340 |      0.157 |              0.481 |          0.096 |           0.971 |                0.136 |                 0.689 |              0.450 |                    0.334 |                   8 |              0.436 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE160801_corrected_d30_all    |   696.000 |            0.520 |             0.258 |      0.222 |              0.541 |          0.088 |           1.022 |                0.124 |                 0.728 |              0.443 |                    0.326 |                   8 |              0.436 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE193716_iAEC2_all            |   800.000 |            0.521 |             0.160 |      0.320 |              0.641 |          0.062 |           1.254 |                0.081 |                 1.022 |              0.518 |                    0.377 |                   8 |              0.436 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE160801_corrected_d113_all   |   800.000 |            0.570 |             0.249 |      0.181 |              0.615 |          0.079 |           1.084 |                0.093 |                 0.951 |              0.466 |                    0.383 |                   8 |              0.436 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE160801_mutant_d113_all      |   800.000 |            0.728 |             0.110 |      0.162 |              0.757 |          0.095 |           0.962 |                0.105 |                 0.841 |              0.429 |                    0.345 |                   8 |              0.436 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE193716_primary_fresh_all    |   800.000 |            0.967 |             0.014 |      0.020 |              0.977 |          0.380 |           0.148 |                0.390 |                 0.134 |              0.188 |                    0.179 |                   8 |              0.436 | Monocytes              |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |
| GSE193716_primary_cultured_all |   800.000 |            0.971 |             0.001 |      0.028 |              0.981 |          0.252 |           0.345 |                0.259 |                 0.327 |              0.263 |                    0.242 |                   8 |              0.436 | Secretory              |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4140 |


## Reading

The held-out primary study is 97% on-target. That is the
ceiling this pipeline can give a population, and it is below 100%
because annotation is imperfect and neighbouring types overlap.
Every other row is read against it, not against 100%.

Lowest on-target fraction: **GSE272862_corrected_d194_all** at 16%, with off-target cells mostly matching `Basal`.

Restricting to on-target cells moves the engineered
populations by 0.01-0.66 spreads.
Compare that with the differences between populations in the
same column: if restriction moves a population further than
the populations differ from each other, the whole-culture
comparison was dominated by composition.

## What this cannot do

The on-target subset is selected for being close to the target type
and then measured on how close it is, which biases it upward. The
bias cancels only in the *comparison* -- against the anchor, and
between populations -- never in the absolute number. Do not quote an
on-target fidelity on its own.

Off-target labels are only as good as the reference annotation. A
cell called `off-target: X` means its neighbours were labelled X in
this reference, not that it is an X.

## Per-cell calls

`composition_company_probe_cells.csv` carries one row per cell, with the
fraction of folds in which it was called on-target / off-target
/ OOD, a consensus call, and `null_percentile` -- where its
distance to the reference fell among the distances achieved by
genuine primary cells from an unseen study, calibrated within
each fold before averaging. Raw `mean_knn_distance` is averaged
across folds that each fit their own embedding, so it is on no
single scale; use the percentile for anything quantitative.

The held-out primary control is in the table too, as
`primary (held out)`, keyed `primary_ref:<row>` rather than by a barcode.
It is what `analysis/09_identity_map.py` draws the gate from.
Filter it out before matching back into Seurat.

To characterise the unmatched population in R:

```r
calls <- read.csv("<this file>")
calls <- calls[calls$population != "primary (held out)", ]
sc$consensus <- calls$consensus[match(colnames(sc), calls$cell_id)]
Idents(sc) <- sc$consensus
FindMarkers(sc, ident.1 = "ood", ident.2 = "on_target")
```

Restrict to `consensus_frac >= 0.75` first. A cell the reference
places differently from fold to fold is not evidence of anything,
and including it only blurs the contrast.
