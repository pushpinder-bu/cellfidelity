# Composition vs identity — company_BC

_Generated 2026-12-10_

_Reference: 21,594 primary cells, 22 cell types, 11 studies; target `AT2`; 17,634 shared genes; embedder `hvgpca`; depth `4100`_

## Why

A whole-culture fidelity score answers two questions at once: are the
target cells good copies, and how many of the cells are the target
type at all. A culture can score badly for either reason, and the two
call for opposite responses.

![composition](fig_composition_company_BC.png)

**Figure.** *A*: what each population's cells match in a reference
spanning every annotated primary type. *B*: distance past the
reference over all cells (grey) and over on-target cells only (blue).
A long connector means restriction moved the population a lot --
its gap was substantially composition.

## Numbers

| population                   |   n_cells |   frac_on_target |   frac_off_target |   frac_ood |   mean_target_vote |   fidelity_all |   n_spreads_all |   fidelity_on_target |   n_spreads_on_target |   n_spreads_all_sd |   n_spreads_on_target_sd |   n_folds_on_target |   null_scale_ratio | top_off_target_label   |   n_ref_cells |   n_ref_types |   n_null_studies |   n_studies_in_reference |   n_studies_too_thin |   n_target_cells |   target_per_study_min |   target_per_study_median |   target_per_study_max |   min_target_per_study | embedder   |   downsampled_to |
|:-----------------------------|----------:|-----------------:|------------------:|-----------:|-------------------:|---------------:|----------------:|---------------------:|----------------------:|-------------------:|-------------------------:|--------------------:|-------------------:|:-----------------------|--------------:|--------------:|-----------------:|-------------------------:|---------------------:|-----------------:|-----------------------:|--------------------------:|-----------------------:|-----------------------:|:-----------|-----------------:|
| primary (held out)           |   800.000 |            0.970 |             0.018 |      0.012 |              0.968 |          0.544 |           0.007 |                0.561 |                -0.008 |              0.218 |                    0.210 |                   8 |              0.438 | Secretory              |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE272862_corrected_d194_all |   635.000 |            0.135 |             0.326 |      0.539 |              0.217 |          0.015 |           1.789 |                0.074 |                 1.125 |              0.658 |                    0.430 |                   8 |              0.438 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE272862_mutant_d194_all    |   800.000 |            0.190 |             0.321 |      0.489 |              0.346 |          0.026 |           1.611 |                0.064 |                 1.159 |              0.621 |                    0.384 |                   8 |              0.438 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE160801_mutant_d30_all     |   800.000 |            0.497 |             0.359 |      0.144 |              0.456 |          0.096 |           0.992 |                0.133 |                 0.704 |              0.458 |                    0.337 |                   8 |              0.438 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE160801_corrected_d30_all  |   696.000 |            0.528 |             0.265 |      0.207 |              0.528 |          0.090 |           0.999 |                0.126 |                 0.739 |              0.438 |                    0.348 |                   8 |              0.438 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE160801_corrected_d113_all |   800.000 |            0.600 |             0.251 |      0.149 |              0.602 |          0.082 |           1.094 |                0.092 |                 0.977 |              0.486 |                    0.415 |                   8 |              0.438 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE160801_mutant_d113_all    |   800.000 |            0.758 |             0.103 |      0.139 |              0.754 |          0.099 |           0.962 |                0.106 |                 0.860 |              0.441 |                    0.379 |                   8 |              0.438 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |


## Reading

The held-out primary study is 97% on-target. That is the
ceiling this pipeline can give a population, and it is below 100%
because annotation is imperfect and neighbouring types overlap.
Every other row is read against it, not against 100%.

Lowest on-target fraction: **GSE272862_corrected_d194_all** at 14%, with off-target cells mostly matching `Basal`.

Restricting to on-target cells moves the engineered
populations by 0.10-0.66 spreads.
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

`composition_company_BC_cells.csv` carries one row per cell, with the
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
