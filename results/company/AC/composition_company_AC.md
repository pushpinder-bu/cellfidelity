# Composition vs identity — company_AC

_Generated 2026-12-10_

_Reference: 21,594 primary cells, 22 cell types, 11 studies; target `AT2`; 19,892 shared genes; embedder `hvgpca`; depth `4100`_

## Why

A whole-culture fidelity score answers two questions at once: are the
target cells good copies, and how many of the cells are the target
type at all. A culture can score badly for either reason, and the two
call for opposite responses.

![composition](fig_composition_company_AC.png)

**Figure.** *A*: what each population's cells match in a reference
spanning every annotated primary type. *B*: distance past the
reference over all cells (grey) and over on-target cells only (blue).
A long connector means restriction moved the population a lot --
its gap was substantially composition.

## Numbers

| population                     |   n_cells |   frac_on_target |   frac_off_target |   frac_ood |   mean_target_vote |   fidelity_all |   n_spreads_all |   fidelity_on_target |   n_spreads_on_target |   n_spreads_all_sd |   n_spreads_on_target_sd |   n_folds_on_target |   null_scale_ratio | top_off_target_label   |   n_ref_cells |   n_ref_types |   n_null_studies |   n_studies_in_reference |   n_studies_too_thin |   n_target_cells |   target_per_study_min |   target_per_study_median |   target_per_study_max |   min_target_per_study | embedder   |   downsampled_to |
|:-------------------------------|----------:|-----------------:|------------------:|-----------:|-------------------:|---------------:|----------------:|---------------------:|----------------------:|-------------------:|-------------------------:|--------------------:|-------------------:|:-----------------------|--------------:|--------------:|-----------------:|-------------------------:|---------------------:|-----------------:|-----------------------:|--------------------------:|-----------------------:|-----------------------:|:-----------|-----------------:|
| primary (held out)             |   800.000 |            0.969 |             0.020 |      0.012 |              0.968 |          0.533 |           0.020 |                0.551 |                 0.004 |              0.218 |                    0.208 |                   8 |              0.441 | Secretory              |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE272862_corrected_d194_all   |   635.000 |            0.126 |             0.356 |      0.518 |              0.207 |          0.016 |           1.800 |                0.082 |                 1.092 |              0.678 |                    0.454 |                   7 |              0.441 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE272862_mutant_d194_all      |   800.000 |            0.185 |             0.351 |      0.463 |              0.318 |          0.029 |           1.608 |                0.067 |                 1.126 |              0.622 |                    0.379 |                   8 |              0.441 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE193716_iAEC2_all            |   800.000 |            0.503 |             0.239 |      0.258 |              0.570 |          0.066 |           1.287 |                0.082 |                 1.033 |              0.565 |                    0.403 |                   8 |              0.441 | Basal                  |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE193716_primary_fresh_all    |   800.000 |            0.967 |             0.015 |      0.019 |              0.976 |          0.389 |           0.141 |                0.399 |                 0.128 |              0.179 |                    0.170 |                   8 |              0.441 | Monocytes              |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |
| GSE193716_primary_cultured_all |   800.000 |            0.969 |             0.002 |      0.029 |              0.978 |          0.250 |           0.344 |                0.256 |                 0.326 |              0.256 |                    0.236 |                   8 |              0.441 | AT1                    |         21594 |            22 |                7 |                       10 |                    3 |             5625 |                    800 |                   800.000 |                    800 |                    100 | hvgpca     |             4100 |


## Reading

The held-out primary study is 97% on-target. That is the
ceiling this pipeline can give a population, and it is below 100%
because annotation is imperfect and neighbouring types overlap.
Every other row is read against it, not against 100%.

Lowest on-target fraction: **GSE272862_corrected_d194_all** at 13%, with off-target cells mostly matching `Basal`.

Restricting to on-target cells moves the engineered
populations by 0.01-0.71 spreads.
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

`composition_company_AC_cells.csv` carries one row per cell, with the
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
