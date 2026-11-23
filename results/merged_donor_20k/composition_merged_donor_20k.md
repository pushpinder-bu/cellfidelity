# Composition vs identity — merged_donor_20k

_Generated 2026-11-17_

_Reference: 21,594 primary cells, 22 cell types, 11 studies; target `AT2`; 17,597 shared genes; embedder `hvgpca`; depth `20000`_

## Why

A whole-culture fidelity score answers two questions at once: are the
target cells good copies, and how many of the cells are the target
type at all. A culture can score badly for either reason, and the two
call for opposite responses.

![composition](fig_composition_merged_donor_20k.png)

**Figure.** *A*: what each population's cells match in a reference
spanning every annotated primary type. *B*: distance past the
reference over all cells (grey) and over on-target cells only (blue).
A long connector means restriction moved the population a lot --
its gap was substantially composition.

## Numbers

| population                     |   n_cells |   frac_on_target |   frac_off_target |   frac_ood |   mean_target_vote |   fidelity_all |   n_spreads_all |   fidelity_on_target |   n_spreads_on_target |   n_spreads_all_sd |   n_spreads_on_target_sd |   n_folds_on_target |   null_scale_ratio | top_off_target_label   |   n_ref_cells |   n_ref_types | embedder   |   downsampled_to |
|:-------------------------------|----------:|-----------------:|------------------:|-----------:|-------------------:|---------------:|----------------:|---------------------:|----------------------:|-------------------:|-------------------------:|--------------------:|-------------------:|:-----------------------|--------------:|--------------:|:-----------|-----------------:|
| primary (held out)             |   800.000 |            0.975 |             0.013 |      0.012 |              0.969 |          0.551 |           0.001 |                0.563 |                -0.014 |              0.253 |                    0.240 |                   8 |              0.440 | Secretory              |         21594 |            22 | hvgpca     |            20000 |
| GSE193716_iAEC2_SPC2           |   800.000 |            0.450 |             0.085 |      0.465 |              0.655 |          0.043 |           1.370 |                0.072 |                 1.066 |              0.559 |                    0.402 |                   8 |              0.440 | Basal                  |         21594 |            22 | hvgpca     |            20000 |
| GSE160801_mutant_d30_nan       |   800.000 |            0.455 |             0.348 |      0.197 |              0.468 |          0.075 |           1.090 |                0.116 |                 0.776 |              0.469 |                    0.354 |                   8 |              0.440 | Basal                  |         21594 |            22 | hvgpca     |            20000 |
| GSE160801_corrected_d30_nan    |   696.000 |            0.496 |             0.230 |      0.275 |              0.548 |          0.067 |           1.137 |                0.103 |                 0.845 |              0.478 |                    0.368 |                   8 |              0.440 | Basal                  |         21594 |            22 | hvgpca     |            20000 |
| GSE160801_corrected_d113_nan   |   800.000 |            0.566 |             0.181 |      0.253 |              0.649 |          0.063 |           1.165 |                0.078 |                 1.020 |              0.503 |                    0.399 |                   8 |              0.440 | Basal                  |         21594 |            22 | hvgpca     |            20000 |
| GSE160801_mutant_d113_nan      |   800.000 |            0.735 |             0.074 |      0.191 |              0.782 |          0.083 |           1.015 |                0.096 |                 0.899 |              0.445 |                    0.388 |                   8 |              0.440 | Basal                  |         21594 |            22 | hvgpca     |            20000 |
| GSE193716_primary_cultured_PL2 |   800.000 |            0.961 |             0.001 |      0.038 |              0.985 |          0.196 |           0.470 |                0.200 |                 0.449 |              0.291 |                    0.271 |                   8 |              0.440 | Secretory              |         21594 |            22 | hvgpca     |            20000 |
| GSE193716_primary_fresh_PL1    |   800.000 |            0.962 |             0.014 |      0.024 |              0.978 |          0.320 |           0.227 |                0.329 |                 0.213 |              0.217 |                    0.213 |                   8 |              0.440 | Monocytes              |         21594 |            22 | hvgpca     |            20000 |
| GSE193716_primary_cultured_PL1 |   800.000 |            0.962 |             0.002 |      0.036 |              0.983 |          0.204 |           0.438 |                0.210 |                 0.418 |              0.273 |                    0.258 |                   8 |              0.440 | AT1                    |         21594 |            22 | hvgpca     |            20000 |
| GSE193716_primary_fresh_PL2    |   725.000 |            0.970 |             0.015 |      0.015 |              0.976 |          0.516 |           0.017 |                0.522 |                 0.010 |              0.251 |                    0.249 |                   8 |              0.440 | Macrophages            |         21594 |            22 | hvgpca     |            20000 |


## Reading

The held-out primary study is 98% on-target. That is the
ceiling this pipeline can give a population, and it is below 100%
because annotation is imperfect and neighbouring types overlap.
Every other row is read against it, not against 100%.

Lowest on-target fraction: **GSE193716_iAEC2_SPC2** at 45%, with off-target cells mostly matching `Basal`.

Restricting to on-target cells moves the engineered
populations by 0.01-0.31 spreads.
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

`composition_merged_donor_20k_cells.csv` carries one row per cell, with the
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
