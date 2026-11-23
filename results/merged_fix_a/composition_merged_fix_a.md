# Composition vs identity — merged_fix_a

_Generated 2026-10-15_

_Reference: 21,594 primary cells, 22 cell types, 11 studies; target `AT2`; 17,597 shared genes; embedder `hvgpca`; depth `4140`_

## Why

A whole-culture fidelity score answers two questions at once: are the
target cells good copies, and how many of the cells are the target
type at all. A culture can score badly for either reason, and the two
call for opposite responses.

![composition](fig_composition_merged_fix_a.png)

**Figure.** *A*: what each population's cells match in a reference
spanning every annotated primary type. *B*: distance past the
reference over all cells (grey) and over on-target cells only (blue).
A long connector means restriction moved the population a lot --
its gap was substantially composition.

## Numbers

| population                     |   n_cells |   frac_on_target |   frac_off_target |   frac_ood |   mean_target_vote |   fidelity_all |   n_spreads_all |   fidelity_on_target |   n_spreads_on_target |   n_spreads_all_sd |   n_spreads_on_target_sd |   n_folds_on_target |   null_scale_ratio | top_off_target_label   |   n_ref_cells |   n_ref_types | embedder   |   downsampled_to |
|:-------------------------------|----------:|-----------------:|------------------:|-----------:|-------------------:|---------------:|----------------:|---------------------:|----------------------:|-------------------:|-------------------------:|--------------------:|-------------------:|:-----------------------|--------------:|--------------:|:-----------|-----------------:|
| primary (held out)             |   800.000 |            0.968 |             0.020 |      0.012 |              0.969 |          0.537 |           0.015 |                0.555 |                -0.002 |              0.223 |                    0.216 |                   8 |              0.438 | Secretory              |         21594 |            22 | hvgpca     |             4140 |
| GSE160801_mutant_d30_all       |   800.000 |            0.498 |             0.343 |      0.159 |              0.480 |          0.097 |           0.975 |                0.138 |                 0.686 |              0.454 |                    0.335 |                   8 |              0.438 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE160801_corrected_d30_all    |   696.000 |            0.517 |             0.260 |      0.223 |              0.540 |          0.088 |           1.022 |                0.124 |                 0.729 |              0.447 |                    0.328 |                   8 |              0.438 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE193716_iAEC2_all            |   800.000 |            0.523 |             0.161 |      0.315 |              0.641 |          0.062 |           1.251 |                0.082 |                 1.022 |              0.516 |                    0.379 |                   8 |              0.438 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE160801_corrected_d113_all   |   800.000 |            0.569 |             0.251 |      0.180 |              0.615 |          0.080 |           1.083 |                0.093 |                 0.951 |              0.465 |                    0.383 |                   8 |              0.438 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE160801_mutant_d113_all      |   800.000 |            0.726 |             0.113 |      0.162 |              0.757 |          0.095 |           0.963 |                0.106 |                 0.841 |              0.428 |                    0.346 |                   8 |              0.438 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE193716_primary_fresh_all    |   800.000 |            0.967 |             0.014 |      0.019 |              0.977 |          0.380 |           0.149 |                0.391 |                 0.135 |              0.186 |                    0.178 |                   8 |              0.438 | Monocytes              |         21594 |            22 | hvgpca     |             4140 |
| GSE193716_primary_cultured_all |   800.000 |            0.971 |             0.002 |      0.027 |              0.981 |          0.254 |           0.344 |                0.260 |                 0.327 |              0.263 |                    0.243 |                   8 |              0.438 | AT1                    |         21594 |            22 | hvgpca     |             4140 |


## Reading

The held-out primary study is 97% on-target. That is the
ceiling this pipeline can give a population, and it is below 100%
because annotation is imperfect and neighbouring types overlap.
Every other row is read against it, not against 100%.

Lowest on-target fraction: **GSE160801_mutant_d30_all** at 50%, with off-target cells mostly matching `Basal`.

Restricting to on-target cells moves the engineered
populations by 0.01-0.29 spreads.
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

`composition_merged_fix_a_cells.csv` carries one row per cell, with the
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
