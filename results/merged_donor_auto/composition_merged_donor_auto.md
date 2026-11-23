# Composition vs identity — merged_donor_auto

_Generated 2026-11-17_

_Reference: 21,594 primary cells, 22 cell types, 11 studies; target `AT2`; 17,597 shared genes; embedder `hvgpca`; depth `4140`_

## Why

A whole-culture fidelity score answers two questions at once: are the
target cells good copies, and how many of the cells are the target
type at all. A culture can score badly for either reason, and the two
call for opposite responses.

![composition](fig_composition_merged_donor_auto.png)

**Figure.** *A*: what each population's cells match in a reference
spanning every annotated primary type. *B*: distance past the
reference over all cells (grey) and over on-target cells only (blue).
A long connector means restriction moved the population a lot --
its gap was substantially composition.

## Numbers

| population                     |   n_cells |   frac_on_target |   frac_off_target |   frac_ood |   mean_target_vote |   fidelity_all |   n_spreads_all |   fidelity_on_target |   n_spreads_on_target |   n_spreads_all_sd |   n_spreads_on_target_sd |   n_folds_on_target |   null_scale_ratio | top_off_target_label   |   n_ref_cells |   n_ref_types | embedder   |   downsampled_to |
|:-------------------------------|----------:|-----------------:|------------------:|-----------:|-------------------:|---------------:|----------------:|---------------------:|----------------------:|-------------------:|-------------------------:|--------------------:|-------------------:|:-----------------------|--------------:|--------------:|:-----------|-----------------:|
| primary (held out)             |   800.000 |            0.968 |             0.021 |      0.012 |              0.968 |          0.535 |           0.014 |                0.553 |                -0.002 |              0.223 |                    0.216 |                   8 |              0.436 | Secretory              |         21594 |            22 | hvgpca     |             4140 |
| GSE160801_mutant_d30_nan       |   800.000 |            0.493 |             0.350 |      0.158 |              0.482 |          0.095 |           0.976 |                0.136 |                 0.693 |              0.444 |                    0.338 |                   8 |              0.436 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE160801_corrected_d30_nan    |   696.000 |            0.509 |             0.264 |      0.227 |              0.540 |          0.090 |           1.006 |                0.125 |                 0.730 |              0.442 |                    0.334 |                   8 |              0.436 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE193716_iAEC2_SPC2           |   800.000 |            0.526 |             0.159 |      0.315 |              0.639 |          0.061 |           1.259 |                0.080 |                 1.019 |              0.520 |                    0.369 |                   8 |              0.436 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE160801_corrected_d113_nan   |   800.000 |            0.570 |             0.253 |      0.177 |              0.620 |          0.080 |           1.078 |                0.093 |                 0.949 |              0.461 |                    0.385 |                   8 |              0.436 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE160801_mutant_d113_nan      |   800.000 |            0.741 |             0.102 |      0.157 |              0.761 |          0.095 |           0.957 |                0.105 |                 0.846 |              0.416 |                    0.349 |                   8 |              0.436 | Basal                  |         21594 |            22 | hvgpca     |             4140 |
| GSE193716_primary_fresh_PL1    |   800.000 |            0.966 |             0.014 |      0.020 |              0.978 |          0.314 |           0.230 |                0.322 |                 0.216 |              0.203 |                    0.196 |                   8 |              0.436 | Monocytes              |         21594 |            22 | hvgpca     |             4140 |
| GSE193716_primary_fresh_PL2    |   725.000 |            0.971 |             0.015 |      0.015 |              0.977 |          0.468 |           0.065 |                0.479 |                 0.052 |              0.203 |                    0.195 |                   8 |              0.436 | Macrophages            |         21594 |            22 | hvgpca     |             4140 |
| GSE193716_primary_cultured_PL1 |   800.000 |            0.973 |             0.003 |      0.025 |              0.981 |          0.255 |           0.334 |                0.260 |                 0.324 |              0.251 |                    0.240 |                   8 |              0.436 | AT1                    |         21594 |            22 | hvgpca     |             4140 |
| GSE193716_primary_cultured_PL2 |   800.000 |            0.973 |             0.002 |      0.025 |              0.981 |          0.242 |           0.362 |                0.246 |                 0.349 |              0.262 |                    0.246 |                   8 |              0.436 | Secretory              |         21594 |            22 | hvgpca     |             4140 |


## Reading

The held-out primary study is 97% on-target. That is the
ceiling this pipeline can give a population, and it is below 100%
because annotation is imperfect and neighbouring types overlap.
Every other row is read against it, not against 100%.

Lowest on-target fraction: **GSE160801_mutant_d30_nan** at 49%, with off-target cells mostly matching `Basal`.

Restricting to on-target cells moves the engineered
populations by 0.01-0.28 spreads.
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

`composition_merged_donor_auto_cells.csv` carries one row per cell, with the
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
