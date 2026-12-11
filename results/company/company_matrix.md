# The company matrix

_Seven contexts, all thinned to 4,100 UMI/cell; shared genes with the reference: A 19,892, B 17,649, C 19,959, AB 17,597, AC 19,892, BC 17,634, ABC 17,597._

A = GSE193716, B = GSE160801, C = GSE272862. Higher is better for the first three columns of each table and worse for the last two.

## How far a score moves when nothing of substance changes

_Largest absolute change across the populations two contexts share; engineered populations only in the second block, because the primary arms barely move at all._

| comparison   | what_changed                    |   gene_difference | depth        |   n_populations |   cells above the control floor |   cells with a stable call |   cells on target |   cells matching nothing |   distance of on-target cells |
|:-------------|:--------------------------------|------------------:|:-------------|----------------:|--------------------------------:|---------------------------:|------------------:|-------------------------:|------------------------------:|
| B vs BC      | company and genes both change   |                15 | 4100 vs 4100 |               5 |                            2.59 |                       1.89 |              1.92 |                     1.23 |                          0.03 |
| AB vs BC     | company and genes both change   |                37 | 4100 vs 4100 |               5 |                            2.94 |                       7.47 |              6.77 |                     3.25 |                          0.02 |
| BC vs ABC    | company and genes both change   |                37 | 4100 vs 4100 |               7 |                            3.61 |                       7.47 |              6.77 |                     3.25 |                          0.02 |
| B vs AB      | company and genes both change   |                52 | 4100 vs 4100 |               5 |                            3.54 |                       5.57 |              5.20 |                     2.30 |                          0.03 |
| B vs ABC     | company and genes both change   |                52 | 4100 vs 4100 |               5 |                            3.54 |                       5.57 |              5.20 |                     2.30 |                          0.03 |
| C vs AC      | company and genes both change   |                67 | 4100 vs 4100 |               3 |                            2.68 |                       3.61 |              1.97 |                     0.62 |                          0.01 |
| AC vs BC     | company and genes both change   |              2258 | 4100 vs 4100 |               3 |                            4.57 |                       1.76 |              0.93 |                     2.61 |                          0.03 |
| A vs AB      | company and genes both change   |              2295 | 4100 vs 4100 |               4 |                            4.91 |                       4.07 |              1.27 |                     5.28 |                          0.02 |
| A vs ABC     | company and genes both change   |              2295 | 4100 vs 4100 |               4 |                            4.91 |                       4.07 |              1.27 |                     5.28 |                          0.02 |
| AB vs AC     | company and genes both change   |              2295 | 4100 vs 4100 |               4 |                            4.91 |                       4.07 |              1.27 |                     5.28 |                          0.02 |
| AC vs ABC    | company and genes both change   |              2295 | 4100 vs 4100 |               6 |                            4.91 |                       4.07 |              1.62 |                     5.28 |                          0.05 |
| C vs BC      | company and genes both change   |              2325 | 4100 vs 4100 |               3 |                            3.43 |                       5.37 |              1.55 |                     1.98 |                          0.04 |
| C vs ABC     | company and genes both change   |              2362 | 4100 vs 4100 |               3 |                            0.31 |                       2.59 |              3.59 |                     3.86 |                          0.06 |
| ABC vs probe | nothing but the thinning target |                 0 | 4100 vs 4140 |              10 |                            4.59 |                       4.09 |              3.81 |                     0.86 |                          0.04 |
| A vs AC      | same genes, different company   |                 0 | 4100 vs 4100 |               4 |                            0.00 |                       0.00 |              0.00 |                     0.00 |                          0.00 |
| AB vs ABC    | same genes, different company   |                 0 | 4100 vs 4100 |               8 |                            0.00 |                       0.00 |              0.00 |                     0.00 |                          0.00 |

**Engineered populations only**

| comparison   | what_changed                    |   gene_difference |   cells above the control floor |   cells with a stable call |   cells on target |   cells matching nothing |   distance of on-target cells |
|:-------------|:--------------------------------|------------------:|--------------------------------:|---------------------------:|------------------:|-------------------------:|------------------------------:|
| B vs BC      | company and genes both change   |                15 |                            2.59 |                       1.89 |              1.92 |                     1.23 |                          0.03 |
| AB vs BC     | company and genes both change   |                37 |                            2.94 |                       7.47 |              6.77 |                     3.25 |                          0.02 |
| BC vs ABC    | company and genes both change   |                37 |                            3.61 |                       7.47 |              6.77 |                     3.25 |                          0.02 |
| B vs AB      | company and genes both change   |                52 |                            3.54 |                       5.57 |              5.20 |                     2.30 |                          0.03 |
| B vs ABC     | company and genes both change   |                52 |                            3.54 |                       5.57 |              5.20 |                     2.30 |                          0.03 |
| C vs AC      | company and genes both change   |                67 |                            2.68 |                       3.61 |              1.97 |                     0.62 |                          0.01 |
| AC vs BC     | company and genes both change   |              2258 |                            4.57 |                       1.76 |              0.93 |                     2.61 |                          0.03 |
| A vs AB      | company and genes both change   |              2295 |                            4.91 |                       4.07 |              1.27 |                     5.28 |                          0.01 |
| A vs ABC     | company and genes both change   |              2295 |                            4.91 |                       4.07 |              1.27 |                     5.28 |                          0.01 |
| AB vs AC     | company and genes both change   |              2295 |                            4.91 |                       4.07 |              1.27 |                     5.28 |                          0.01 |
| AC vs ABC    | company and genes both change   |              2295 |                            4.91 |                       4.07 |              1.62 |                     5.28 |                          0.05 |
| C vs BC      | company and genes both change   |              2325 |                            3.43 |                       5.37 |              1.55 |                     1.98 |                          0.04 |
| C vs ABC     | company and genes both change   |              2362 |                            0.31 |                       2.59 |              3.59 |                     3.86 |                          0.06 |
| ABC vs probe | nothing but the thinning target |                 0 |                            4.59 |                       4.09 |              3.81 |                     0.86 |                          0.04 |
| A vs AC      | same genes, different company   |                 0 |                            0.00 |                       0.00 |              0.00 |                     0.00 |                          0.00 |
| AB vs ABC    | same genes, different company   |                 0 |                            0.00 |                       0.00 |              0.00 |                     0.00 |                          0.00 |

## Reading it

- **Company alone does nothing.** Where adding a dataset leaves the shared gene set unchanged (A vs AC, AB vs ABC), the largest change in `pct_above_control_floor` is **0.000** points. A population's score no longer depends on what else is in the run. That is the trap-12 fix, confirmed on real data.
- **Changing the gene set moves engineered populations by up to 4.9 points, and the size of the move does not track the size of the change.** Contexts whose shared gene count differs by under 100 genes: 2.6 to 3.6 points. By over 1,000 genes: 0.3 to 4.9.
- **So does 40 UMI of thinning depth:** up to 4.6 points, same cells, same genes. The floor statistic has a few points of jitter of its own for engineered populations, and the movement between contexts is no larger than that.
- **Distance is steadier.** `n_spreads_on_target` moves by at most 0.062 between any two contexts, against a fold-to-fold SD of 0.34 to 0.45.
- **Primary arms do not move.** Largest change in `pct_above_control_floor` for any primary population across its contexts: 0.40 points.

## cells above the control floor (%)

| population                 |     A |     B |     C |    AB |    AC |    BC |   ABC |   range |
|:---------------------------|------:|------:|------:|------:|------:|------:|------:|--------:|
| GSE160801_corrected_d113   | nan   |  74.4 | nan   |  77.9 | nan   |  75.0 |  77.9 |     3.5 |
| GSE160801_corrected_d30    | nan   |  68.2 | nan   |  68.7 | nan   |  70.8 |  68.7 |     2.6 |
| GSE160801_mutant_d113      | nan   |  77.6 | nan   |  78.4 | nan   |  79.2 |  78.4 |     1.6 |
| GSE160801_mutant_d30       | nan   |  79.1 | nan   |  80.3 | nan   |  80.3 |  80.3 |     1.2 |
| GSE193716_iAEC2            |  56.7 | nan   | nan   |  51.8 |  56.7 | nan   |  51.8 |     4.9 |
| GSE193716_primary_cultured |  97.9 | nan   | nan   |  97.5 |  97.9 | nan   |  97.5 |     0.4 |
| GSE193716_primary_fresh    |  98.0 | nan   | nan   |  98.2 |  98.0 | nan   |  98.2 |     0.1 |
| GSE272862_corrected_d194   | nan   | nan   |  26.0 | nan   |  28.7 |  24.1 |  25.7 |     4.6 |
| GSE272862_mutant_d194      | nan   | nan   |  33.4 | nan   |  33.1 |  30.0 |  33.6 |     3.6 |
| primary (held out)         |  94.8 |  95.0 |  94.6 |  94.8 |  94.8 |  94.9 |  94.8 |     0.4 |

## cells with a stable call (%)

| population                 |     A |     B |     C |    AB |    AC |    BC |   ABC |   range |
|:---------------------------|------:|------:|------:|------:|------:|------:|------:|--------:|
| GSE160801_corrected_d113   | nan   |  66.1 | nan   |  60.5 | nan   |  68.0 |  60.5 |     7.5 |
| GSE160801_corrected_d30    | nan   |  75.6 | nan   |  75.7 | nan   |  76.6 |  75.7 |     1.0 |
| GSE160801_mutant_d113      | nan   |  77.1 | nan   |  74.1 | nan   |  78.6 |  74.1 |     4.5 |
| GSE160801_mutant_d30       | nan   |  80.8 | nan   |  80.4 | nan   |  81.7 |  80.4 |     1.2 |
| GSE193716_iAEC2            |  52.9 | nan   | nan   |  48.9 |  52.9 | nan   |  48.9 |     4.1 |
| GSE193716_primary_cultured |  98.3 | nan   | nan   |  98.2 |  98.3 | nan   |  98.2 |     0.2 |
| GSE193716_primary_fresh    |  99.0 | nan   | nan   |  99.0 |  99.0 | nan   |  99.0 |     0.1 |
| GSE272862_corrected_d194   | nan   | nan   |  60.8 | nan   |  62.7 |  63.3 |  61.1 |     2.5 |
| GSE272862_mutant_d194      | nan   | nan   |  60.5 | nan   |  64.1 |  65.8 |  63.1 |     5.4 |
| primary (held out)         |  99.5 |  99.5 |  99.6 |  99.6 |  99.5 |  99.5 |  99.6 |     0.2 |

## cells on target (%)

| population                 |     A |     B |     C |    AB |    AC |    BC |   ABC |   range |
|:---------------------------|------:|------:|------:|------:|------:|------:|------:|--------:|
| GSE160801_corrected_d113   | nan   |  58.4 | nan   |  53.2 | nan   |  60.0 |  53.2 |     6.8 |
| GSE160801_corrected_d30    | nan   |  50.9 | nan   |  50.5 | nan   |  52.8 |  50.5 |     2.3 |
| GSE160801_mutant_d113      | nan   |  75.0 | nan   |  72.5 | nan   |  75.8 |  72.5 |     3.4 |
| GSE160801_mutant_d30       | nan   |  50.1 | nan   |  48.9 | nan   |  49.7 |  48.9 |     1.3 |
| GSE193716_iAEC2            |  50.3 | nan   | nan   |  49.0 |  50.3 | nan   |  49.0 |     1.3 |
| GSE193716_primary_cultured |  96.9 | nan   | nan   |  96.9 |  96.9 | nan   |  96.9 |     0.0 |
| GSE193716_primary_fresh    |  96.7 | nan   | nan   |  96.7 |  96.7 | nan   |  96.7 |     0.0 |
| GSE272862_corrected_d194   | nan   | nan   |  13.0 | nan   |  12.6 |  13.5 |  13.0 |     0.9 |
| GSE272862_mutant_d194      | nan   | nan   |  20.5 | nan   |  18.5 |  19.0 |  16.9 |     3.6 |
| primary (held out)         |  96.9 |  97.0 |  97.1 |  96.9 |  96.9 |  97.0 |  96.9 |     0.2 |

## cells matching nothing (%)

| population                 |     A |     B |     C |    AB |    AC |    BC |   ABC |   range |
|:---------------------------|------:|------:|------:|------:|------:|------:|------:|--------:|
| GSE160801_corrected_d113   | nan   |  15.9 | nan   |  18.2 | nan   |  14.9 |  18.2 |     3.3 |
| GSE160801_corrected_d30    | nan   |  21.9 | nan   |  22.1 | nan   |  20.7 |  22.1 |     1.4 |
| GSE160801_mutant_d113      | nan   |  14.6 | nan   |  15.8 | nan   |  13.9 |  15.8 |     1.9 |
| GSE160801_mutant_d30       | nan   |  15.7 | nan   |  16.0 | nan   |  14.4 |  16.0 |     1.6 |
| GSE193716_iAEC2            |  25.8 | nan   | nan   |  31.1 |  25.8 | nan   |  31.1 |     5.3 |
| GSE193716_primary_cultured |   2.9 | nan   | nan   |   2.9 |   2.9 | nan   |   2.9 |     0.0 |
| GSE193716_primary_fresh    |   1.9 | nan   | nan   |   1.8 |   1.9 | nan   |   1.8 |     0.0 |
| GSE272862_corrected_d194   | nan   | nan   |  52.1 | nan   |  51.8 |  53.9 |  56.0 |     4.2 |
| GSE272862_mutant_d194      | nan   | nan   |  47.0 | nan   |  46.3 |  48.9 |  50.3 |     4.0 |
| primary (held out)         |   1.2 |   1.2 |   1.1 |   1.2 |   1.2 |   1.2 |   1.2 |     0.1 |

## distance of on-target cells (null-spreads)

| population                 |       A |       B |       C |      AB |      AC |      BC |    ABC |   range |
|:---------------------------|--------:|--------:|--------:|--------:|--------:|--------:|-------:|--------:|
| GSE160801_corrected_d113   | nan     |   0.948 | nan     |   0.974 | nan     |   0.977 |  0.974 |   0.029 |
| GSE160801_corrected_d30    | nan     |   0.728 | nan     |   0.744 | nan     |   0.739 |  0.744 |   0.016 |
| GSE160801_mutant_d113      | nan     |   0.854 | nan     |   0.879 | nan     |   0.860 |  0.879 |   0.025 |
| GSE160801_mutant_d30       | nan     |   0.699 | nan     |   0.716 | nan     |   0.704 |  0.716 |   0.017 |
| GSE193716_iAEC2            |   1.033 | nan     | nan     |   1.045 |   1.033 | nan     |  1.045 |   0.012 |
| GSE193716_primary_cultured |   0.326 | nan     | nan     |   0.336 |   0.326 | nan     |  0.336 |   0.010 |
| GSE193716_primary_fresh    |   0.128 | nan     | nan     |   0.107 |   0.128 | nan     |  0.107 |   0.021 |
| GSE272862_corrected_d194   | nan     | nan     |   1.085 | nan     |   1.092 |   1.125 |  1.147 |   0.062 |
| GSE272862_mutant_d194      | nan     | nan     |   1.119 | nan     |   1.126 |   1.159 |  1.143 |   0.040 |
| primary (held out)         |   0.004 |  -0.013 |   0.001 |  -0.006 |   0.004 |  -0.008 | -0.006 |   0.017 |

## What this replaces

- `GSE193716_iAEC2`, scored alone: **56.7%** above the control floor. The figure quoted for this since October was **5.2%**, from a run made before the trap-12 fix. Across all its contexts here it is 51.8 to 56.7%.
