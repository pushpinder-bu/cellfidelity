# Signature ranking against speed2_signatures.tsv

_16 signals; joint score = ridge coefficient (alpha 10,000), marginal = Pearson r; a known answer passes in the top 1 by joint score with positive sign._

## The known answers

| kind         | direction    | expected   | best   |   rank_joint |   rank_marginal | sign   | fold_ranks     | verdict   |
|:-------------|:-------------|:-----------|:-------|-------------:|----------------:|:-------|:---------------|:----------|
| primary axis | AT1          | Hippo      | Hippo  |           12 |              12 | -      | 16 16 16 16 16 | FAIL      |
| primary axis | KRT5-/KRT17+ | TGFb       | TGFb   |            4 |               4 | +      | 4 5 4 4 5      | FAIL      |

**0 of 2 passed.** The library has NOT earned a reading of anything it was not told the answer to.

## Rankings behind the test


### primary axis: AT2 -> AT1


Top eight by joint score:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| TLR      |   0.043 |      0.080 |            1 |               2 |
| Insulin  |   0.039 |      0.073 |            2 |               3 |
| VEGF     |   0.039 |      0.085 |            3 |               1 |
| IL-1     |   0.024 |      0.069 |            4 |               4 |
| H2O2     |   0.013 |      0.034 |            5 |               6 |
| TNFa     |  -0.003 |      0.038 |            6 |               5 |
| Hypoxia  |  -0.003 |      0.014 |            7 |               7 |
| TGFb     |  -0.006 |      0.011 |            8 |               8 |

Bottom four:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| PPAR     |  -0.021 |     -0.045 |           13 |              15 |
| JAK-STAT |  -0.027 |     -0.024 |           14 |              10 |
| p53      |  -0.027 |     -0.041 |           15 |              14 |
| Wnt      |  -0.058 |     -0.107 |           16 |              16 |

### primary axis: AT2 -> KRT5-/KRT17+


Top eight by joint score:

| signal    |   joint |   marginal |   rank_joint |   rank_marginal |
|:----------|--------:|-----------:|-------------:|----------------:|
| MAPK+PI3K |   0.046 |      0.074 |            1 |               3 |
| Insulin   |   0.045 |      0.082 |            2 |               2 |
| VEGF      |   0.043 |      0.090 |            3 |               1 |
| TGFb      |   0.030 |      0.063 |            4 |               4 |
| p53       |   0.029 |      0.041 |            5 |               7 |
| IL-1      |   0.018 |      0.054 |            6 |               5 |
| H2O2      |   0.016 |      0.034 |            7 |               8 |
| TNFa      |   0.010 |      0.051 |            8 |               6 |

Bottom four:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| TLR      |  -0.016 |      0.009 |           13 |              10 |
| Hippo    |  -0.024 |     -0.056 |           14 |              14 |
| Estrogen |  -0.045 |     -0.079 |           15 |              15 |
| Wnt      |  -0.062 |     -0.121 |           16 |              16 |

## How far the top signal leads, in every direction

_A direction whose driver is in the library should show one signal clear of the rest. Compare any other row with the rows marked as known answers before reading its top hit._

| kind         | direction                      | top       |   joint |   lead_over_second | known_answer   | next_two         |
|:-------------|:-------------------------------|:----------|--------:|-------------------:|:---------------|:-----------------|
| primary axis | Proliferating Epithelial Cells | Hippo     |   0.154 |              0.108 |                | Wnt, MAPK+PI3K   |
| primary axis | MUC5B+                         | TLR       |   0.049 |              0.025 |                | Wnt, Estrogen    |
| primary axis | Transitional AT2               | p53       |   0.055 |              0.022 |                | Hippo, MAPK+PI3K |
| primary axis | Ciliated                       | TLR       |   0.015 |              0.008 |                | H2O2, PPAR       |
| primary axis | SCGB3A2+ SCGB1A1+              | Wnt       |   0.041 |              0.005 |                | TLR, Estrogen    |
| primary axis | AT1                            | TLR       |   0.043 |              0.004 | yes            | Insulin, VEGF    |
| primary axis | Basal                          | Notch     |   0.031 |              0.003 |                | Wnt, Hypoxia     |
| primary axis | Differentiating Ciliated       | TLR       |   0.013 |              0.002 |                | Wnt, PPAR        |
| primary axis | KRT5-/KRT17+                   | MAPK+PI3K |   0.046 |              0.002 | yes            | Insulin, VEGF    |
| primary axis | SCGB3A2+                       | Wnt       |   0.024 |              0.001 |                | Notch, JAK-STAT  |
