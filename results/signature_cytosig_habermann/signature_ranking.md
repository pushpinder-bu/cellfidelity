# Signature ranking against signature.centroid

_43 signals; joint score = ridge coefficient (alpha 10,000), marginal = Pearson r; a known answer passes in the top 3 by joint score with positive sign._

## The known answers

| kind         | direction    | expected       | best   |   rank_joint |   rank_marginal | sign   | fold_ranks   | verdict   |
|:-------------|:-------------|:---------------|:-------|-------------:|----------------:|:-------|:-------------|:----------|
| primary axis | KRT5-/KRT17+ | TGFB1 or TGFB3 | TGFB1  |            1 |               1 | +      | 1 1 1 1 1    | PASS      |

**1 of 1 passed.** The library has NOT earned a reading of anything it was not told the answer to.

## Rankings behind the test


### primary axis: AT2 -> KRT5-/KRT17+


Top eight by joint score:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| TGFB1    |   0.078 |      0.341 |            1 |               1 |
| CXCL12   |   0.034 |      0.173 |            2 |               7 |
| NO       |   0.032 |      0.212 |            3 |               2 |
| EGF      |   0.032 |      0.180 |            4 |               4 |
| IL3      |   0.028 |      0.133 |            5 |              13 |
| TGFB3    |   0.027 |      0.173 |            6 |               8 |
| CD40L    |   0.027 |      0.181 |            7 |               3 |
| BMP4     |   0.026 |      0.151 |            8 |              11 |

Bottom four:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| OSM      |  -0.005 |      0.045 |           40 |              34 |
| IL27     |  -0.006 |      0.005 |           41 |              41 |
| IFNL     |  -0.011 |     -0.040 |           42 |              42 |
| LIF      |  -0.014 |      0.010 |           43 |              40 |

## How far the top signal leads, in every direction

_A direction whose driver is in the library should show one signal clear of the rest. Compare any other row with the rows marked as known answers before reading its top hit._

| kind         | direction                      | top   |   joint |   lead_over_second | known_answer   | next_two        |
|:-------------|:-------------------------------|:------|--------:|-------------------:|:---------------|:----------------|
| primary axis | KRT5-/KRT17+                   | TGFB1 |   0.078 |              0.044 | yes            | CXCL12, NO      |
| primary axis | SCGB3A2+ SCGB1A1+              | HGF   |   0.025 |              0.009 |                | LIF, IL1B       |
| primary axis | Proliferating Epithelial Cells | IL22  |   0.032 |              0.007 |                | IL21, IL3       |
| primary axis | Transitional AT2               | IL3   |   0.036 |              0.006 |                | IL22, NO        |
| primary axis | Ciliated                       | IL10  |   0.013 |              0.004 |                | Activin A, BMP2 |
| primary axis | Differentiating Ciliated       | IL10  |   0.016 |              0.004 |                | IL6, BMP2       |
| primary axis | AT1                            | BDNF  |   0.031 |              0.002 |                | GCSF, IL10      |
| primary axis | MUC5B+                         | IL6   |   0.018 |              0.002 |                | LIF, TGFB3      |
| primary axis | SCGB3A2+                       | OSM   |   0.020 |              0.001 |                | TGFB3, IL6      |
| primary axis | Basal                          | FGF2  |   0.029 |              0.001 |                | OSM, EGF        |
