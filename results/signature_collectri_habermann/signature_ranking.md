# Signature ranking against CollecTRI_regulons.csv

_769 signals; joint score = ridge coefficient (alpha 10,000), marginal = Pearson r; a known answer passes in the top 10 by joint score with positive sign._

## The known answers

| kind         | direction    | expected                                 | best   |   rank_joint |   rank_marginal | sign   | fold_ranks     | verdict   |
|:-------------|:-------------|:-----------------------------------------|:-------|-------------:|----------------:|:-------|:---------------|:----------|
| primary axis | AT1          | TEAD1 or TEAD2 or TEAD4 or YAP1 or WWTR1 | YAP1   |           13 |              71 | +      | 13 9 13 11 14  | FAIL      |
| primary axis | KRT5-/KRT17+ | SMAD2 or SMAD3 or SMAD4                  | SMAD4  |           13 |               6 | +      | 16 22 20 11 19 | FAIL      |

**0 of 2 passed.** The library has NOT earned a reading of anything it was not told the answer to.

## Rankings behind the test


### primary axis: AT2 -> AT1


Top eight by joint score:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| LMX1B    |   0.032 |      0.027 |            1 |              18 |
| RARG     |   0.029 |      0.042 |            2 |               1 |
| KLF5     |   0.026 |      0.038 |            3 |               2 |
| PAX7     |   0.026 |      0.038 |            4 |               3 |
| NFAT5    |   0.026 |      0.021 |            5 |              31 |
| RXRB     |   0.024 |      0.032 |            6 |               9 |
| SRF      |   0.023 |      0.032 |            7 |              11 |
| SMAD2    |   0.022 |      0.036 |            8 |               4 |

Bottom four:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| NKX2-1   |  -0.039 |     -0.046 |          766 |             765 |
| KLF9     |  -0.041 |     -0.041 |          767 |             763 |
| ZBTB4    |  -0.062 |     -0.072 |          768 |             768 |
| MYC      |  -0.091 |     -0.097 |          769 |             769 |

### primary axis: AT2 -> KRT5-/KRT17+


Top eight by joint score:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| TP53     |   0.049 |      0.089 |            1 |               3 |
| YAP1     |   0.042 |      0.049 |            2 |              46 |
| HOXD3    |   0.042 |      0.064 |            3 |              20 |
| FOXP2    |   0.039 |      0.049 |            4 |              45 |
| SRF      |   0.038 |      0.076 |            5 |              10 |
| TWIST2   |   0.037 |      0.039 |            6 |              76 |
| SOX4     |   0.032 |      0.050 |            7 |              40 |
| PIN1     |   0.031 |      0.055 |            8 |              31 |

Bottom four:

| signal   |   joint |   marginal |   rank_joint |   rank_marginal |
|:---------|--------:|-----------:|-------------:|----------------:|
| TTF1     |  -0.031 |     -0.022 |          766 |             745 |
| SNAI2    |  -0.035 |     -0.057 |          767 |             769 |
| CEBPD    |  -0.037 |     -0.019 |          768 |             742 |
| FOXF1    |  -0.046 |     -0.034 |          769 |             761 |

## How far the top signal leads, in every direction

_A direction whose driver is in the library should show one signal clear of the rest. Compare any other row with the rows marked as known answers before reading its top hit._

| kind         | direction                      | top   |   joint |   lead_over_second | known_answer   | next_two      |
|:-------------|:-------------------------------|:------|--------:|-------------------:|:---------------|:--------------|
| primary axis | Differentiating Ciliated       | FOXJ1 |   0.098 |              0.071 |                | SNAI2, FOXF1  |
| primary axis | SCGB3A2+ SCGB1A1+              | FOXF1 |   0.092 |              0.038 |                | NKX2-1, CEBPD |
| primary axis | Ciliated                       | FOXJ1 |   0.076 |              0.037 |                | FOXP2, SNAI2  |
| primary axis | Proliferating Epithelial Cells | E2F4  |   0.102 |              0.014 |                | MYC, TFDP1    |
| primary axis | MUC5B+                         | FOXF1 |   0.061 |              0.008 |                | NFKBIZ, PA2G4 |
| primary axis | KRT5-/KRT17+                   | TP53  |   0.049 |              0.007 | yes            | YAP1, HOXD3   |
| primary axis | AT1                            | LMX1B |   0.032 |              0.004 | yes            | RARG, KLF5    |
| primary axis | Basal                          | BRCA1 |   0.051 |              0.002 |                | MYC, TP63     |
| primary axis | SCGB3A2+                       | RFXAP |   0.058 |              0.002 |                | RXRG, SIN3A   |
| primary axis | Transitional AT2               | YAP1  |   0.033 |              0.001 |                | FOXP2, TCF7   |
