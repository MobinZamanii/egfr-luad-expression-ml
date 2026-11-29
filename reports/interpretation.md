# Interpretation of frozen models (descriptive; no model is changed by anything below)

Contribution of gene j to a sample = coef_j * z_ij (exact for a linear model). External labels are used only to describe.
A gene counts as 'reliably measured' in a cohort if fewer than 10% of its values are missing there; other genes are ignored in the statistics.
Direction agreement = share of reliably measured genes whose univariate AUC (mutant vs wild-type) is on the same side of 0.5 as the coefficient sign (chance ~50%; genes are correlated, so this is a consistency check, not a test).
contrib_gap = mean contribution in mutants minus mean contribution in wild-type (label-informed importance).

## enet_primary_zscore

### Direction replication

|          |   model_genes |   reliably_measured |   direction_agree |   direction_agree_top20 |
|:---------|--------------:|--------------------:|------------------:|------------------------:|
| GSE31210 |            82 |                  82 |             1     |                   1     |
| GSE13213 |            82 |                  60 |             0.867 |                   0.933 |
| GSE72094 |            82 |                  82 |             0.829 |                   0.75  |

### Cross-cohort concordance of gene effects

- GSE31210 vs GSE13213 (n=60 measurable genes): spearman of univariate effect (AUC-0.5): 0.85
- GSE31210 vs GSE13213: spearman of contribution gap (mutant minus wild-type): 0.794
- GSE31210 vs GSE72094 (n=82 measurable genes): spearman of univariate effect (AUC-0.5): 0.806
- GSE31210 vs GSE72094: spearman of contribution gap (mutant minus wild-type): 0.657

### Genes whose effect replicates in every external cohort (16 of 82; same sign, |AUC-0.5| >= 0.10, measurable)

|          |   coef |   auc_GSE31210 |   auc_GSE13213 |   auc_GSE72094 |
|:---------|-------:|---------------:|---------------:|---------------:|
| MUC4     | -0.194 |          0.254 |          0.317 |          0.253 |
| PNMA3    |  0.18  |          0.723 |          0.641 |          0.614 |
| CD1E     |  0.173 |          0.682 |          0.602 |          0.655 |
| PKP2     | -0.172 |          0.24  |          0.39  |          0.365 |
| ZDHHC11  |  0.123 |          0.807 |          0.716 |          0.702 |
| CBLC     | -0.088 |          0.326 |          0.309 |          0.34  |
| ADAMTSL2 |  0.058 |          0.719 |          0.677 |          0.699 |
| TMEM130  |  0.055 |          0.745 |          0.712 |          0.672 |
| ATP13A4  |  0.053 |          0.824 |          0.666 |          0.78  |
| LCT      |  0.05  |          0.772 |          0.669 |          0.72  |
| CEACAM7  |  0.023 |          0.625 |          0.602 |          0.667 |
| TPPP     |  0.02  |          0.753 |          0.705 |          0.681 |
| GPR143   |  0.019 |          0.657 |          0.686 |          0.637 |
| COL10A1  |  0.018 |          0.596 |          0.617 |          0.618 |
| HAS3     |  0.016 |          0.772 |          0.674 |          0.655 |
| TMEM27   |  0.006 |          0.756 |          0.606 |          0.708 |

### How many genes does the model need? AUC of the partial score from the k largest-|coef| genes

|   k_genes |   GSE31210 (in-sample) |   GSE13213 |   GSE72094 |
|----------:|-----------------------:|-----------:|-----------:|
|         1 |                  0.809 |      0.67  |      0.486 |
|         3 |                  0.854 |      0.739 |      0.652 |
|         5 |                  0.899 |      0.757 |      0.722 |
|        10 |                  0.954 |      0.764 |      0.789 |
|        20 |                  0.982 |      0.791 |      0.815 |
|        82 |                  0.995 |      0.821 |      0.868 |

### Top 30 genes

|            |   coef |   auc_GSE31210 |   missing_GSE31210 |   contrib_gap_GSE31210 |   auc_GSE13213 |   missing_GSE13213 |   contrib_gap_GSE13213 |   auc_GSE72094 |   missing_GSE72094 |   contrib_gap_GSE72094 | dir_agree_GSE31210   |   dir_agree_GSE13213 | dir_agree_GSE72094   |
|:-----------|-------:|---------------:|-------------------:|-----------------------:|---------------:|-------------------:|-----------------------:|---------------:|-------------------:|-----------------------:|:---------------------|---------------------:|:---------------------|
| MST1       |  0.337 |          0.809 |                  0 |                  0.354 |          0.67  |              0     |                  0.173 |          0.486 |                  0 |                  0.013 | True                 |                    1 | False                |
| PCP4       | -0.22  |          0.359 |                  0 |                  0.113 |          0.376 |              0     |                  0.098 |          0.469 |                  0 |                  0.027 | True                 |                    1 | True                 |
| MUC4       | -0.194 |          0.254 |                  0 |                  0.163 |          0.317 |              0     |                  0.11  |          0.253 |                  0 |                  0.175 | True                 |                    1 | True                 |
| EN2        |  0.184 |          0.712 |                  0 |                  0.135 |          0.521 |              0     |                  0.005 |          0.685 |                  0 |                  0.116 | True                 |                    1 | True                 |
| PNMA3      |  0.18  |          0.723 |                  0 |                  0.136 |          0.641 |              0     |                  0.092 |          0.614 |                  0 |                  0.056 | True                 |                    1 | True                 |
| CD1E       |  0.173 |          0.682 |                  0 |                  0.118 |          0.602 |              0.077 |                  0.07  |          0.655 |                  0 |                  0.089 | True                 |                    1 | True                 |
| PKP2       | -0.172 |          0.24  |                  0 |                  0.158 |          0.39  |              0     |                  0.061 |          0.365 |                  0 |                  0.084 | True                 |                    1 | True                 |
| STK31      |  0.168 |          0.725 |                  0 |                  0.129 |          0.549 |              0     |                  0.023 |          0.654 |                  0 |                  0.102 | True                 |                    1 | True                 |
| ABCB5      | -0.148 |          0.351 |                  0 |                  0.081 |        nan     |              0.991 |                  0     |          0.578 |                  0 |                 -0.04  | True                 |                  nan | False                |
| CLDN3      |  0.145 |          0.667 |                  0 |                  0.092 |          0.539 |              0     |                  0.038 |          0.624 |                  0 |                  0.058 | True                 |                    1 | True                 |
| CYP11A1    |  0.134 |          0.608 |                  0 |                  0.051 |          0.528 |              0     |                  0.005 |          0.559 |                  0 |                  0.034 | True                 |                    1 | True                 |
| ZDHHC11    |  0.123 |          0.807 |                  0 |                  0.126 |          0.716 |              0     |                  0.083 |          0.702 |                  0 |                  0.084 | True                 |                    1 | True                 |
| ALK        | -0.118 |          0.404 |                  0 |                  0.065 |          0.33  |              0.53  |                  0.045 |          0.478 |                  0 |                  0.023 | True                 |                  nan | True                 |
| VWA5B1     | -0.114 |          0.396 |                  0 |                  0.043 |          0.625 |              0.923 |                 -0.006 |          0.461 |                  0 |                  0.021 | True                 |                  nan | True                 |
| TACR3      |  0.109 |          0.614 |                  0 |                  0.044 |          0.333 |              0.812 |                 -0.025 |          0.478 |                  0 |                 -0.003 | True                 |                  nan | False                |
| C11orf86   | -0.107 |          0.305 |                  0 |                  0.074 |          0.388 |              0     |                  0.049 |          0.409 |                  0 |                  0.041 | True                 |                    1 | True                 |
| SPRR2G     | -0.107 |          0.389 |                  0 |                  0.041 |          0.447 |              0.034 |                  0.026 |          0.48  |                  0 |                  0     | True                 |                    1 | True                 |
| VSIG1      | -0.101 |          0.361 |                  0 |                  0.054 |          0.415 |              0.017 |                  0.043 |          0.51  |                  0 |                 -0.002 | True                 |                    1 | False                |
| LOC729652  |  0.1   |          0.598 |                  0 |                  0.035 |          0.689 |              0.752 |                  0.033 |          0.458 |                  0 |                 -0.015 | True                 |                  nan | False                |
| XDH        |  0.096 |          0.553 |                  0 |                  0.023 |          0.486 |              0     |                 -0.004 |          0.596 |                  0 |                  0.032 | True                 |                    0 | True                 |
| RFX4       |  0.095 |          0.637 |                  0 |                  0.05  |          0.444 |              0.923 |                 -0.012 |          0.577 |                  0 |                  0.027 | True                 |                  nan | True                 |
| MUM1L1     |  0.09  |          0.641 |                  0 |                  0.044 |          0.549 |              0     |                  0.014 |          0.459 |                  0 |                 -0.014 | True                 |                    1 | False                |
| CBLC       | -0.088 |          0.326 |                  0 |                  0.054 |          0.309 |              0     |                  0.058 |          0.34  |                  0 |                  0.04  | True                 |                    1 | True                 |
| SALL4      |  0.087 |          0.644 |                  0 |                  0.046 |          0.586 |              0     |                  0.026 |          0.586 |                  0 |                  0.022 | True                 |                    1 | True                 |
| GBP6       |  0.086 |          0.596 |                  0 |                  0.025 |          0.635 |              0     |                  0.03  |          0.568 |                  0 |                  0.017 | True                 |                    1 | True                 |
| ATP6V0A4   |  0.081 |          0.731 |                  0 |                  0.06  |          0.595 |              0     |                  0.027 |          0.573 |                  0 |                  0.021 | True                 |                    1 | True                 |
| FAM159A    |  0.081 |          0.598 |                  0 |                  0.028 |          0.626 |              0.769 |                  0.018 |          0.578 |                  0 |                  0.023 | True                 |                  nan | True                 |
| SUN3       | -0.076 |          0.387 |                  0 |                  0.029 |          0.383 |              0     |                  0.035 |          0.463 |                  0 |                  0.015 | True                 |                    1 | True                 |
| GPLD1      |  0.073 |          0.771 |                  0 |                  0.066 |          0.561 |              0.009 |                  0.015 |          0.64  |                  0 |                  0.042 | True                 |                    1 | True                 |
| ANKRD20A5P | -0.073 |          0.362 |                  0 |                  0.032 |          0.523 |              0     |                 -0.006 |          0.53  |                  0 |                 -0.006 | True                 |                    0 | False                |

### Which genes separate EGFR-mutant from the other groups in GSE31210

| EGFR-mutant vs   |   n_other |   score_gap (logit) | genes pushing towards EGFR-mut                      | genes pulling against       |
|:-----------------|----------:|--------------------:|:----------------------------------------------------|:----------------------------|
| ALK              |        11 |                3.64 | ALK(+0.48), MST1(+0.46), MUC4(+0.26), CD1E(+0.16)   | XDH(-0.10), CTXN3(-0.02)    |
| KRAS             |        20 |                3.8  | MST1(+0.39), PKP2(+0.25), PNMA3(+0.19), MUC4(+0.19) | XDH(-0.01), MAGEB4(-0.01)   |
| triple_negative  |        68 |                3.1  | MST1(+0.33), STK31(+0.14), MUC4(+0.14), EN2(+0.13)  | C8orf4(+0.00), TEX12(+0.00) |

### Which genes separate EGFR-mutant from the other groups in GSE13213

| EGFR-mutant vs   |   n_other |   score_gap (logit) | genes pushing towards EGFR-mut                           | genes pulling against          |
|:-----------------|----------:|--------------------:|:---------------------------------------------------------|:-------------------------------|
| wt/KRAS-mut      |        15 |                2.09 | C11orf86(+0.17), CD1E(+0.16), PNMA3(+0.15), VSIG1(+0.14) | VWA5B1(-0.06), PSORS1C1(-0.03) |
| wt/KRAS-wt       |        57 |                1.25 | MST1(+0.21), MUC4(+0.11), PCP4(+0.11), ZDHHC11(+0.08)    | TACR3(-0.02), CTNNA2(-0.02)    |

### Which genes separate EGFR-mutant from the other groups in GSE72094

| EGFR-mutant vs   |   n_other |   score_gap (logit) | genes pushing towards EGFR-mut                     | genes pulling against      |
|:-----------------|----------:|--------------------:|:---------------------------------------------------|:---------------------------|
| wt/KRAS-mut      |       154 |                1.77 | MUC4(+0.21), PKP2(+0.11), STK31(+0.11), EN2(+0.10) | ABCB5(-0.04), CTXN3(-0.03) |
| wt/KRAS-wt       |       241 |                1.34 | MUC4(+0.15), EN2(+0.13), STK31(+0.10), CD1E(+0.09) | ABCB5(-0.04), CTXN3(-0.02) |

## enet_exprfilt_zscore

### Direction replication

|          |   model_genes |   reliably_measured |   direction_agree |   direction_agree_top20 |
|:---------|--------------:|--------------------:|------------------:|------------------------:|
| GSE31210 |            82 |                  82 |             0.988 |                   1     |
| GSE13213 |            82 |                  76 |             0.842 |                   0.895 |
| GSE72094 |            82 |                  82 |             0.829 |                   0.85  |

### Cross-cohort concordance of gene effects

- GSE31210 vs GSE13213 (n=76 measurable genes): spearman of univariate effect (AUC-0.5): 0.813
- GSE31210 vs GSE13213: spearman of contribution gap (mutant minus wild-type): 0.653
- GSE31210 vs GSE72094 (n=82 measurable genes): spearman of univariate effect (AUC-0.5): 0.79
- GSE31210 vs GSE72094: spearman of contribution gap (mutant minus wild-type): 0.752

### Genes whose effect replicates in every external cohort (30 of 82; same sign, |AUC-0.5| >= 0.10, measurable)

|              |   coef |   auc_GSE31210 |   auc_GSE13213 |   auc_GSE72094 |
|:-------------|-------:|---------------:|---------------:|---------------:|
| EGFR         |  0.341 |          0.78  |          0.683 |          0.772 |
| CD24         |  0.287 |          0.67  |          0.634 |          0.655 |
| TNFRSF10B    | -0.184 |          0.208 |          0.393 |          0.309 |
| FAM120C      |  0.158 |          0.791 |          0.685 |          0.725 |
| FAM60A       | -0.138 |          0.262 |          0.354 |          0.302 |
| HSPB1        |  0.1   |          0.691 |          0.679 |          0.674 |
| GSR          | -0.096 |          0.322 |          0.355 |          0.378 |
| CLPTM1L      |  0.095 |          0.69  |          0.642 |          0.764 |
| KIAA0319L    |  0.086 |          0.794 |          0.629 |          0.772 |
| CD1A         |  0.075 |          0.666 |          0.622 |          0.688 |
| GOLM1        | -0.07  |          0.294 |          0.354 |          0.298 |
| MRPL42       | -0.061 |          0.342 |          0.335 |          0.283 |
| TPPP         |  0.059 |          0.753 |          0.705 |          0.681 |
| ATP8B1       | -0.053 |          0.319 |          0.355 |          0.395 |
| HAS3         |  0.051 |          0.772 |          0.674 |          0.655 |
| GUSBP11      |  0.042 |          0.586 |          0.717 |          0.67  |
| SFR1         | -0.042 |          0.359 |          0.325 |          0.387 |
| MEGF6        |  0.032 |          0.751 |          0.761 |          0.694 |
| ACSF2        |  0.032 |          0.713 |          0.688 |          0.743 |
| IGF2BP2      | -0.024 |          0.386 |          0.397 |          0.348 |
| LGALS3BP     |  0.022 |          0.649 |          0.656 |          0.7   |
| ANKRD6       |  0.022 |          0.759 |          0.63  |          0.704 |
| MRPL15       | -0.019 |          0.326 |          0.293 |          0.287 |
| TRUB2        | -0.016 |          0.38  |          0.396 |          0.367 |
| RAB11FIP3    |  0.015 |          0.738 |          0.719 |          0.7   |
| DISP1        |  0.014 |          0.74  |          0.65  |          0.7   |
| TCEA2        |  0.012 |          0.628 |          0.704 |          0.658 |
| HRH1         | -0.009 |          0.292 |          0.352 |          0.388 |
| FUCA1        |  0.003 |          0.691 |          0.648 |          0.766 |
| LOC100506098 |  0     |          0.67  |          0.658 |          0.785 |

### How many genes does the model need? AUC of the partial score from the k largest-|coef| genes

|   k_genes |   GSE31210 (in-sample) |   GSE13213 |   GSE72094 |
|----------:|-----------------------:|-----------:|-----------:|
|         1 |                  0.78  |      0.683 |      0.772 |
|         3 |                  0.889 |      0.763 |      0.766 |
|         5 |                  0.927 |      0.747 |      0.772 |
|        10 |                  0.952 |      0.789 |      0.838 |
|        20 |                  0.966 |      0.806 |      0.879 |
|        82 |                  0.981 |      0.828 |      0.903 |

### Top 30 genes

|           |   coef |   auc_GSE31210 |   missing_GSE31210 |   contrib_gap_GSE31210 |   auc_GSE13213 |   missing_GSE13213 |   contrib_gap_GSE13213 |   auc_GSE72094 |   missing_GSE72094 |   contrib_gap_GSE72094 | dir_agree_GSE31210   |   dir_agree_GSE13213 | dir_agree_GSE72094   |
|:----------|-------:|---------------:|-------------------:|-----------------------:|---------------:|-------------------:|-----------------------:|---------------:|-------------------:|-----------------------:|:---------------------|---------------------:|:---------------------|
| EGFR      |  0.341 |          0.78  |                  0 |                  0.332 |          0.683 |              0     |                  0.18  |          0.772 |                  0 |                  0.302 | True                 |                    1 | True                 |
| CD24      |  0.287 |          0.67  |                  0 |                  0.191 |          0.634 |              0     |                  0.122 |          0.655 |                  0 |                  0.133 | True                 |                    1 | True                 |
| MST1      |  0.262 |          0.809 |                  0 |                  0.276 |          0.67  |              0     |                  0.134 |          0.486 |                  0 |                  0.01  | True                 |                    1 | False                |
| TNFRSF10B | -0.184 |          0.208 |                  0 |                  0.183 |          0.393 |              0.009 |                  0.061 |          0.309 |                  0 |                  0.114 | True                 |                    1 | True                 |
| ZNF226    | -0.167 |          0.321 |                  0 |                  0.113 |          0.481 |              0     |                 -0.003 |          0.569 |                  0 |                 -0.048 | True                 |                    1 | False                |
| FAM120C   |  0.158 |          0.791 |                  0 |                  0.155 |          0.685 |              0     |                  0.103 |          0.725 |                  0 |                  0.129 | True                 |                    1 | True                 |
| NAT1      | -0.142 |          0.309 |                  0 |                  0.101 |          0.427 |              0     |                  0.039 |          0.434 |                  0 |                  0.026 | True                 |                    1 | True                 |
| FAM60A    | -0.138 |          0.262 |                  0 |                  0.115 |          0.354 |              0     |                  0.052 |          0.302 |                  0 |                  0.093 | True                 |                    1 | True                 |
| CECR2     |  0.105 |          0.793 |                  0 |                  0.102 |          0.598 |              0.598 |                  0.025 |          0.731 |                  0 |                  0.079 | True                 |                  nan | True                 |
| HSPB1     |  0.1   |          0.691 |                  0 |                  0.071 |          0.679 |              0     |                  0.069 |          0.674 |                  0 |                  0.061 | True                 |                    1 | True                 |
| GSR       | -0.096 |          0.322 |                  0 |                  0.054 |          0.355 |              0     |                  0.042 |          0.378 |                  0 |                  0.041 | True                 |                    1 | True                 |
| CLPTM1L   |  0.095 |          0.69  |                  0 |                  0.062 |          0.642 |              0     |                  0.038 |          0.764 |                  0 |                  0.089 | True                 |                    1 | True                 |
| SEMA4B    | -0.087 |          0.251 |                  0 |                  0.076 |          0.458 |              0     |                  0.02  |          0.361 |                  0 |                  0.041 | True                 |                    1 | True                 |
| KIAA0319L |  0.086 |          0.794 |                  0 |                  0.086 |          0.629 |              0     |                  0.042 |          0.772 |                  0 |                  0.082 | True                 |                    1 | True                 |
| XDH       |  0.083 |          0.553 |                  0 |                  0.02  |          0.486 |              0     |                 -0.003 |          0.596 |                  0 |                  0.028 | True                 |                    0 | True                 |
| HPN       |  0.078 |          0.708 |                  0 |                  0.058 |          0.61  |              0     |                  0.034 |          0.597 |                  0 |                  0.027 | True                 |                    1 | True                 |
| NUP210    |  0.076 |          0.543 |                  0 |                  0.012 |          0.545 |              0     |                  0.013 |          0.484 |                  0 |                 -0.002 | True                 |                    1 | False                |
| CD1A      |  0.075 |          0.666 |                  0 |                  0.044 |          0.622 |              0     |                  0.036 |          0.688 |                  0 |                  0.046 | True                 |                    1 | True                 |
| C4orf48   | -0.071 |          0.337 |                  0 |                  0.042 |          0.529 |              0     |                 -0.007 |          0.454 |                  0 |                  0.012 | True                 |                    0 | True                 |
| BAG1      | -0.071 |          0.278 |                  0 |                  0.052 |          0.455 |              0     |                  0.012 |          0.311 |                  0 |                  0.042 | True                 |                    1 | True                 |
| GOLM1     | -0.07  |          0.294 |                  0 |                  0.05  |          0.354 |              0     |                  0.036 |          0.298 |                  0 |                  0.046 | True                 |                    1 | True                 |
| MRPL42    | -0.061 |          0.342 |                  0 |                  0.037 |          0.335 |              0     |                  0.029 |          0.283 |                  0 |                  0.044 | True                 |                    1 | True                 |
| TPPP      |  0.059 |          0.753 |                  0 |                  0.051 |          0.705 |              0     |                  0.042 |          0.681 |                  0 |                  0.039 | True                 |                    1 | True                 |
| ZDHHC21   | -0.059 |          0.436 |                  0 |                  0.014 |          0.433 |              0     |                  0.015 |          0.516 |                  0 |                 -0.001 | True                 |                    1 | False                |
| CLDN3     |  0.057 |          0.667 |                  0 |                  0.036 |          0.539 |              0     |                  0.015 |          0.624 |                  0 |                  0.023 | True                 |                    1 | True                 |
| FAM3C     | -0.054 |          0.316 |                  0 |                  0.034 |          0.392 |              0     |                  0.018 |          0.443 |                  0 |                  0.013 | True                 |                    1 | True                 |
| QPRT      |  0.053 |          0.698 |                  0 |                  0.037 |          0.478 |              0     |                 -0.003 |          0.572 |                  0 |                  0.013 | True                 |                    0 | True                 |
| CCDC84    |  0.053 |          0.705 |                  0 |                  0.037 |          0.523 |              0     |                  0.008 |          0.596 |                  0 |                  0.02  | True                 |                    1 | True                 |
| ATP8B1    | -0.053 |          0.319 |                  0 |                  0.033 |          0.355 |              0     |                  0.027 |          0.395 |                  0 |                  0.018 | True                 |                    1 | True                 |
| HAS3      |  0.051 |          0.772 |                  0 |                  0.047 |          0.674 |              0     |                  0.03  |          0.655 |                  0 |                  0.018 | True                 |                    1 | True                 |

### Which genes separate EGFR-mutant from the other groups in GSE31210

| EGFR-mutant vs   |   n_other |   score_gap (logit) | genes pushing towards EGFR-mut                             | genes pulling against      |
|:-----------------|----------:|--------------------:|:-----------------------------------------------------------|:---------------------------|
| ALK              |        11 |                3.58 | CD24(+0.44), MST1(+0.36), TNFRSF10B(+0.30), ZNF226(+0.18)  | XDH(-0.09), CLPTM1L(-0.03) |
| KRAS             |        20 |                3.76 | EGFR(+0.38), MST1(+0.30), FAM120C(+0.26), TNFRSF10B(+0.23) | XDH(-0.01), SGMS1(-0.01)   |
| triple_negative  |        68 |                2.93 | EGFR(+0.36), MST1(+0.25), CD24(+0.19), TNFRSF10B(+0.15)    | BTC(-0.00), SDR16C5(-0.00) |

### Which genes separate EGFR-mutant from the other groups in GSE13213

| EGFR-mutant vs   |   n_other |   score_gap (logit) | genes pushing towards EGFR-mut                             | genes pulling against      |
|:-----------------|----------:|--------------------:|:-----------------------------------------------------------|:---------------------------|
| wt/KRAS-mut      |        15 |                2.28 | CD24(+0.28), EGFR(+0.22), FAM120C(+0.16), TNFRSF10B(+0.15) | NUP210(-0.02), FZD3(-0.02) |
| wt/KRAS-wt       |        57 |                1.38 | EGFR(+0.17), MST1(+0.16), FAM120C(+0.09), CD24(+0.08)      | ZNF226(-0.01), QPRT(-0.01) |

### Which genes separate EGFR-mutant from the other groups in GSE72094

| EGFR-mutant vs   |   n_other |   score_gap (logit) | genes pushing towards EGFR-mut                             | genes pulling against       |
|:-----------------|----------:|--------------------:|:-----------------------------------------------------------|:----------------------------|
| wt/KRAS-mut      |       154 |                2.28 | EGFR(+0.28), CD24(+0.19), TNFRSF10B(+0.17), FAM120C(+0.14) | ZNF226(-0.04), CFLAR(-0.01) |
| wt/KRAS-wt       |       241 |                1.61 | EGFR(+0.31), FAM120C(+0.12), CD24(+0.10), CLPTM1L(+0.08)   | ZNF226(-0.05), TMF1(-0.01)  |

