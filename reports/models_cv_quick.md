# Multi-gene models (nested CV: pre-filter, scaling and tuning inside each training fold)

- n = 226, prevalence = 0.562; outer repeats = 3; pre-filter = top 3000 variance genes (per training fold)
- quick mode: True
- delta = AUC(model) - AUC(single-gene EGFR baseline), paired bootstrap 95% CI over samples

| model                      | scheme   |   fold_auc_mean |   fold_auc_sd |   pooled_auc | pooled_auc_ci   |   pooled_pr_auc |   mean_mcc |   mean_brier |   mean_genes | delta_vs_baseline                    |
|:---------------------------|:---------|----------------:|--------------:|-------------:|:----------------|----------------:|-----------:|-------------:|-------------:|:-------------------------------------|
| baseline: single gene EGFR | repeated |           0.779 |         0.062 |        0.775 | [0.708, 0.832]  |           0.77  |      0.5   |        0.186 |          1   | -                                    |
| baseline: single gene EGFR | lobo     |           0.775 |         0.041 |        0.775 | [0.709, 0.834]  |           0.765 |      0.498 |        0.186 |          1   | -                                    |
| enet                       | repeated |           0.855 |         0.048 |        0.855 | [0.798, 0.905]  |           0.844 |      0.62  |        0.155 |        175.8 | +0.080 [0.002, 0.152] P(better)=0.98 |
| enet                       | lobo     |           0.873 |         0.071 |        0.853 | [0.797, 0.898]  |           0.874 |      0.59  |        0.144 |        151   | +0.078 [0.002, 0.147] P(better)=0.98 |

## Gene stability: enet / repeated

- {'n_folds': 15, 'mean_signature_size': 175.8, 'mean_pairwise_jaccard': 0.19866741336518046, 'genes_in_all_folds': 3, 'genes_in_>=50%_folds': 79}

| gene         |   freq |   mean_coef_when_selected |   sign_consistency |
|:-------------|-------:|--------------------------:|-------------------:|
| ZDHHC11      |  1     |                     0.127 |                  1 |
| CECR2        |  1     |                     0.073 |                  1 |
| PKP2         |  1     |                    -0.098 |                  1 |
| MST1         |  0.933 |                     0.164 |                  1 |
| STK31        |  0.933 |                     0.091 |                  1 |
| CD1E         |  0.933 |                     0.083 |                  1 |
| CA10         |  0.933 |                     0.063 |                  1 |
| MUC4         |  0.933 |                    -0.11  |                  1 |
| PCP4         |  0.933 |                    -0.113 |                  1 |
| C11orf86     |  0.867 |                    -0.098 |                  1 |
| ATP13A4      |  0.8   |                     0.074 |                  1 |
| LOC151657    |  0.8   |                     0.066 |                  1 |
| ATP6V0A4     |  0.8   |                     0.061 |                  1 |
| MST1L        |  0.8   |                     0.06  |                  1 |
| LHFPL3-AS1   |  0.733 |                     0.07  |                  1 |
| LINC01088    |  0.733 |                     0.065 |                  1 |
| LCT          |  0.733 |                     0.057 |                  1 |
| DLX6-AS1     |  0.733 |                     0.049 |                  1 |
| HAS3         |  0.733 |                     0.044 |                  1 |
| TMEM130      |  0.733 |                     0.042 |                  1 |
| CYP24A1      |  0.733 |                    -0.044 |                  1 |
| CLDN10-AS1   |  0.733 |                    -0.083 |                  1 |
| SPRR2G       |  0.733 |                    -0.083 |                  1 |
| LOC100421494 |  0.667 |                     0.089 |                  1 |
| LOC105372840 |  0.667 |                     0.059 |                  1 |
| MUM1L1       |  0.667 |                     0.056 |                  1 |
| TMEM63C      |  0.667 |                     0.051 |                  1 |
| LOC283177    |  0.667 |                     0.05  |                  1 |
| LOC101928047 |  0.667 |                     0.044 |                  1 |
| TMEM27       |  0.667 |                     0.042 |                  1 |

## Gene stability: enet / lobo

- {'n_folds': 4, 'mean_signature_size': 151.0, 'mean_pairwise_jaccard': 0.13621156998270476, 'genes_in_all_folds': 7, 'genes_in_>=50%_folds': 141}

| gene         |   freq |   mean_coef_when_selected |   sign_consistency |
|:-------------|-------:|--------------------------:|-------------------:|
| MST1         |   1    |                     0.167 |                  1 |
| ZDHHC11      |   1    |                     0.122 |                  1 |
| STK31        |   1    |                     0.094 |                  1 |
| CA10         |   1    |                     0.057 |                  1 |
| MST1L        |   1    |                     0.03  |                  1 |
| PKP2         |   1    |                    -0.102 |                  1 |
| MUC4         |   1    |                    -0.11  |                  1 |
| CD1E         |   0.75 |                     0.113 |                  1 |
| LINC01088    |   0.75 |                     0.089 |                  1 |
| CECR2        |   0.75 |                     0.079 |                  1 |
| HAS3         |   0.75 |                     0.079 |                  1 |
| LOC151657    |   0.75 |                     0.078 |                  1 |
| ATP13A4      |   0.75 |                     0.068 |                  1 |
| LHFPL3-AS1   |   0.75 |                     0.059 |                  1 |
| TMEM63C      |   0.75 |                     0.054 |                  1 |
| TMEM27       |   0.75 |                     0.053 |                  1 |
| LOC105372840 |   0.75 |                     0.049 |                  1 |
| MUM1L1       |   0.75 |                     0.041 |                  1 |
| CD1A         |   0.75 |                     0.039 |                  1 |
| LCT          |   0.75 |                     0.037 |                  1 |
| CST1         |   0.75 |                     0.037 |                  1 |
| TMEM130      |   0.75 |                     0.032 |                  1 |
| ADAMTSL2     |   0.75 |                     0.028 |                  1 |
| DHDH         |   0.75 |                     0.024 |                  1 |
| NUP210L      |   0.75 |                     0.018 |                  1 |
| RHD          |   0.75 |                     0.013 |                  1 |
| CYP24A1      |   0.75 |                    -0.016 |                  1 |
| PRSS3        |   0.75 |                    -0.022 |                  1 |
| MAGEA11      |   0.75 |                    -0.038 |                  1 |
| CBLC         |   0.75 |                    -0.057 |                  1 |

Interpretation rules: a model only counts as better than the baseline if the delta CI excludes 0 under BOTH schemes; a gap between repeated and LOBO suggests batch learning.
