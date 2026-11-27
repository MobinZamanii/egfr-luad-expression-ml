# Multi-gene models (nested CV: pre-filter, scaling and tuning inside each training fold)

- n = 226, prevalence = 0.562; outer repeats = 3; pre-filter = top 3000 variance genes (per training fold)
- quick mode: False
- variant 'autosomal': excluded driver groups=[]; genes removed=774; expression-floor quantile=0.0
- delta = AUC(model) - AUC(single-gene EGFR baseline), paired bootstrap 95% CI over samples

| model                      | scheme   |   fold_auc_mean |   fold_auc_sd |   pooled_auc | pooled_auc_ci   |   pooled_pr_auc |   mean_mcc |   mean_brier |   mean_genes | delta_vs_baseline                     |
|:---------------------------|:---------|----------------:|--------------:|-------------:|:----------------|----------------:|-----------:|-------------:|-------------:|:--------------------------------------|
| baseline: single gene EGFR | repeated |           0.779 |         0.062 |        0.775 | [0.708, 0.832]  |           0.77  |      0.5   |        0.186 |          1   | -                                     |
| baseline: single gene EGFR | lobo     |           0.775 |         0.041 |        0.775 | [0.709, 0.834]  |           0.765 |      0.498 |        0.186 |          1   | -                                     |
| enet                       | repeated |           0.853 |         0.051 |        0.851 | [0.795, 0.900]  |           0.849 |      0.609 |        0.158 |        729.2 | +0.076 [-0.001, 0.147] P(better)=0.97 |
| enet                       | lobo     |           0.858 |         0.077 |        0.849 | [0.788, 0.898]  |           0.863 |      0.623 |        0.149 |        627.5 | +0.074 [-0.000, 0.145] P(better)=0.97 |
| l2                         | repeated |           0.867 |         0.049 |        0.867 | [0.812, 0.912]  |           0.866 |      0.636 |        0.142 |       3000   | +0.092 [0.021, 0.162] P(better)=0.99  |
| l2                         | lobo     |           0.881 |         0.041 |        0.866 | [0.814, 0.910]  |           0.874 |      0.633 |        0.139 |       3000   | +0.091 [0.021, 0.160] P(better)=0.99  |

## Gene stability: enet / repeated

- {'n_folds': 15, 'mean_signature_size': 729.2, 'mean_pairwise_jaccard': 0.19121662492142377, 'genes_in_all_folds': 3, 'genes_in_>=50%_folds': 388}

| gene         |   freq |   mean_coef_when_selected |   sign_consistency |
|:-------------|-------:|--------------------------:|-------------------:|
| ZDHHC11      |  1     |                     0.089 |                  1 |
| ATP13A4      |  1     |                     0.06  |                  1 |
| PKP2         |  1     |                    -0.078 |                  1 |
| MST1         |  0.933 |                     0.118 |                  1 |
| CECR2        |  0.933 |                     0.063 |                  1 |
| CA10         |  0.933 |                     0.054 |                  1 |
| MUC4         |  0.933 |                    -0.077 |                  1 |
| STK31        |  0.867 |                     0.087 |                  1 |
| CD1E         |  0.867 |                     0.063 |                  1 |
| MST1L        |  0.867 |                     0.052 |                  1 |
| LOC105372840 |  0.867 |                     0.051 |                  1 |
| NUP210L      |  0.867 |                     0.04  |                  1 |
| LOC283177    |  0.867 |                     0.037 |                  1 |
| TFF1         |  0.867 |                    -0.023 |                  1 |
| CLDN10-AS1   |  0.867 |                    -0.068 |                  1 |
| LINC01088    |  0.8   |                     0.061 |                  1 |
| ATP6V0A4     |  0.8   |                     0.058 |                  1 |
| LOC151657    |  0.8   |                     0.056 |                  1 |
| DLX6-AS1     |  0.8   |                     0.055 |                  1 |
| TMEM63C      |  0.8   |                     0.051 |                  1 |
| IP6K3        |  0.8   |                     0.046 |                  1 |
| TMEM130      |  0.8   |                     0.044 |                  1 |
| LCT          |  0.8   |                     0.041 |                  1 |
| RHD          |  0.8   |                     0.037 |                  1 |
| SYT16        |  0.8   |                     0.035 |                  1 |
| DHDH         |  0.8   |                     0.034 |                  1 |
| SLC52A1      |  0.8   |                     0.026 |                  1 |
| DUSP4        |  0.8   |                    -0.032 |                  1 |
| CYP24A1      |  0.8   |                    -0.033 |                  1 |
| RGS20        |  0.8   |                    -0.053 |                  1 |

## Gene stability: enet / lobo

- {'n_folds': 4, 'mean_signature_size': 627.5, 'mean_pairwise_jaccard': 0.10357813382204527, 'genes_in_all_folds': 5, 'genes_in_>=50%_folds': 663}

| gene         |   freq |   mean_coef_when_selected |   sign_consistency |
|:-------------|-------:|--------------------------:|-------------------:|
| MST1         |   1    |                     0.118 |                  1 |
| ZDHHC11      |   1    |                     0.088 |                  1 |
| ATP13A4      |   1    |                     0.064 |                  1 |
| CECR2        |   1    |                     0.051 |                  1 |
| PKP2         |   1    |                    -0.058 |                  1 |
| EN2          |   0.75 |                     0.085 |                  1 |
| CD1E         |   0.75 |                     0.075 |                  1 |
| LINC01088    |   0.75 |                     0.072 |                  1 |
| LOC101928047 |   0.75 |                     0.072 |                  1 |
| LOC100421494 |   0.75 |                     0.067 |                  1 |
| STK31        |   0.75 |                     0.066 |                  1 |
| CA10         |   0.75 |                     0.059 |                  1 |
| PSORS1C1     |   0.75 |                     0.056 |                  1 |
| LHFPL3-AS1   |   0.75 |                     0.055 |                  1 |
| HAS3         |   0.75 |                     0.053 |                  1 |
| SALL4        |   0.75 |                     0.053 |                  1 |
| Dbpht2       |   0.75 |                     0.052 |                  1 |
| NME8         |   0.75 |                     0.051 |                  1 |
| NYAP2        |   0.75 |                     0.047 |                  1 |
| MST1L        |   0.75 |                     0.046 |                  1 |
| HOXD4        |   0.75 |                     0.045 |                  1 |
| LOC105372840 |   0.75 |                     0.043 |                  1 |
| LOC151657    |   0.75 |                     0.043 |                  1 |
| DLX6-AS1     |   0.75 |                     0.042 |                  1 |
| TMEM63C      |   0.75 |                     0.039 |                  1 |
| CST1         |   0.75 |                     0.039 |                  1 |
| CD1A         |   0.75 |                     0.037 |                  1 |
| ATOH7        |   0.75 |                     0.035 |                  1 |
| LCT          |   0.75 |                     0.035 |                  1 |
| NUP210L      |   0.75 |                     0.035 |                  1 |

Interpretation rules: a model only counts as better than the baseline if the delta CI excludes 0 under BOTH schemes; a gap between repeated and LOBO suggests batch learning.
