# Multi-gene models (nested CV: pre-filter, scaling and tuning inside each training fold)

- n = 226, prevalence = 0.562; outer repeats = 3; pre-filter = top 3000 variance genes (per training fold)
- quick mode: False
- delta = AUC(model) - AUC(single-gene EGFR baseline), paired bootstrap 95% CI over samples

| model                      | scheme   |   fold_auc_mean |   fold_auc_sd |   pooled_auc | pooled_auc_ci   |   pooled_pr_auc |   mean_mcc |   mean_brier |   mean_genes | delta_vs_baseline                     |
|:---------------------------|:---------|----------------:|--------------:|-------------:|:----------------|----------------:|-----------:|-------------:|-------------:|:--------------------------------------|
| baseline: single gene EGFR | repeated |           0.779 |         0.062 |        0.775 | [0.708, 0.832]  |           0.77  |      0.5   |        0.186 |         1    | -                                     |
| baseline: single gene EGFR | lobo     |           0.775 |         0.041 |        0.775 | [0.709, 0.834]  |           0.765 |      0.498 |        0.186 |         1    | -                                     |
| enet                       | repeated |           0.856 |         0.051 |        0.857 | [0.801, 0.905]  |           0.857 |      0.633 |        0.153 |       868    | +0.082 [0.005, 0.154] P(better)=0.98  |
| enet                       | lobo     |           0.859 |         0.082 |        0.843 | [0.784, 0.892]  |           0.856 |      0.561 |        0.153 |       260.25 | +0.068 [-0.006, 0.140] P(better)=0.96 |
| l2                         | repeated |           0.867 |         0.049 |        0.862 | [0.805, 0.910]  |           0.862 |      0.636 |        0.147 |      3000    | +0.087 [0.013, 0.158] P(better)=0.99  |
| l2                         | lobo     |           0.875 |         0.043 |        0.859 | [0.806, 0.905]  |           0.869 |      0.639 |        0.14  |      3000    | +0.084 [0.012, 0.155] P(better)=0.99  |
| svm                        | repeated |           0.868 |         0.046 |        0.871 | [0.818, 0.916]  |           0.869 |      0.63  |        0.142 |       nan    | +0.096 [0.025, 0.164] P(better)=1.00  |
| svm                        | lobo     |           0.876 |         0.04  |        0.86  | [0.809, 0.907]  |           0.862 |      0.62  |        0.139 |       nan    | +0.085 [0.013, 0.155] P(better)=0.99  |
| rf                         | repeated |           0.849 |         0.053 |        0.845 | [0.783, 0.896]  |           0.854 |      0.602 |        0.164 |       nan    | +0.069 [-0.006, 0.138] P(better)=0.97 |
| rf                         | lobo     |           0.876 |         0.07  |        0.851 | [0.793, 0.900]  |           0.862 |      0.582 |        0.153 |       nan    | +0.076 [0.002, 0.148] P(better)=0.98  |
| gb                         | repeated |           0.856 |         0.046 |        0.859 | [0.804, 0.907]  |           0.86  |      0.58  |        0.157 |       nan    | +0.084 [0.013, 0.150] P(better)=0.99  |
| gb                         | lobo     |           0.874 |         0.047 |        0.856 | [0.802, 0.902]  |           0.866 |      0.546 |        0.157 |       nan    | +0.081 [0.006, 0.150] P(better)=0.98  |

## Gene stability: enet / repeated

- {'n_folds': 15, 'mean_signature_size': 868.0, 'mean_pairwise_jaccard': 0.2398492113875632, 'genes_in_all_folds': 3, 'genes_in_>=50%_folds': 540}

| gene         |   freq |   mean_coef_when_selected |   sign_consistency |
|:-------------|-------:|--------------------------:|-------------------:|
| ZDHHC11      |  1     |                     0.08  |                  1 |
| ATP13A4      |  1     |                     0.056 |                  1 |
| PKP2         |  1     |                    -0.076 |                  1 |
| MST1         |  0.933 |                     0.105 |                  1 |
| CECR2        |  0.933 |                     0.063 |                  1 |
| CA10         |  0.933 |                     0.055 |                  1 |
| MST1L        |  0.933 |                     0.051 |                  1 |
| DHDH         |  0.933 |                     0.034 |                  1 |
| TFF1         |  0.933 |                    -0.023 |                  1 |
| DUSP4        |  0.933 |                    -0.031 |                  1 |
| MUC4         |  0.933 |                    -0.077 |                  1 |
| TACR3        |  0.867 |                     0.094 |                  1 |
| Dbpht2       |  0.867 |                     0.081 |                  1 |
| CNTF         |  0.867 |                     0.069 |                  1 |
| GBP6         |  0.867 |                     0.068 |                  1 |
| LOC284294    |  0.867 |                     0.067 |                  1 |
| LINC01088    |  0.867 |                     0.066 |                  1 |
| SALL4        |  0.867 |                     0.066 |                  1 |
| LHFPL3-AS1   |  0.867 |                     0.064 |                  1 |
| CD1E         |  0.867 |                     0.064 |                  1 |
| LOC101928031 |  0.867 |                     0.061 |                  1 |
| LOC339568    |  0.867 |                     0.06  |                  1 |
| HOXD4        |  0.867 |                     0.059 |                  1 |
| LOC151657    |  0.867 |                     0.059 |                  1 |
| ATP6V0A4     |  0.867 |                     0.056 |                  1 |
| KIF24        |  0.867 |                     0.054 |                  1 |
| DLX6-AS1     |  0.867 |                     0.053 |                  1 |
| ADAMTSL2     |  0.867 |                     0.051 |                  1 |
| IP6K3        |  0.867 |                     0.051 |                  1 |
| M1AP         |  0.867 |                     0.048 |                  1 |

## Gene stability: enet / lobo

- {'n_folds': 4, 'mean_signature_size': 260.25, 'mean_pairwise_jaccard': 0.12092894574170221, 'genes_in_all_folds': 5, 'genes_in_>=50%_folds': 267}

| gene         |   freq |   mean_coef_when_selected |   sign_consistency |
|:-------------|-------:|--------------------------:|-------------------:|
| MST1         |   1    |                     0.136 |                  1 |
| ZDHHC11      |   1    |                     0.1   |                  1 |
| ATP13A4      |   1    |                     0.058 |                  1 |
| CECR2        |   1    |                     0.052 |                  1 |
| PKP2         |   1    |                    -0.074 |                  1 |
| CD1E         |   0.75 |                     0.081 |                  1 |
| STK31        |   0.75 |                     0.074 |                  1 |
| LINC01088    |   0.75 |                     0.07  |                  1 |
| CA10         |   0.75 |                     0.064 |                  1 |
| LHFPL3-AS1   |   0.75 |                     0.063 |                  1 |
| HAS3         |   0.75 |                     0.062 |                  1 |
| Dbpht2       |   0.75 |                     0.055 |                  1 |
| SALL4        |   0.75 |                     0.053 |                  1 |
| MST1L        |   0.75 |                     0.049 |                  1 |
| TMEM27       |   0.75 |                     0.048 |                  1 |
| TMEM63C      |   0.75 |                     0.047 |                  1 |
| NME8         |   0.75 |                     0.047 |                  1 |
| LOC105372840 |   0.75 |                     0.046 |                  1 |
| CST1         |   0.75 |                     0.042 |                  1 |
| CD1A         |   0.75 |                     0.04  |                  1 |
| LCT          |   0.75 |                     0.037 |                  1 |
| DLX6-AS1     |   0.75 |                     0.035 |                  1 |
| MUM1L1       |   0.75 |                     0.033 |                  1 |
| TMEM130      |   0.75 |                     0.033 |                  1 |
| LOC283177    |   0.75 |                     0.031 |                  1 |
| LOC101929748 |   0.75 |                     0.029 |                  1 |
| NUP210L      |   0.75 |                     0.029 |                  1 |
| GPR143       |   0.75 |                     0.028 |                  1 |
| CST2         |   0.75 |                     0.027 |                  1 |
| DHDH         |   0.75 |                     0.026 |                  1 |

Interpretation rules: a model only counts as better than the baseline if the delta CI excludes 0 under BOTH schemes; a gap between repeated and LOBO suggests batch learning.
