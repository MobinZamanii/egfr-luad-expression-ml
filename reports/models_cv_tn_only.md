# Multi-gene models (nested CV: pre-filter, scaling and tuning inside each training fold)

- n = 195, prevalence = 0.651; outer repeats = 3; pre-filter = top 3000 variance genes (per training fold)
- quick mode: False
- variant 'tn_only': excluded driver groups=['KRAS', 'ALK']; genes removed=0; expression-floor quantile=0.0
- delta = AUC(model) - AUC(single-gene EGFR baseline), paired bootstrap 95% CI over samples

| model                      | scheme   |   fold_auc_mean |   fold_auc_sd |   pooled_auc | pooled_auc_ci   |   pooled_pr_auc |   mean_mcc |   mean_brier |   mean_genes | delta_vs_baseline                     |
|:---------------------------|:---------|----------------:|--------------:|-------------:|:----------------|----------------:|-----------:|-------------:|-------------:|:--------------------------------------|
| baseline: single gene EGFR | repeated |           0.781 |         0.062 |        0.777 | [0.696, 0.850]  |           0.827 |      0.503 |        0.167 |        1     | -                                     |
| baseline: single gene EGFR | lobo     |           0.784 |         0.048 |        0.78  | [0.696, 0.853]  |           0.831 |      0.534 |        0.163 |        1     | -                                     |
| enet                       | repeated |           0.826 |         0.051 |        0.822 | [0.759, 0.883]  |           0.871 |      0.507 |        0.17  |      812.133 | +0.046 [-0.038, 0.132] P(better)=0.84 |
| enet                       | lobo     |           0.823 |         0.075 |        0.786 | [0.719, 0.848]  |           0.86  |      0.429 |        0.184 |     1060     | +0.005 [-0.080, 0.089] P(better)=0.53 |
| l2                         | repeated |           0.842 |         0.062 |        0.836 | [0.769, 0.896]  |           0.881 |      0.549 |        0.152 |     3000     | +0.059 [-0.027, 0.143] P(better)=0.90 |
| l2                         | lobo     |           0.835 |         0.06  |        0.807 | [0.740, 0.870]  |           0.864 |      0.454 |        0.161 |     3000     | +0.027 [-0.056, 0.110] P(better)=0.71 |

## Gene stability: enet / repeated

- {'n_folds': 15, 'mean_signature_size': 812.1333333333333, 'mean_pairwise_jaccard': 0.22470781602924228, 'genes_in_all_folds': 7, 'genes_in_>=50%_folds': 477}

| gene         |   freq |   mean_coef_when_selected |   sign_consistency |
|:-------------|-------:|--------------------------:|-------------------:|
| ZDHHC11      |  1     |                     0.077 |                  1 |
| EN2          |  1     |                     0.076 |                  1 |
| STK31        |  1     |                     0.074 |                  1 |
| CECR2        |  1     |                     0.048 |                  1 |
| LOC100288152 |  1     |                     0.045 |                  1 |
| HAS3         |  1     |                     0.044 |                  1 |
| LOC283177    |  1     |                     0.04  |                  1 |
| XDH          |  0.933 |                     0.082 |                  1 |
| TACR3        |  0.933 |                     0.081 |                  1 |
| ATP6V0A4     |  0.933 |                     0.079 |                  1 |
| LOC100506476 |  0.933 |                     0.048 |                  1 |
| LOC151657    |  0.933 |                     0.046 |                  1 |
| TMEM213      |  0.933 |                     0.044 |                  1 |
| TMEM130      |  0.933 |                     0.04  |                  1 |
| PRDM16       |  0.933 |                     0.035 |                  1 |
| ATP13A4      |  0.933 |                     0.032 |                  1 |
| MUC4         |  0.933 |                    -0.06  |                  1 |
| PKP2         |  0.933 |                    -0.074 |                  1 |
| LOC100421494 |  0.867 |                     0.087 |                  1 |
| Dbpht2       |  0.867 |                     0.083 |                  1 |
| MAGEB4       |  0.867 |                     0.074 |                  1 |
| CNTF         |  0.867 |                     0.073 |                  1 |
| EEF1A2       |  0.867 |                     0.066 |                  1 |
| LINC00445    |  0.867 |                     0.064 |                  1 |
| CD1E         |  0.867 |                     0.059 |                  1 |
| LOC401585    |  0.867 |                     0.052 |                  1 |
| SALL4        |  0.867 |                     0.05  |                  1 |
| LOC284294    |  0.867 |                     0.048 |                  1 |
| DLX6-AS1     |  0.867 |                     0.045 |                  1 |
| DHDH         |  0.867 |                     0.035 |                  1 |

## Gene stability: enet / lobo

- {'n_folds': 4, 'mean_signature_size': 1060.0, 'mean_pairwise_jaccard': 0.17778867728687098, 'genes_in_all_folds': 18, 'genes_in_>=50%_folds': 1338}

| gene         |   freq |   mean_coef_when_selected |   sign_consistency |
|:-------------|-------:|--------------------------:|-------------------:|
| ZDHHC11      |   1    |                     0.056 |                  1 |
| HAS3         |   1    |                     0.042 |                  1 |
| TMEM213      |   1    |                     0.037 |                  1 |
| MST1L        |   1    |                     0.036 |                  1 |
| PRDM16       |   1    |                     0.034 |                  1 |
| LINC01088    |   1    |                     0.032 |                  1 |
| ATP13A4      |   1    |                     0.032 |                  1 |
| CA10         |   1    |                     0.029 |                  1 |
| DHDH         |   1    |                     0.028 |                  1 |
| ALPL         |   1    |                     0.027 |                  1 |
| LCT          |   1    |                     0.023 |                  1 |
| LOC100652999 |   1    |                     0.022 |                  1 |
| LRRC31       |   1    |                     0.02  |                  1 |
| HOXD1        |   1    |                     0.017 |                  1 |
| CELF5        |   1    |                     0.008 |                  1 |
| C16orf89     |   1    |                     0.008 |                  1 |
| DUSP4        |   1    |                    -0.019 |                  1 |
| TFF1         |   1    |                    -0.027 |                  1 |
| XDH          |   0.75 |                     0.092 |                  1 |
| TACR3        |   0.75 |                     0.087 |                  1 |
| ATP6V0A4     |   0.75 |                     0.081 |                  1 |
| MAGEB4       |   0.75 |                     0.078 |                  1 |
| EN2          |   0.75 |                     0.076 |                  1 |
| LOC100421494 |   0.75 |                     0.074 |                  1 |
| CNTF         |   0.75 |                     0.067 |                  1 |
| STK31        |   0.75 |                     0.066 |                  1 |
| PSPH         |   0.75 |                     0.066 |                  1 |
| LOC401585    |   0.75 |                     0.065 |                  1 |
| EEF1A2       |   0.75 |                     0.064 |                  1 |
| LOC339568    |   0.75 |                     0.063 |                  1 |

Interpretation rules: a model only counts as better than the baseline if the delta CI excludes 0 under BOTH schemes; a gap between repeated and LOBO suggests batch learning.
