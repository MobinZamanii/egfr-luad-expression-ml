# Multi-gene models (nested CV: pre-filter, scaling and tuning inside each training fold)

- n = 195, prevalence = 0.651; outer repeats = 3; pre-filter = top 3000 variance genes (per training fold)
- quick mode: False
- variant 'tn_exprfilt': excluded driver groups=['KRAS', 'ALK']; genes removed=0; expression-floor quantile=0.5
- delta = AUC(model) - AUC(single-gene EGFR baseline), paired bootstrap 95% CI over samples

| model                      | scheme   |   fold_auc_mean |   fold_auc_sd |   pooled_auc | pooled_auc_ci   |   pooled_pr_auc |   mean_mcc |   mean_brier |   mean_genes | delta_vs_baseline                     |
|:---------------------------|:---------|----------------:|--------------:|-------------:|:----------------|----------------:|-----------:|-------------:|-------------:|:--------------------------------------|
| baseline: single gene EGFR | repeated |           0.781 |         0.062 |        0.777 | [0.696, 0.850]  |           0.827 |      0.503 |        0.167 |        1     | -                                     |
| baseline: single gene EGFR | lobo     |           0.784 |         0.048 |        0.78  | [0.696, 0.853]  |           0.831 |      0.534 |        0.163 |        1     | -                                     |
| enet                       | repeated |           0.848 |         0.07  |        0.854 | [0.790, 0.906]  |           0.9   |      0.541 |        0.153 |      302.733 | +0.077 [0.003, 0.150] P(better)=0.98  |
| enet                       | lobo     |           0.838 |         0.018 |        0.832 | [0.765, 0.891]  |           0.889 |      0.519 |        0.152 |      357     | +0.052 [-0.029, 0.132] P(better)=0.88 |
| l2                         | repeated |           0.845 |         0.072 |        0.84  | [0.773, 0.895]  |           0.902 |      0.543 |        0.155 |     3000     | +0.063 [-0.016, 0.140] P(better)=0.94 |
| l2                         | lobo     |           0.834 |         0.011 |        0.837 | [0.767, 0.892]  |           0.899 |      0.484 |        0.156 |     3000     | +0.056 [-0.026, 0.138] P(better)=0.90 |

## Gene stability: enet / repeated

- {'n_folds': 15, 'mean_signature_size': 302.73333333333335, 'mean_pairwise_jaccard': 0.1908381953570293, 'genes_in_all_folds': 7, 'genes_in_>=50%_folds': 70}

| gene      |   freq |   mean_coef_when_selected |   sign_consistency |
|:----------|-------:|--------------------------:|-------------------:|
| EGFR      |  1     |                     0.203 |                  1 |
| STK31     |  1     |                     0.078 |                  1 |
| GSAP      |  1     |                     0.077 |                  1 |
| TAPT1-AS1 |  1     |                     0.073 |                  1 |
| ZDHHC11   |  1     |                     0.072 |                  1 |
| CECR2     |  1     |                     0.062 |                  1 |
| MUC4      |  1     |                    -0.073 |                  1 |
| ASAP3     |  0.933 |                     0.138 |                  1 |
| CD24      |  0.933 |                     0.137 |                  1 |
| XDH       |  0.933 |                     0.105 |                  1 |
| MST1      |  0.933 |                     0.089 |                  1 |
| IGF2BP2   |  0.933 |                    -0.075 |                  1 |
| VSIG1     |  0.933 |                    -0.103 |                  1 |
| TCEA2     |  0.867 |                     0.084 |                  1 |
| FBXO2     |  0.867 |                     0.063 |                  1 |
| HAS3      |  0.867 |                     0.052 |                  1 |
| HPN       |  0.867 |                     0.049 |                  1 |
| HSPB1     |  0.8   |                     0.054 |                  1 |
| MMP15     |  0.8   |                     0.045 |                  1 |
| TPPP      |  0.8   |                     0.045 |                  1 |
| CD1A      |  0.8   |                     0.038 |                  1 |
| C14orf132 |  0.8   |                     0.036 |                  1 |
| FNTB      |  0.8   |                     0.031 |                  1 |
| HIP1      |  0.8   |                     0.024 |                  1 |
| MISP      |  0.8   |                    -0.036 |                  1 |
| SH2D4A    |  0.8   |                    -0.055 |                  1 |
| CST4      |  0.733 |                     0.057 |                  1 |
| MEGF6     |  0.733 |                     0.042 |                  1 |
| CLDN3     |  0.733 |                     0.04  |                  1 |
| DISP1     |  0.733 |                     0.035 |                  1 |

## Gene stability: enet / lobo

- {'n_folds': 4, 'mean_signature_size': 357.0, 'mean_pairwise_jaccard': 0.11994945660750111, 'genes_in_all_folds': 14, 'genes_in_>=50%_folds': 318}

| gene       |   freq |   mean_coef_when_selected |   sign_consistency |
|:-----------|-------:|--------------------------:|-------------------:|
| EGFR       |   1    |                     0.187 |                  1 |
| CD24       |   1    |                     0.116 |                  1 |
| MST1       |   1    |                     0.102 |                  1 |
| ASAP3      |   1    |                     0.101 |                  1 |
| GSAP       |   1    |                     0.07  |                  1 |
| STK31      |   1    |                     0.068 |                  1 |
| ZDHHC11    |   1    |                     0.062 |                  1 |
| TAPT1-AS1  |   1    |                     0.059 |                  1 |
| HSPB1      |   1    |                     0.044 |                  1 |
| CECR2      |   1    |                     0.041 |                  1 |
| MEGF6      |   1    |                     0.018 |                  1 |
| CRACR2A    |   1    |                    -0.019 |                  1 |
| GOLM1      |   1    |                    -0.045 |                  1 |
| VSIG1      |   1    |                    -0.095 |                  1 |
| XDH        |   0.75 |                     0.107 |                  1 |
| TCEA2      |   0.75 |                     0.086 |                  1 |
| FBXO2      |   0.75 |                     0.076 |                  1 |
| CST4       |   0.75 |                     0.075 |                  1 |
| TPPP       |   0.75 |                     0.06  |                  1 |
| HPN        |   0.75 |                     0.056 |                  1 |
| HAS3       |   0.75 |                     0.048 |                  1 |
| CCDC18-AS1 |   0.75 |                     0.048 |                  1 |
| CD1A       |   0.75 |                     0.044 |                  1 |
| MMP15      |   0.75 |                     0.042 |                  1 |
| RPS6KA5    |   0.75 |                     0.041 |                  1 |
| DISP1      |   0.75 |                     0.039 |                  1 |
| SLC44A3    |   0.75 |                     0.037 |                  1 |
| ATP9A      |   0.75 |                     0.035 |                  1 |
| RAB11FIP3  |   0.75 |                     0.032 |                  1 |
| ABCC3      |   0.75 |                     0.031 |                  1 |

Interpretation rules: a model only counts as better than the baseline if the delta CI excludes 0 under BOTH schemes; a gap between repeated and LOBO suggests batch learning.
