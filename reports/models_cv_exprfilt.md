# Multi-gene models (nested CV: pre-filter, scaling and tuning inside each training fold)

- n = 226, prevalence = 0.562; outer repeats = 3; pre-filter = top 3000 variance genes (per training fold)
- quick mode: False
- variant 'exprfilt': excluded driver groups=[]; genes removed=0; expression-floor quantile=0.5
- delta = AUC(model) - AUC(single-gene EGFR baseline), paired bootstrap 95% CI over samples

| model                      | scheme   |   fold_auc_mean |   fold_auc_sd |   pooled_auc | pooled_auc_ci   |   pooled_pr_auc |   mean_mcc |   mean_brier |   mean_genes | delta_vs_baseline                    |
|:---------------------------|:---------|----------------:|--------------:|-------------:|:----------------|----------------:|-----------:|-------------:|-------------:|:-------------------------------------|
| baseline: single gene EGFR | repeated |           0.779 |         0.062 |        0.775 | [0.708, 0.832]  |           0.77  |      0.5   |        0.186 |        1     | -                                    |
| baseline: single gene EGFR | lobo     |           0.775 |         0.041 |        0.775 | [0.709, 0.834]  |           0.765 |      0.498 |        0.186 |        1     | -                                    |
| enet                       | repeated |           0.882 |         0.046 |        0.874 | [0.824, 0.918]  |           0.884 |      0.621 |        0.148 |      192.733 | +0.099 [0.036, 0.163] P(better)=1.00 |
| enet                       | lobo     |           0.885 |         0.021 |        0.876 | [0.826, 0.919]  |           0.889 |      0.661 |        0.134 |      825.75  | +0.101 [0.033, 0.170] P(better)=1.00 |
| l2                         | repeated |           0.887 |         0.049 |        0.867 | [0.813, 0.913]  |           0.876 |      0.663 |        0.143 |     3000     | +0.092 [0.023, 0.161] P(better)=1.00 |
| l2                         | lobo     |           0.892 |         0.032 |        0.879 | [0.828, 0.921]  |           0.891 |      0.634 |        0.132 |     3000     | +0.104 [0.038, 0.172] P(better)=1.00 |

## Gene stability: enet / repeated

- {'n_folds': 15, 'mean_signature_size': 192.73333333333332, 'mean_pairwise_jaccard': 0.17911747345079956, 'genes_in_all_folds': 4, 'genes_in_>=50%_folds': 52}

| gene      |   freq |   mean_coef_when_selected |   sign_consistency |
|:----------|-------:|--------------------------:|-------------------:|
| EGFR      |  1     |                     0.222 |                  1 |
| MST1      |  1     |                     0.142 |                  1 |
| ZDHHC11   |  1     |                     0.083 |                  1 |
| FAM120C   |  1     |                     0.077 |                  1 |
| GSAP      |  0.933 |                     0.11  |                  1 |
| TAPT1-AS1 |  0.933 |                     0.092 |                  1 |
| CECR2     |  0.933 |                     0.074 |                  1 |
| MUC4      |  0.933 |                    -0.104 |                  1 |
| CD24      |  0.867 |                     0.156 |                  1 |
| ASAP3     |  0.867 |                     0.085 |                  1 |
| STK31     |  0.8   |                     0.077 |                  1 |
| CD1A      |  0.8   |                     0.068 |                  1 |
| MST1L     |  0.8   |                     0.051 |                  1 |
| HAS3      |  0.8   |                     0.05  |                  1 |
| MISP      |  0.8   |                    -0.028 |                  1 |
| NAT1      |  0.8   |                    -0.055 |                  1 |
| HSPB1     |  0.733 |                     0.096 |                  1 |
| MMP15     |  0.733 |                     0.067 |                  1 |
| MEGF6     |  0.733 |                     0.058 |                  1 |
| TPPP      |  0.733 |                     0.049 |                  1 |
| ANKRD6    |  0.733 |                     0.029 |                  1 |
| GOLM1     |  0.733 |                    -0.065 |                  1 |
| VSIG1     |  0.733 |                    -0.086 |                  1 |
| BMP8B     |  0.667 |                     0.074 |                  1 |
| QPRT      |  0.667 |                     0.068 |                  1 |
| DISP1     |  0.667 |                     0.04  |                  1 |
| RPS6KA5   |  0.667 |                     0.03  |                  1 |
| SEMA4B    |  0.667 |                    -0.036 |                  1 |
| BTC       |  0.667 |                    -0.058 |                  1 |
| FZD3      |  0.667 |                    -0.06  |                  1 |

## Gene stability: enet / lobo

- {'n_folds': 4, 'mean_signature_size': 825.75, 'mean_pairwise_jaccard': 0.1852312128501538, 'genes_in_all_folds': 49, 'genes_in_>=50%_folds': 904}

| gene       |   freq |   mean_coef_when_selected |   sign_consistency |
|:-----------|-------:|--------------------------:|-------------------:|
| EGFR       |      1 |                     0.14  |                  1 |
| CD24       |      1 |                     0.113 |                  1 |
| MST1       |      1 |                     0.097 |                  1 |
| STK31      |      1 |                     0.082 |                  1 |
| GSAP       |      1 |                     0.077 |                  1 |
| ASAP3      |      1 |                     0.075 |                  1 |
| XDH        |      1 |                     0.069 |                  1 |
| HSPB1      |      1 |                     0.069 |                  1 |
| ZDHHC11    |      1 |                     0.066 |                  1 |
| FAM120C    |      1 |                     0.058 |                  1 |
| NALCN      |      1 |                     0.058 |                  1 |
| TPPP       |      1 |                     0.055 |                  1 |
| CECR2      |      1 |                     0.051 |                  1 |
| C14orf132  |      1 |                     0.05  |                  1 |
| TCEA2      |      1 |                     0.048 |                  1 |
| CLDN3      |      1 |                     0.046 |                  1 |
| QPRT       |      1 |                     0.046 |                  1 |
| TAPT1-AS1  |      1 |                     0.045 |                  1 |
| TMEM27     |      1 |                     0.043 |                  1 |
| FNTB       |      1 |                     0.038 |                  1 |
| MEGF6      |      1 |                     0.037 |                  1 |
| FOXO6      |      1 |                     0.037 |                  1 |
| LGALS3BP   |      1 |                     0.032 |                  1 |
| HLA-DMA    |      1 |                     0.024 |                  1 |
| FBXL16     |      1 |                     0.024 |                  1 |
| SLC15A2    |      1 |                     0.024 |                  1 |
| RAB11FIP3  |      1 |                     0.023 |                  1 |
| SGK494     |      1 |                     0.021 |                  1 |
| SDCBP2-AS1 |      1 |                     0.02  |                  1 |
| RRAD       |      1 |                     0.014 |                  1 |

Interpretation rules: a model only counts as better than the baseline if the delta CI excludes 0 under BOTH schemes; a gap between repeated and LOBO suggests batch learning.
