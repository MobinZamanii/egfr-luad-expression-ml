# Sensitivity analyses for 'enet' (from saved out-of-fold predictions)

- baseline = single gene EGFR, recomputed on identical splits (seed 0, 3 repeats)

## Scheme: repeated

### AUC within strata (min 5 per class)

| variable   | level        |   n |   n_mutant |   n_wildtype |   auc_model |   auc_baseline |   delta |   delta_ci_low |   delta_ci_high |
|:-----------|:-------------|----:|-----------:|-------------:|------------:|---------------:|--------:|---------------:|----------------:|
| stage      | IA           | 114 |         77 |           37 |       0.802 |          0.777 |   0.025 |         -0.119 |           0.158 |
| stage      | IB           |  54 |         26 |           28 |       0.863 |          0.821 |   0.041 |         -0.104 |           0.17  |
| stage      | II           |  58 |         24 |           34 |       0.858 |          0.71  |   0.148 |         -0.015 |           0.318 |
| sex        | female       | 121 |         77 |           44 |       0.838 |          0.807 |   0.032 |         -0.091 |           0.142 |
| sex        | male         | 105 |         50 |           55 |       0.857 |          0.748 |   0.109 |         -0.005 |           0.218 |
| smoking    | Ever-smoker  | 111 |         60 |           51 |       0.894 |          0.737 |   0.157 |          0.05  |           0.265 |
| smoking    | Never-smoker | 115 |         67 |           48 |       0.814 |          0.814 |   0     |         -0.102 |           0.118 |
| scan_batch | 2009-10      |  62 |         29 |           33 |       0.892 |          0.754 |   0.138 |          0.01  |           0.278 |
| scan_batch | 2009-11      |  58 |         33 |           25 |       0.825 |          0.725 |   0.101 |         -0.089 |           0.28  |
| scan_batch | 2009-12      |  76 |         45 |           31 |       0.823 |          0.827 |  -0.004 |         -0.126 |           0.131 |
| scan_batch | 2010-01      |  30 |         20 |           10 |       0.92  |          0.765 |   0.155 |         -0.096 |           0.396 |

### EGFR-mutant vs each other driver group (model score as the discriminator)

| EGFR vs         |   n_other |   auc_model |   auc_baseline |
|:----------------|----------:|------------:|---------------:|
| ALK             |        11 |       0.948 |          0.628 |
| KRAS            |        20 |       0.925 |          0.846 |
| triple_negative |        68 |       0.823 |          0.778 |

### Mean predicted probability by driver group

| group           |   n |   mean_p_model |   mean_p_baseline |
|:----------------|----:|---------------:|------------------:|
| ALK             |  11 |          0.189 |             0.605 |
| EGFR            | 127 |          0.752 |             0.667 |
| KRAS            |  20 |          0.169 |             0.372 |
| triple_negative |  68 |          0.35  |             0.416 |

### Correlation of the model score with covariates

| variable             |   rho_with_score |     p |   rho_label_itself |   rho_score_within_mutant |   rho_score_within_wildtype |
|:---------------------|-----------------:|------:|-------------------:|--------------------------:|----------------------------:|
| stage (IA<IB<II)     |           -0.437 | 0     |             -0.234 |                    -0.29  |                      -0.405 |
| female               |            0.218 | 0.001 |              0.161 |                     0.069 |                       0.216 |
| age                  |           -0.005 | 0.936 |             -0.029 |                     0.096 |                      -0.085 |
| scan batch (ordinal) |            0.315 | 0     |              0.125 |                     0.285 |                       0.347 |

## Scheme: lobo

### AUC within strata (min 5 per class)

| variable   | level        |   n |   n_mutant |   n_wildtype |   auc_model |   auc_baseline |   delta |   delta_ci_low |   delta_ci_high |
|:-----------|:-------------|----:|-----------:|-------------:|------------:|---------------:|--------:|---------------:|----------------:|
| stage      | IA           | 114 |         77 |           37 |       0.821 |          0.78  |   0.041 |         -0.09  |           0.16  |
| stage      | IB           |  54 |         26 |           28 |       0.856 |          0.834 |   0.022 |         -0.105 |           0.153 |
| stage      | II           |  58 |         24 |           34 |       0.79  |          0.723 |   0.067 |         -0.109 |           0.238 |
| sex        | female       | 121 |         77 |           44 |       0.824 |          0.808 |   0.016 |         -0.089 |           0.12  |
| sex        | male         | 105 |         50 |           55 |       0.848 |          0.749 |   0.099 |         -0.018 |           0.218 |
| smoking    | Ever-smoker  | 111 |         60 |           51 |       0.875 |          0.738 |   0.137 |          0.018 |           0.25  |
| smoking    | Never-smoker | 115 |         67 |           48 |       0.807 |          0.812 |  -0.005 |         -0.093 |           0.096 |
| scan_batch | 2009-10      |  62 |         29 |           33 |       0.801 |          0.758 |   0.044 |         -0.1   |           0.202 |
| scan_batch | 2009-11      |  58 |         33 |           25 |       0.838 |          0.736 |   0.102 |         -0.062 |           0.253 |
| scan_batch | 2009-12      |  76 |         45 |           31 |       0.818 |          0.832 |  -0.014 |         -0.119 |           0.1   |
| scan_batch | 2010-01      |  30 |         20 |           10 |       0.98  |          0.775 |   0.205 |          0.032 |           0.397 |

### EGFR-mutant vs each other driver group (model score as the discriminator)

| EGFR vs         |   n_other |   auc_model |   auc_baseline |
|:----------------|----------:|------------:|---------------:|
| ALK             |        11 |       0.898 |          0.613 |
| KRAS            |        20 |       0.933 |          0.839 |
| triple_negative |        68 |       0.808 |          0.783 |

### Mean predicted probability by driver group

| group           |   n |   mean_p_model |   mean_p_baseline |
|:----------------|----:|---------------:|------------------:|
| ALK             |  11 |          0.358 |             0.611 |
| EGFR            | 127 |          0.735 |             0.664 |
| KRAS            |  20 |          0.276 |             0.381 |
| triple_negative |  68 |          0.454 |             0.414 |

### Correlation of the model score with covariates

| variable             |   rho_with_score |      p |   rho_label_itself |   rho_score_within_mutant |   rho_score_within_wildtype |
|:---------------------|-----------------:|-------:|-------------------:|--------------------------:|----------------------------:|
| stage (IA<IB<II)     |           -0.412 | 0      |             -0.234 |                    -0.388 |                      -0.183 |
| female               |            0.159 | 0.0165 |              0.161 |                     0.011 |                       0.115 |
| age                  |           -0.009 | 0.8933 |             -0.029 |                     0.031 |                      -0.037 |
| scan batch (ordinal) |            0.305 | 0      |              0.125 |                     0.441 |                       0.009 |

Reading guide: a model score that tracks stage/sex/scan batch beyond what EGFR status explains suggests the model is partly learning those axes. AUC that collapses inside a stratum suggests the gain is not EGFR-specific.
