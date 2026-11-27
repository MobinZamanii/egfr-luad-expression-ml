# External validation of frozen models

- manifest created: 2026-11-27 11:40:52; development n = 226; shared genes = 16072
- harmonisation: 'zscore' = per-gene z-score within the external cohort (PRIMARY); 'rank' = within-sample rank, then z-score (sensitivity)
- models trained on the development cohort only; no external information used for any choice

## GSE13213 (n = 117, mutant = 45, prevalence = 0.385)

| model                |   auc | auc_ci         |   pr_auc | pr_auc_ci      |   mcc@0.5 |   sens@0.5 |   spec@0.5 |   brier |   cal_slope |   cal_intercept |   mean_pred |   observed | delta_auc_vs_egfr      |   imputed_frac |
|:---------------------|------:|:---------------|---------:|:---------------|----------:|-----------:|-----------:|--------:|------------:|----------------:|------------:|-----------:|:-----------------------|---------------:|
| enet_primary_zscore  | 0.821 | [0.737, 0.895] |    0.713 | [0.576, 0.852] |     0.396 |      0.867 |      0.528 |   0.215 |       1.09  |          -1.23  |       0.593 |      0.385 | +0.138 [0.021, 0.254]  |          0.2   |
| enet_exprfilt_zscore | 0.828 | [0.746, 0.898] |    0.708 | [0.573, 0.855] |     0.469 |      0.889 |      0.583 |   0.199 |       1.065 |          -1.075 |       0.564 |      0.385 | +0.145 [0.045, 0.249]  |          0.014 |
| l2_primary_zscore    | 0.849 | [0.773, 0.916] |    0.754 | [0.624, 0.878] |     0.492 |      0.911 |      0.583 |   0.221 |       0.576 |          -1.286 |       0.596 |      0.385 | +0.166 [0.054, 0.285]  |          0.2   |
| l2_exprfilt_zscore   | 0.817 | [0.731, 0.890] |    0.738 | [0.609, 0.854] |     0.469 |      0.911 |      0.556 |   0.206 |       1.128 |          -1.106 |       0.57  |      0.385 | +0.134 [0.021, 0.249]  |          0.014 |
| egfr_baseline_zscore | 0.683 | [0.589, 0.775] |    0.501 | [0.386, 0.668] |     0.208 |      0.711 |      0.5   |   0.246 |       0.452 |          -0.622 |       0.547 |      0.385 | -                      |          0     |
| enet_primary_rank    | 0.743 | [0.645, 0.832] |    0.565 | [0.443, 0.731] |     0.375 |      0.911 |      0.444 |   0.232 |       1.468 |          -0.945 |       0.559 |      0.385 | +0.057 [-0.049, 0.160] |          0.065 |
| enet_exprfilt_rank   | 0.839 | [0.755, 0.907] |    0.715 | [0.579, 0.853] |     0.492 |      0.911 |      0.583 |   0.19  |       1.121 |          -1.063 |       0.557 |      0.385 | +0.153 [0.049, 0.256]  |          0.015 |
| l2_primary_rank      | 0.825 | [0.740, 0.898] |    0.705 | [0.572, 0.844] |     0.457 |      0.889 |      0.569 |   0.234 |       0.477 |          -1.109 |       0.592 |      0.385 | +0.140 [0.030, 0.250]  |          0.065 |
| l2_exprfilt_rank     | 0.825 | [0.735, 0.898] |    0.723 | [0.588, 0.850] |     0.432 |      0.889 |      0.542 |   0.22  |       0.673 |          -1.086 |       0.587 |      0.385 | +0.139 [0.025, 0.252]  |          0.015 |
| egfr_baseline_rank   | 0.686 | [0.592, 0.780] |    0.516 | [0.393, 0.676] |     0.261 |      0.711 |      0.556 |   0.248 |       0.516 |          -0.634 |       0.54  |      0.385 | -                      |          0     |

PR-AUC must be read against the prevalence. cal_slope < 1 = over-confident; cal_intercept shows the prevalence shift. imputed_frac = share of model-gene entries that were missing and median-imputed (>0.10: interpret with caution). Raw missing entries in this cohort's gene matrix: 11.0030%.

### Stratified by KRAS (EGFR-mutant vs each kind of wild-type)

| cohort   | comparison                   | model                |   n_wildtype_group |   n_mutant |   auc |
|:---------|:-----------------------------|:---------------------|-------------------:|-----------:|------:|
| GSE13213 | EGFR-mut vs EGFR-wt/KRAS-mut | egfr_baseline_zscore |                 15 |         45 | 0.685 |
| GSE13213 | EGFR-mut vs EGFR-wt/KRAS-mut | enet_primary_zscore  |                 15 |         45 | 0.933 |
| GSE13213 | EGFR-mut vs EGFR-wt/KRAS-mut | enet_exprfilt_zscore |                 15 |         45 | 0.938 |
| GSE13213 | EGFR-mut vs EGFR-wt/KRAS-wt  | egfr_baseline_zscore |                 57 |         45 | 0.682 |
| GSE13213 | EGFR-mut vs EGFR-wt/KRAS-wt  | enet_primary_zscore  |                 57 |         45 | 0.792 |
| GSE13213 | EGFR-mut vs EGFR-wt/KRAS-wt  | enet_exprfilt_zscore |                 57 |         45 | 0.799 |

## GSE72094 (n = 442, mutant = 47, prevalence = 0.106)

| model                |   auc | auc_ci         |   pr_auc | pr_auc_ci      |   mcc@0.5 |   sens@0.5 |   spec@0.5 |   brier |   cal_slope |   cal_intercept |   mean_pred |   observed | delta_auc_vs_egfr     |   imputed_frac |
|:---------------------|------:|:---------------|---------:|:---------------|----------:|-----------:|-----------:|--------:|------------:|----------------:|------------:|-----------:|:----------------------|---------------:|
| enet_primary_zscore  | 0.868 | [0.815, 0.916] |    0.397 | [0.290, 0.559] |     0.229 |      0.936 |      0.425 |   0.304 |       1.329 |          -3.383 |       0.567 |      0.106 | +0.096 [0.032, 0.165] |              0 |
| enet_exprfilt_zscore | 0.903 | [0.866, 0.938] |    0.438 | [0.327, 0.600] |     0.283 |      0.979 |      0.476 |   0.29  |       1.376 |          -3.594 |       0.555 |      0.106 | +0.131 [0.078, 0.192] |              0 |
| l2_primary_zscore    | 0.895 | [0.848, 0.937] |    0.498 | [0.369, 0.661] |     0.281 |      0.957 |      0.496 |   0.34  |       0.602 |          -3.577 |       0.56  |      0.106 | +0.123 [0.066, 0.182] |              0 |
| l2_exprfilt_zscore   | 0.911 | [0.871, 0.948] |    0.525 | [0.398, 0.686] |     0.274 |      0.979 |      0.458 |   0.291 |       1.646 |          -3.904 |       0.564 |      0.106 | +0.138 [0.086, 0.201] |              0 |
| egfr_baseline_zscore | 0.772 | [0.708, 0.834] |    0.256 | [0.177, 0.388] |     0.237 |      0.915 |      0.466 |   0.308 |       0.741 |          -2.645 |       0.553 |      0.106 | -                     |              0 |
| enet_primary_rank    | 0.839 | [0.787, 0.888] |    0.342 | [0.238, 0.479] |     0.239 |      0.979 |      0.392 |   0.287 |       2.301 |          -3.352 |       0.558 |      0.106 | +0.073 [0.009, 0.138] |              0 |
| enet_exprfilt_rank   | 0.909 | [0.872, 0.942] |    0.474 | [0.353, 0.638] |     0.3   |      0.979 |      0.506 |   0.28  |       1.511 |          -3.684 |       0.549 |      0.106 | +0.142 [0.088, 0.207] |              0 |
| l2_primary_rank      | 0.904 | [0.863, 0.941] |    0.524 | [0.392, 0.687] |     0.305 |      0.979 |      0.514 |   0.344 |       0.57  |          -3.669 |       0.554 |      0.106 | +0.137 [0.080, 0.199] |              0 |
| l2_exprfilt_rank     | 0.918 | [0.883, 0.950] |    0.528 | [0.401, 0.697] |     0.293 |      0.979 |      0.494 |   0.311 |       0.913 |          -3.741 |       0.562 |      0.106 | +0.151 [0.096, 0.216] |              0 |
| egfr_baseline_rank   | 0.767 | [0.701, 0.830] |    0.253 | [0.175, 0.383] |     0.232 |      0.915 |      0.456 |   0.315 |       0.89  |          -2.783 |       0.549 |      0.106 | -                     |              0 |

PR-AUC must be read against the prevalence. cal_slope < 1 = over-confident; cal_intercept shows the prevalence shift. imputed_frac = share of model-gene entries that were missing and median-imputed (>0.10: interpret with caution). Raw missing entries in this cohort's gene matrix: 0.0000%.

### Stratified by KRAS (EGFR-mutant vs each kind of wild-type)

| cohort   | comparison                   | model                |   n_wildtype_group |   n_mutant |   auc |
|:---------|:-----------------------------|:---------------------|-------------------:|-----------:|------:|
| GSE72094 | EGFR-mut vs EGFR-wt/KRAS-mut | egfr_baseline_zscore |                154 |         47 | 0.773 |
| GSE72094 | EGFR-mut vs EGFR-wt/KRAS-mut | enet_primary_zscore  |                154 |         47 | 0.92  |
| GSE72094 | EGFR-mut vs EGFR-wt/KRAS-mut | enet_exprfilt_zscore |                154 |         47 | 0.958 |
| GSE72094 | EGFR-mut vs EGFR-wt/KRAS-wt  | egfr_baseline_zscore |                241 |         47 | 0.772 |
| GSE72094 | EGFR-mut vs EGFR-wt/KRAS-wt  | enet_primary_zscore  |                241 |         47 | 0.835 |
| GSE72094 | EGFR-mut vs EGFR-wt/KRAS-wt  | enet_exprfilt_zscore |                241 |         47 | 0.868 |

