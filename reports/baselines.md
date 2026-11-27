# Baseline models (no feature selection; no tuning)

- n = 226, prevalence of mutant = 0.562
- 'repeated' = 5-fold stratified x 10 repeats; 'lobo' = leave-one-scan-batch-out
- pooled AUC / PR-AUC = out-of-fold predictions averaged over repeats; 95% CI by bootstrap over samples

| model                               | scheme   |   fold_auc_mean |   fold_auc_sd |   pooled_auc | pooled_auc_ci   |   pooled_pr_auc | pooled_pr_auc_ci   |   mean_mcc |   mean_sens |   mean_spec |   mean_brier |
|:------------------------------------|:---------|----------------:|--------------:|-------------:|:----------------|----------------:|:-------------------|-----------:|------------:|------------:|-------------:|
| clinical (sex, smoking, stage, age) | repeated |           0.63  |         0.07  |        0.597 | [0.521, 0.667]  |           0.656 | [0.564, 0.743]     |      0.155 |       0.701 |       0.445 |        0.238 |
| clinical (sex, smoking, stage, age) | lobo     |           0.585 |         0.086 |        0.632 | [0.554, 0.695]  |           0.699 | [0.610, 0.781]     |      0.133 |       0.676 |       0.443 |        0.235 |
| single gene (EGFR)                  | repeated |           0.779 |         0.068 |        0.776 | [0.708, 0.833]  |           0.764 | [0.685, 0.845]     |      0.499 |       0.84  |       0.642 |        0.186 |
| single gene (EGFR)                  | lobo     |           0.775 |         0.041 |        0.775 | [0.709, 0.834]  |           0.765 | [0.685, 0.845]     |      0.498 |       0.848 |       0.638 |        0.186 |
| clinical + EGFR                     | repeated |           0.788 |         0.072 |        0.787 | [0.725, 0.841]  |           0.79  | [0.710, 0.865]     |      0.455 |       0.815 |       0.628 |        0.185 |
| clinical + EGFR                     | lobo     |           0.773 |         0.058 |        0.789 | [0.727, 0.842]  |           0.799 | [0.722, 0.872]     |      0.463 |       0.811 |       0.624 |        0.184 |
| scan batch only (negative control)  | repeated |           0.519 |         0.071 |        0.454 | [0.373, 0.528]  |           0.523 | [0.450, 0.613]     |      0.06  |       0.791 |       0.264 |        0.25  |

PR-AUC must be compared with the prevalence baseline (= prevalence).
