# EDA report - GSE31210 (tumours only)

- Samples analysed: 226 (mutant 127, wild-type 99)
- Probes: 54675; log2(x+1); PCA on top 5000 variance probes (label-free)
- Clinical columns detected: {'sex': 'gender', 'smoking': 'smoking_status', 'age': 'age_(years)', 'stage': 'pathological_stage'}
- Variance explained PC1-PC5: [12.0, 5.7, 3.5, 3.0, 2.8]

## Clinical associations with EGFR status (univariate; confounder check)

| variable           | level            |   n |   n_mutant |   frac_mutant |   p_variable |       OR |   OR_ci_low |   OR_ci_high | test_note                                                              |   p_holm |
|:-------------------|:-----------------|----:|-----------:|--------------:|-------------:|---------:|------------:|-------------:|:-----------------------------------------------------------------------|---------:|
| gender             | female           | 121 |         77 |        0.6364 |       0.0163 | nan      |    nan      |     nan      | OR for 'male' vs 'female'                                              |   0.0489 |
| gender             | male             | 105 |         50 |        0.4762 |       0.0163 |   0.5225 |      0.3074 |       0.8879 | OR for 'male' vs 'female'                                              |   0.0489 |
| smoking_status     | Ever-smoker      | 111 |         60 |        0.5405 |       0.592  | nan      |    nan      |     nan      | OR for 'Never-smoker' vs 'Ever-smoker'                                 |   1      |
| smoking_status     | Never-smoker     | 115 |         67 |        0.5826 |       0.592  |   1.1847 |      0.7018 |       2      | OR for 'Never-smoker' vs 'Ever-smoker'                                 |   1      |
| pathological_stage | IA               | 114 |         77 |        0.6754 |       0.0019 | nan      |    nan      |     nan      | chi-square (no single OR)                                              |   0.0075 |
| pathological_stage | IB               |  54 |         26 |        0.4815 |       0.0019 | nan      |    nan      |     nan      | chi-square (no single OR)                                              |   0.0075 |
| pathological_stage | II               |  58 |         24 |        0.4138 |       0.0019 | nan      |    nan      |     nan      | chi-square (no single OR)                                              |   0.0075 |
| age_(years)        | age (continuous) | 226 |        127 |      nan      |       0.6664 | nan      |    nan      |     nan      | Mann-Whitney; AUC(age predicts mutant)=0.483; median mut=61.0, wt=61.0 |   1      |

## Driver group by clinical variable

**gender**

| driver_group    |   female |   male |
|:----------------|---------:|-------:|
| ALK             |        9 |      2 |
| EGFR            |       77 |     50 |
| KRAS            |        8 |     12 |
| triple_negative |       27 |     41 |

**smoking_status**

| driver_group    |   Ever-smoker |   Never-smoker |
|:----------------|--------------:|---------------:|
| ALK             |             4 |              7 |
| EGFR            |            60 |             67 |
| KRAS            |            10 |             10 |
| triple_negative |            37 |             31 |

## Clinical-only baseline (no expression)

- {'variables': ['gender', 'smoking_status', 'pathological_stage', 'age'], 'auc_mean': 0.6303547368421053, 'auc_sd': 0.06897933959063714, 'n_folds': 50}

## Principal components vs variables (unadjusted p)

|                    |    PC1 |    PC2 |    PC3 |    PC4 |    PC5 |    PC6 |    PC7 |    PC8 |    PC9 |   PC10 |
|:-------------------|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| EGFR label         | 0      | 0      | 0.7491 | 0.0002 | 0.0313 | 0.0035 | 0.8104 | 0.1355 | 0.9053 | 0.0044 |
| gender             | 0      | 0.0815 | 0      | 0.0292 | 0      | 0      | 0.2842 | 0.3984 | 0.0733 | 0.2344 |
| smoking_status     | 0      | 0.9951 | 0      | 0.0372 | 0      | 0.0018 | 0.5953 | 0.489  | 0.0801 | 0.1839 |
| pathological_stage | 0      | 0      | 0.7378 | 0.7143 | 0.6419 | 0.6334 | 0.8669 | 0.8167 | 0.9756 | 0.055  |
| age                | 0.3617 | 0.0337 | 0.5778 | 0.9378 | 0.4256 | 0.405  | 0.8978 | 0.0475 | 0.1225 | 0.2487 |

## Outliers / watch list

- Flagged on PC1/PC2 (robust z>4): none
- Watch samples (robust z on PC1/PC2): {'GSM773601': {'PC1': -2.29, 'PC2': -0.06}}

## Batch proxy: GSM accession order (not proof of batches; a screening check)

- {'n': 226, 'auc_order_predicts_mutant': 1.0, 'mwu_p_label': 5.164578555078534e-38, 'spearman_PC1': 0.4444214000753707, 'p_PC1': 2.3348787386980693e-12, 'spearman_PC2': -0.33661741582524396, 'p_PC2': 2.1659179393955118e-07}

## EGFR probe baseline (descriptive; probe IDs must be verified against the platform annotation in Phase 3)

| probe        | present   |   auc_mutant_higher |   mean_mutant |   mean_wildtype |   mwu_p |
|:-------------|:----------|--------------------:|--------------:|----------------:|--------:|
| 201983_s_at  | True      |              0.7796 |       11.8325 |         10.9393 |  0      |
| 201984_s_at  | True      |              0.7937 |       11.1773 |         10.2    |  0      |
| 210984_x_at  | True      |              0.7394 |        5.779  |          4.4628 |  0      |
| 211550_at    | True      |              0.5705 |        3.0435 |          2.8979 |  0.0693 |
| 211551_at    | True      |              0.4677 |        5.7604 |          5.7884 |  0.4063 |
| 211607_x_at  | True      |              0.7202 |        5.7936 |          4.6825 |  0      |
| 1565483_at   | True      |              0.5925 |        6.1544 |          5.908  |  0.0172 |
| 1565484_x_at | True      |              0.6282 |        6.4454 |          6.1914 |  0.001  |

## Figures

- figures/eda/pca_overview.png
- figures/eda/pc_associations.png
- figures/eda/expression_distribution.png
- figures/eda/tissue_sanity_pca.png
- figures/eda/order_batch_proxy.png
