# Is the model a proliferation detector? (descriptive)

- proliferation score = mean z of genes in HALLMARK_E2F_TARGETS, HALLMARK_G2M_CHECKPOINT (within cohort)
- development: out-of-fold CV predictions; external: frozen-model scores
- if the model were only proliferation, AUC within each proliferation tertile would fall to ~0.5

## Summary

| cohort/model                              |   n |   n_mutant |   AUC_model |   AUC_proliferation_score(mutant>wt) |   rho(model,prolif)_all |   rho_within_mutant |   rho_within_wildtype |   AUC_model_stratified(mean of tertiles) |
|:------------------------------------------|----:|-----------:|------------:|-------------------------------------:|------------------------:|--------------------:|----------------------:|-----------------------------------------:|
| GSE31210 / enet_primary (CV out-of-fold)  | 226 |        127 |       0.857 |                                0.38  |                  -0.359 |              -0.298 |                -0.252 |                                    0.843 |
| GSE31210 / enet_exprfilt (CV out-of-fold) | 226 |        127 |       0.874 |                                0.38  |                  -0.337 |              -0.29  |                -0.207 |                                    0.865 |
| GSE13213 / enet_primary_zscore (frozen)   | 117 |         45 |       0.821 |                                0.392 |                  -0.405 |              -0.538 |                -0.275 |                                    0.781 |
| GSE13213 / enet_exprfilt_zscore (frozen)  | 117 |         45 |       0.828 |                                0.392 |                  -0.276 |              -0.385 |                -0.12  |                                    0.8   |
| GSE72094 / enet_primary_zscore (frozen)   | 442 |         47 |       0.868 |                                0.399 |                  -0.203 |              -0.095 |                -0.161 |                                    0.835 |
| GSE72094 / enet_exprfilt_zscore (frozen)  | 442 |         47 |       0.903 |                                0.399 |                  -0.258 |              -0.358 |                -0.234 |                                    0.89  |

## Model AUC inside proliferation tertiles

| cohort/model                              | proliferation tertile   |   n |   n_mutant |   n_wildtype |   AUC_model_within |   mutant_fraction |
|:------------------------------------------|:------------------------|----:|-----------:|-------------:|-------------------:|------------------:|
| GSE31210 / enet_primary (CV out-of-fold)  | low                     |  76 |         52 |           24 |              0.871 |             0.684 |
| GSE31210 / enet_primary (CV out-of-fold)  | mid                     |  75 |         43 |           32 |              0.832 |             0.573 |
| GSE31210 / enet_primary (CV out-of-fold)  | high                    |  75 |         32 |           43 |              0.826 |             0.427 |
| GSE31210 / enet_exprfilt (CV out-of-fold) | low                     |  76 |         52 |           24 |              0.919 |             0.684 |
| GSE31210 / enet_exprfilt (CV out-of-fold) | mid                     |  75 |         43 |           32 |              0.839 |             0.573 |
| GSE31210 / enet_exprfilt (CV out-of-fold) | high                    |  75 |         32 |           43 |              0.836 |             0.427 |
| GSE13213 / enet_primary_zscore (frozen)   | low                     |  39 |         18 |           21 |              0.854 |             0.462 |
| GSE13213 / enet_primary_zscore (frozen)   | mid                     |  39 |         18 |           21 |              0.817 |             0.462 |
| GSE13213 / enet_primary_zscore (frozen)   | high                    |  39 |          9 |           30 |              0.67  |             0.231 |
| GSE13213 / enet_exprfilt_zscore (frozen)  | low                     |  39 |         18 |           21 |              0.886 |             0.462 |
| GSE13213 / enet_exprfilt_zscore (frozen)  | mid                     |  39 |         18 |           21 |              0.791 |             0.462 |
| GSE13213 / enet_exprfilt_zscore (frozen)  | high                    |  39 |          9 |           30 |              0.722 |             0.231 |
| GSE72094 / enet_primary_zscore (frozen)   | low                     | 148 |         23 |          125 |              0.88  |             0.155 |
| GSE72094 / enet_primary_zscore (frozen)   | mid                     | 147 |         17 |          130 |              0.858 |             0.116 |
| GSE72094 / enet_primary_zscore (frozen)   | high                    | 147 |          7 |          140 |              0.767 |             0.048 |
| GSE72094 / enet_exprfilt_zscore (frozen)  | low                     | 148 |         23 |          125 |              0.912 |             0.155 |
| GSE72094 / enet_exprfilt_zscore (frozen)  | mid                     | 147 |         17 |          130 |              0.872 |             0.116 |
| GSE72094 / enet_exprfilt_zscore (frozen)  | high                    | 147 |          7 |          140 |              0.885 |             0.048 |

