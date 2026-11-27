# Batch diagnostics - GSE31210 (tumours)

## A. Accession order in 8 bins (low -> high GSM number)

|   order_bin |   n |   mutant_frac |   mean_PC1 |   frac_stageIA |   frac_female |
|------------:|----:|--------------:|-----------:|---------------:|--------------:|
|           0 |  29 |           0   |    -21.238 |          0.241 |         0.517 |
|           1 |  28 |           0   |    -23.334 |          0.286 |         0.393 |
|           2 |  28 |           0   |     -3.77  |          0.286 |         0.429 |
|           3 |  28 |           0.5 |     -9.341 |          0.5   |         0.429 |
|           4 |  28 |           1   |     -7.22  |          0.321 |         0.643 |
|           5 |  28 |           1   |     25.035 |          0.393 |         0.607 |
|           6 |  28 |           1   |     20.278 |          1     |         0.679 |
|           7 |  29 |           1   |     19.646 |          1     |         0.586 |

Spearman(order, PC1) within each class (drift inside a class suggests ordering/batch structure):

- {'label=0': {'rho': 0.288, 'p': 0.0038089960757415964, 'n': 99}, 'label=1': {'rho': 0.395, 'p': 4.378848464359632e-06, 'n': 127}}

## B. Sample-title prefix (possible centre / collection) vs EGFR label

| title_prefix   |   0 |   1 |
|:---------------|----:|----:|
| KH             |  99 | 127 |

## C. CEL scan dates

- Parsed scan date for 226 of 226 tumours
- Scan span: 2009-10-22 12:37:07 to 2010-01-08 15:28:09; distinct batches: 4
- AUC of scan time as a predictor of 'mutant': 0.603 (0.5 = no relation)
- Spearman(scan time, PC1) overall: {'rho': 0.419, 'p': 5.325051286431309e-11, 'n': 226}
- Batches with >=5 samples of BOTH classes: 4 of 4

| scan_batch   |   wild-type |   mutant | both_classes_>=5   |
|:-------------|------------:|---------:|:-------------------|
| 2009-10      |          33 |       29 | True               |
| 2009-11      |          25 |       33 | True               |
| 2009-12      |          31 |       45 | True               |
| 2010-01      |          10 |       20 | True               |

## Reading guide

- If scan batches contain both classes: use batch-aware validation (e.g. leave-one-batch-out) and report it.
- If scan batch ~ label (near-perfect separation): batch cannot be corrected without removing the label signal; within-cohort CV is then unreliable and external validation is the primary evidence.
- If scan date is unrelated to label but accession order is not: the ordering is a submission artefact.
