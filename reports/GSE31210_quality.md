# Data Quality Report — GSE31210

- Probes: 54675
- Samples: 246
- Missing fraction: 0.0000
- Value range: [0.06, 53813.79] (log2-like: False)
- Constant probes: 0
- Median inter-sample corr (log2): typical 0.791, min 0.633
- Median corr by tissue: {'primary lung tumor': 0.795, 'normal lung': 0.77}
- Driver groups (tumours): {'EGFR': 127, 'triple_negative': 68, 'KRAS': 20, 'ALK': 11}
- EGFR labels: {'mutant(1)': 127, 'wildtype(0)': 99, 'unresolved_tumor': 0, 'non_tumor_excluded': 20}
- tissue_counts: {'primary lung tumor': 226, 'normal lung': 20}
- gender_counts: {'female': 130, 'male': 116}
- smoking_status_counts: {'Never-smoker': 123, 'Ever-smoker': 123}

## Warnings
- INFO: values are on a linear scale (e.g. MAS5); Phase 3 must apply log2 before modelling
- 1 samples are low-correlation outliers (robust z < -4.0)

## Low-correlation outlier samples
- GSM773601: 0.633
