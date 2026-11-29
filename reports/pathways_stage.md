# Exploratory pathway analysis (NOT part of the frozen protocol)

- label permutation: within pathological stage
- gene sets: h.all.v2026.2.Hs.symbols.gmt (50 sets); permutations per test: 2000; competitive sample-permutation test, BH FDR over sets
- S > 0: set genes are on average higher in EGFR-mutant than wild-type (AUC-based, relative to all measured genes)
- 'replicated' = FDR < 0.10 in development AND same sign with p < 0.05 in every external cohort
- 'restricted' = development without KRAS/ALK tumours; external without KRAS-mutant wild-type samples
- external p-values are nominal and descriptive; hypotheses, not findings

## Variant: all

Replicated sets: 6 of 50

| set                                        |   S_GSE31210 |   fdr_GSE31210 |   S_GSE13213 |   p_GSE13213 |   S_GSE72094 |   p_GSE72094 | replicated   |
|:-------------------------------------------|-------------:|---------------:|-------------:|-------------:|-------------:|-------------:|:-------------|
| HALLMARK_MITOTIC_SPINDLE                   |      -0.0332 |         0.005  |      -0.0115 |       0.2154 |      -0.0165 |       0.027  | False        |
| HALLMARK_HYPOXIA                           |      -0.0406 |         0.005  |      -0.0096 |       0.3653 |      -0.0218 |       0.024  | False        |
| HALLMARK_PANCREAS_BETA_CELLS               |      -0.0319 |         0.005  |      -0.0157 |       0.1619 |      -0.0236 |       0.0055 | False        |
| HALLMARK_PI3K_AKT_MTOR_SIGNALING           |      -0.0308 |         0.005  |      -0.0197 |       0.0365 |      -0.013  |       0.053  | False        |
| HALLMARK_UNFOLDED_PROTEIN_RESPONSE         |      -0.0524 |         0.005  |      -0.0341 |       0.001  |      -0.0492 |       0.0005 | True         |
| HALLMARK_MYC_TARGETS_V2                    |      -0.0684 |         0.0062 |      -0.0281 |       0.1224 |      -0.0695 |       0.0025 | False        |
| HALLMARK_G2M_CHECKPOINT                    |      -0.0654 |         0.0062 |      -0.0545 |       0.0145 |      -0.0669 |       0.0005 | True         |
| HALLMARK_MYC_TARGETS_V1                    |      -0.0722 |         0.0062 |      -0.0413 |       0.0315 |      -0.0679 |       0.0005 | True         |
| HALLMARK_BILE_ACID_METABOLISM              |       0.024  |         0.0068 |       0.0136 |       0.1764 |       0.0253 |       0.0005 | False        |
| HALLMARK_APICAL_SURFACE                    |      -0.0261 |         0.0068 |       0.0193 |       0.06   |      -0.012  |       0.1939 | False        |
| HALLMARK_ESTROGEN_RESPONSE_LATE            |      -0.0203 |         0.0068 |       0.0015 |       0.8296 |      -0.0099 |       0.086  | False        |
| HALLMARK_ANDROGEN_RESPONSE                 |      -0.022  |         0.0115 |      -0.0132 |       0.1194 |      -0.0037 |       0.5622 | False        |
| HALLMARK_COMPLEMENT                        |      -0.0359 |         0.0115 |      -0.0134 |       0.3428 |      -0.0141 |       0.2399 | False        |
| HALLMARK_INFLAMMATORY_RESPONSE             |      -0.0361 |         0.0125 |      -0.0042 |       0.7991 |      -0.0106 |       0.4768 | False        |
| HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY   |      -0.0348 |         0.0167 |      -0.0169 |       0.1469 |      -0.0356 |       0.0105 | False        |
| HALLMARK_IL6_JAK_STAT3_SIGNALING           |      -0.0404 |         0.0167 |      -0.0043 |       0.8136 |      -0.0072 |       0.6587 | False        |
| HALLMARK_TNFA_SIGNALING_VIA_NFKB           |      -0.04   |         0.0167 |      -0.0011 |       0.948  |      -0.024  |       0.1449 | False        |
| HALLMARK_ESTROGEN_RESPONSE_EARLY           |      -0.0166 |         0.0167 |       0.0114 |       0.1784 |      -0.0012 |       0.8561 | False        |
| HALLMARK_KRAS_SIGNALING_UP                 |      -0.0256 |         0.0171 |      -0.008  |       0.5197 |      -0.0022 |       0.8331 | False        |
| HALLMARK_MTORC1_SIGNALING                  |      -0.0501 |         0.0193 |      -0.037  |       0.01   |      -0.0385 |       0.001  | True         |
| HALLMARK_E2F_TARGETS                       |      -0.066  |         0.0193 |      -0.055  |       0.043  |      -0.0609 |       0.004  | True         |
| HALLMARK_ANGIOGENESIS                      |      -0.0453 |         0.0193 |      -0.0177 |       0.3233 |      -0.0181 |       0.2489 | False        |
| HALLMARK_DNA_REPAIR                        |      -0.0332 |         0.0239 |      -0.0162 |       0.0675 |      -0.0173 |       0.0645 | False        |
| HALLMARK_TGF_BETA_SIGNALING                |      -0.0286 |         0.0271 |       0.003  |       0.8186 |      -0.0007 |       0.964  | False        |
| HALLMARK_IL2_STAT5_SIGNALING               |      -0.0221 |         0.03   |      -0.0014 |       0.8996 |      -0.0073 |       0.4783 | False        |
| HALLMARK_APOPTOSIS                         |      -0.0191 |         0.0481 |       0.0055 |       0.5932 |      -0.005  |       0.5832 | False        |
| HALLMARK_KRAS_SIGNALING_DN                 |       0.011  |         0.0481 |       0.0154 |       0.075  |       0.0087 |       0.066  | False        |
| HALLMARK_APICAL_JUNCTION                   |      -0.0182 |         0.0492 |       0.0182 |       0.1109 |      -0.0009 |       0.924  | False        |
| HALLMARK_OXIDATIVE_PHOSPHORYLATION         |      -0.0424 |         0.0492 |      -0.0255 |       0.0555 |      -0.0245 |       0.077  | False        |
| HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION |      -0.0501 |         0.0492 |       0.0095 |       0.7076 |      -0.0225 |       0.2834 | False        |

## Variant: restricted (no KRAS/ALK wild-type)

Replicated sets: 5 of 50

| set                                        |   S_GSE31210 |   fdr_GSE31210 |   S_GSE13213 |   p_GSE13213 |   S_GSE72094 |   p_GSE72094 | replicated   |
|:-------------------------------------------|-------------:|---------------:|-------------:|-------------:|-------------:|-------------:|:-------------|
| HALLMARK_MITOTIC_SPINDLE                   |      -0.0332 |         0.0125 |      -0.0042 |       0.6937 |      -0.015  |       0.049  | False        |
| HALLMARK_HYPOXIA                           |      -0.0378 |         0.0125 |      -0.01   |       0.3803 |      -0.0155 |       0.1044 | False        |
| HALLMARK_APICAL_SURFACE                    |      -0.0305 |         0.0125 |       0.0141 |       0.1904 |      -0.0133 |       0.1769 | False        |
| HALLMARK_PANCREAS_BETA_CELLS               |      -0.0313 |         0.0125 |      -0.0145 |       0.2299 |      -0.0161 |       0.0665 | False        |
| HALLMARK_PI3K_AKT_MTOR_SIGNALING           |      -0.0266 |         0.025  |      -0.0174 |       0.0495 |      -0.0152 |       0.034  | True         |
| HALLMARK_COMPLEMENT                        |      -0.0407 |         0.025  |      -0.0124 |       0.3998 |      -0.016  |       0.2004 | False        |
| HALLMARK_G2M_CHECKPOINT                    |      -0.0612 |         0.025  |      -0.0539 |       0.021  |      -0.0724 |       0.0005 | True         |
| HALLMARK_BILE_ACID_METABOLISM              |       0.0217 |         0.0312 |       0.0102 |       0.3293 |       0.0207 |       0.0065 | False        |
| HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION |      -0.0617 |         0.0318 |       0.0004 |       0.989  |      -0.0168 |       0.4363 | False        |
| HALLMARK_INFLAMMATORY_RESPONSE             |      -0.0426 |         0.0318 |      -0.0073 |       0.6737 |      -0.0142 |       0.3698 | False        |
| HALLMARK_ANGIOGENESIS                      |      -0.0476 |         0.0318 |      -0.018  |       0.3423 |      -0.0058 |       0.7216 | False        |
| HALLMARK_KRAS_SIGNALING_UP                 |      -0.0301 |         0.0323 |      -0.0088 |       0.4973 |      -0.0004 |       0.971  | False        |
| HALLMARK_MYC_TARGETS_V1                    |      -0.0565 |         0.0323 |      -0.0369 |       0.063  |      -0.0662 |       0.0005 | False        |
| HALLMARK_IL6_JAK_STAT3_SIGNALING           |      -0.0425 |         0.0323 |      -0.0065 |       0.7276 |      -0.0143 |       0.3968 | False        |
| HALLMARK_UNFOLDED_PROTEIN_RESPONSE         |      -0.0395 |         0.0323 |      -0.033  |       0.0025 |      -0.0452 |       0.0005 | True         |
| HALLMARK_MYC_TARGETS_V2                    |      -0.0566 |         0.0323 |      -0.0241 |       0.1754 |      -0.066  |       0.0055 | False        |
| HALLMARK_TNFA_SIGNALING_VIA_NFKB           |      -0.0465 |         0.0323 |       0.0031 |       0.8781 |      -0.0237 |       0.1739 | False        |
| HALLMARK_IL2_STAT5_SIGNALING               |      -0.0248 |         0.0458 |      -0.0017 |       0.8876 |      -0.007  |       0.5312 | False        |
| HALLMARK_E2F_TARGETS                       |      -0.0615 |         0.05   |      -0.0571 |       0.0395 |      -0.0694 |       0.001  | True         |
| HALLMARK_SPERMATOGENESIS                   |      -0.012  |         0.0712 |      -0.0242 |       0.0175 |      -0.0219 |       0.0045 | True         |
| HALLMARK_ANDROGEN_RESPONSE                 |      -0.0182 |         0.0739 |      -0.0133 |       0.1609 |      -0.0004 |       0.958  | False        |
| HALLMARK_FATTY_ACID_METABOLISM             |       0.0212 |         0.0739 |       0.0073 |       0.5547 |       0.0065 |       0.4543 | False        |
| HALLMARK_APICAL_JUNCTION                   |      -0.0197 |         0.0739 |       0.0205 |       0.097  |       0.0032 |       0.7726 | False        |
| HALLMARK_ALLOGRAFT_REJECTION               |      -0.0379 |         0.0843 |      -0.0186 |       0.3823 |      -0.0147 |       0.4738 | False        |
| HALLMARK_APOPTOSIS                         |      -0.0177 |         0.097  |       0.0083 |       0.4493 |      -0.0039 |       0.6562 | False        |
| HALLMARK_ESTROGEN_RESPONSE_LATE            |      -0.013  |         0.1019 |       0.0033 |       0.6417 |      -0.008  |       0.1869 | False        |
| HALLMARK_PEROXISOME                        |       0.0176 |         0.1074 |       0.0107 |       0.3258 |       0.0118 |       0.0865 | False        |
| HALLMARK_UV_RESPONSE_UP                    |      -0.0156 |         0.1142 |       0.0119 |       0.089  |      -0.0149 |       0.0295 | False        |
| HALLMARK_ESTROGEN_RESPONSE_EARLY           |      -0.012  |         0.1387 |       0.0153 |       0.0615 |       0.0027 |       0.6797 | False        |
| HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY   |      -0.0226 |         0.1391 |      -0.0106 |       0.3563 |      -0.0322 |       0.0155 | False        |

