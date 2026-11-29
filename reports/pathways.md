# Exploratory pathway analysis (NOT part of the frozen protocol)

- gene sets: h.all.v2026.2.Hs.symbols.gmt (50 sets); permutations per test: 2000; competitive sample-permutation test, BH FDR over sets
- S > 0: set genes are on average higher in EGFR-mutant than wild-type (AUC-based, relative to all measured genes)
- 'replicated' = FDR < 0.10 in development AND same sign with p < 0.05 in every external cohort
- 'restricted' = development without KRAS/ALK tumours; external without KRAS-mutant wild-type samples
- external p-values are nominal and descriptive; hypotheses, not findings

## Variant: all

Replicated sets: 6 of 50

| set                                        |   S_GSE31210 |   fdr_GSE31210 |   S_GSE13213 |   p_GSE13213 |   S_GSE72094 |   p_GSE72094 | replicated   |
|:-------------------------------------------|-------------:|---------------:|-------------:|-------------:|-------------:|-------------:|:-------------|
| HALLMARK_ANGIOGENESIS                      |      -0.0453 |         0.0023 |      -0.0177 |       0.3313 |      -0.0181 |       0.2449 | False        |
| HALLMARK_BILE_ACID_METABOLISM              |       0.024  |         0.0023 |       0.0136 |       0.2359 |       0.0253 |       0.002  | False        |
| HALLMARK_ESTROGEN_RESPONSE_LATE            |      -0.0203 |         0.0023 |       0.0015 |       0.8181 |      -0.0099 |       0.09   | False        |
| HALLMARK_G2M_CHECKPOINT                    |      -0.0654 |         0.0023 |      -0.0545 |       0.0155 |      -0.0669 |       0.0005 | True         |
| HALLMARK_MYC_TARGETS_V1                    |      -0.0722 |         0.0023 |      -0.0413 |       0.0435 |      -0.0679 |       0.0005 | True         |
| HALLMARK_MITOTIC_SPINDLE                   |      -0.0332 |         0.0023 |      -0.0115 |       0.2254 |      -0.0165 |       0.0295 | False        |
| HALLMARK_HYPOXIA                           |      -0.0406 |         0.0023 |      -0.0096 |       0.3728 |      -0.0218 |       0.024  | False        |
| HALLMARK_MYC_TARGETS_V2                    |      -0.0684 |         0.0023 |      -0.0281 |       0.1644 |      -0.0695 |       0.0015 | False        |
| HALLMARK_UNFOLDED_PROTEIN_RESPONSE         |      -0.0524 |         0.0023 |      -0.0341 |       0.0025 |      -0.0492 |       0.0005 | True         |
| HALLMARK_PI3K_AKT_MTOR_SIGNALING           |      -0.0308 |         0.0023 |      -0.0197 |       0.023  |      -0.013  |       0.058  | False        |
| HALLMARK_PANCREAS_BETA_CELLS               |      -0.0319 |         0.0023 |      -0.0157 |       0.1774 |      -0.0236 |       0.0045 | False        |
| HALLMARK_APICAL_SURFACE                    |      -0.0261 |         0.0033 |       0.0193 |       0.064  |      -0.012  |       0.1939 | False        |
| HALLMARK_COMPLEMENT                        |      -0.0359 |         0.0033 |      -0.0134 |       0.3348 |      -0.0141 |       0.2499 | False        |
| HALLMARK_ANDROGEN_RESPONSE                 |      -0.022  |         0.0033 |      -0.0132 |       0.1144 |      -0.0037 |       0.5787 | False        |
| HALLMARK_IL6_JAK_STAT3_SIGNALING           |      -0.0404 |         0.0033 |      -0.0043 |       0.8036 |      -0.0072 |       0.6702 | False        |
| HALLMARK_INFLAMMATORY_RESPONSE             |      -0.0361 |         0.0056 |      -0.0042 |       0.7966 |      -0.0106 |       0.4833 | False        |
| HALLMARK_MTORC1_SIGNALING                  |      -0.0501 |         0.0056 |      -0.037  |       0.0085 |      -0.0385 |       0.0005 | True         |
| HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY   |      -0.0348 |         0.0056 |      -0.0169 |       0.1304 |      -0.0356 |       0.008  | False        |
| HALLMARK_E2F_TARGETS                       |      -0.066  |         0.0066 |      -0.055  |       0.0405 |      -0.0609 |       0.0045 | True         |
| HALLMARK_TNFA_SIGNALING_VIA_NFKB           |      -0.04   |         0.0107 |      -0.0011 |       0.9455 |      -0.024  |       0.1629 | False        |
| HALLMARK_KRAS_SIGNALING_UP                 |      -0.0256 |         0.0107 |      -0.008  |       0.5262 |      -0.0022 |       0.8441 | False        |
| HALLMARK_DNA_REPAIR                        |      -0.0332 |         0.0114 |      -0.0162 |       0.079  |      -0.0173 |       0.0725 | False        |
| HALLMARK_ESTROGEN_RESPONSE_EARLY           |      -0.0166 |         0.012  |       0.0114 |       0.1594 |      -0.0012 |       0.8661 | False        |
| HALLMARK_IL2_STAT5_SIGNALING               |      -0.0221 |         0.0135 |      -0.0014 |       0.912  |      -0.0073 |       0.4848 | False        |
| HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION |      -0.0501 |         0.02   |       0.0095 |       0.7136 |      -0.0225 |       0.2894 | False        |
| HALLMARK_OXIDATIVE_PHOSPHORYLATION         |      -0.0424 |         0.0202 |      -0.0255 |       0.058  |      -0.0245 |       0.096  | False        |
| HALLMARK_KRAS_SIGNALING_DN                 |       0.011  |         0.0204 |       0.0154 |       0.081  |       0.0087 |       0.0675 | False        |
| HALLMARK_APICAL_JUNCTION                   |      -0.0182 |         0.0223 |       0.0182 |       0.0955 |      -0.0009 |       0.9385 | False        |
| HALLMARK_TGF_BETA_SIGNALING                |      -0.0286 |         0.0275 |       0.003  |       0.8151 |      -0.0007 |       0.952  | False        |
| HALLMARK_APOPTOSIS                         |      -0.0191 |         0.0275 |       0.0055 |       0.5817 |      -0.005  |       0.5647 | False        |

## Variant: restricted (no KRAS/ALK wild-type)

Replicated sets: 5 of 50

| set                                        |   S_GSE31210 |   fdr_GSE31210 |   S_GSE13213 |   p_GSE13213 |   S_GSE72094 |   p_GSE72094 | replicated   |
|:-------------------------------------------|-------------:|---------------:|-------------:|-------------:|-------------:|-------------:|:-------------|
| HALLMARK_COMPLEMENT                        |      -0.0407 |         0.0075 |      -0.0124 |       0.3878 |      -0.016  |       0.2024 | False        |
| HALLMARK_MITOTIC_SPINDLE                   |      -0.0332 |         0.0075 |      -0.0042 |       0.6672 |      -0.015  |       0.0435 | False        |
| HALLMARK_PANCREAS_BETA_CELLS               |      -0.0313 |         0.0075 |      -0.0145 |       0.2144 |      -0.0161 |       0.0725 | False        |
| HALLMARK_HYPOXIA                           |      -0.0378 |         0.0075 |      -0.01   |       0.3763 |      -0.0155 |       0.1074 | False        |
| HALLMARK_PI3K_AKT_MTOR_SIGNALING           |      -0.0266 |         0.0075 |      -0.0174 |       0.06   |      -0.0152 |       0.026  | False        |
| HALLMARK_APICAL_SURFACE                    |      -0.0305 |         0.0075 |       0.0141 |       0.1839 |      -0.0133 |       0.1749 | False        |
| HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION |      -0.0617 |         0.0075 |       0.0004 |       0.9905 |      -0.0168 |       0.4453 | False        |
| HALLMARK_ANGIOGENESIS                      |      -0.0476 |         0.0075 |      -0.018  |       0.3158 |      -0.0058 |       0.7336 | False        |
| HALLMARK_BILE_ACID_METABOLISM              |       0.0217 |         0.0075 |       0.0102 |       0.3703 |       0.0207 |       0.009  | False        |
| HALLMARK_UNFOLDED_PROTEIN_RESPONSE         |      -0.0395 |         0.0075 |      -0.033  |       0.003  |      -0.0452 |       0.0005 | True         |
| HALLMARK_KRAS_SIGNALING_UP                 |      -0.0301 |         0.0136 |      -0.0088 |       0.5112 |      -0.0004 |       0.979  | False        |
| HALLMARK_INFLAMMATORY_RESPONSE             |      -0.0426 |         0.0146 |      -0.0073 |       0.6862 |      -0.0142 |       0.3578 | False        |
| HALLMARK_G2M_CHECKPOINT                    |      -0.0612 |         0.0154 |      -0.0539 |       0.0225 |      -0.0724 |       0.001  | True         |
| HALLMARK_MYC_TARGETS_V2                    |      -0.0566 |         0.0196 |      -0.0241 |       0.2214 |      -0.066  |       0.008  | False        |
| HALLMARK_MYC_TARGETS_V1                    |      -0.0565 |         0.02   |      -0.0369 |       0.0725 |      -0.0662 |       0.001  | False        |
| HALLMARK_IL2_STAT5_SIGNALING               |      -0.0248 |         0.0208 |      -0.0017 |       0.907  |      -0.007  |       0.5067 | False        |
| HALLMARK_E2F_TARGETS                       |      -0.0615 |         0.0208 |      -0.0571 |       0.0435 |      -0.0694 |       0.003  | True         |
| HALLMARK_TNFA_SIGNALING_VIA_NFKB           |      -0.0465 |         0.0208 |       0.0031 |       0.8551 |      -0.0237 |       0.1774 | False        |
| HALLMARK_IL6_JAK_STAT3_SIGNALING           |      -0.0425 |         0.0224 |      -0.0065 |       0.7466 |      -0.0143 |       0.3768 | False        |
| HALLMARK_APICAL_JUNCTION                   |      -0.0197 |         0.0325 |       0.0205 |       0.093  |       0.0032 |       0.7886 | False        |
| HALLMARK_ANDROGEN_RESPONSE                 |      -0.0182 |         0.0369 |      -0.0133 |       0.1419 |      -0.0004 |       0.9625 | False        |
| HALLMARK_SPERMATOGENESIS                   |      -0.012  |         0.0511 |      -0.0242 |       0.0185 |      -0.0219 |       0.006  | True         |
| HALLMARK_ALLOGRAFT_REJECTION               |      -0.0379 |         0.0587 |      -0.0186 |       0.3878 |      -0.0147 |       0.4543 | False        |
| HALLMARK_FATTY_ACID_METABOLISM             |       0.0212 |         0.0614 |       0.0073 |       0.5317 |       0.0065 |       0.4748 | False        |
| HALLMARK_ESTROGEN_RESPONSE_LATE            |      -0.013  |         0.0865 |       0.0033 |       0.6182 |      -0.008  |       0.1794 | False        |
| HALLMARK_APOPTOSIS                         |      -0.0177 |         0.0865 |       0.0083 |       0.4473 |      -0.0039 |       0.6652 | False        |
| HALLMARK_MTORC1_SIGNALING                  |      -0.0353 |         0.0962 |      -0.0398 |       0.011  |      -0.0381 |       0.0035 | True         |
| HALLMARK_PEROXISOME                        |       0.0176 |         0.1043 |       0.0107 |       0.2844 |       0.0118 |       0.1049 | False        |
| HALLMARK_UV_RESPONSE_UP                    |      -0.0156 |         0.1043 |       0.0119 |       0.1164 |      -0.0149 |       0.0235 | False        |
| HALLMARK_HEDGEHOG_SIGNALING                |      -0.018  |         0.1096 |       0.0216 |       0.0735 |       0.0173 |       0.1849 | False        |

