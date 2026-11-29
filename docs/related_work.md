# Related work: working notes (EGFR-ML)

Status legend: VERIFIED = a source was opened/seen in this project and the statement below matches it (still re-read the full paper before citing);
TO VERIFY = from general knowledge, not checked here. Do not cite anything marked TO VERIFY without reading it.

## A. Prior work predicting EGFR mutation from expression (limits any novelty claim)
| Work | What it did (paraphrased) | Status |
|---|---|---|
| Kim et al., JCI Insight (2026), "RAS signaling in lung adenocarcinoma is defined by lineage context and DUSP4 loss" (insight.jci.org/articles/view/200912) | EGFR-mutation expression signature (~1,020 genes) reported with AUC 0.83-0.95 across cohorts/technologies; a subset of RAS-mutant tumours looks EGFR-like; oxidative-stress-related KRAS state; lineage (bronchioid) context | VERIFIED from search snippets only; read full text |
| Scientific Reports (2020) 10: s41598-020-63200-7, "EGFR impact score" | Expression-based score from up/down-regulated genes; ALK added to the down-regulated group; tested on GSE31210 and GSE11969 | VERIFIED from snippet; check exact title/authors |
| 93-gene EGFR-mutation signature, 195 lung adenocarcinomas (news item, Jan 2010) | Early expression signature validated in several cohorts | Press item only; find the original paper |
| 72-gene EGFR-mutation signature validated in four independent datasets (GSE31852 page) | Prior signature linked to the GSE31852 dataset | Dataset page only; find the paper |
| Planck et al., PLoS ONE (2013), PMC3812039 | Eight microarray cohorts with EGFR/KRAS status; reports only a modest overall effect of EGFR/KRAS status on the LUAD transcriptome | VERIFIED from snippets |

## B. Source cohorts
| Cohort | Reference | Verified facts |
|---|---|---|
| GSE31210 (development) | Okayama et al., Cancer Res 2012;72(1):100-111, doi:10.1158/0008-5472.CAN-11-1403 | 226 primary stage I-II lung adenocarcinomas with known EGFR/KRAS/ALK status; 79 tumours without EGFR/KRAS mutation = 11 ALK-positive + 36 (group A) + 32 (group B) triple-negative; 127 + 20 + 79 = 226 (consistent with mutually exclusive groups); ALK itself is among genes up-regulated in ALK-positive tumours |
| GSE13213 | Tomida et al., J Clin Oncol 2009;27(17):2793-2799 | Aichi Cancer Center (Japan), 117 lung adenocarcinomas, Agilent whole-genome arrays (~41,000 probes) |
| GSE72094 | Schabath et al., Oncogene 2016;35(24):3209-3216, doi:10.1038/onc.2015.375 | Moffitt Cancer Center (USA), 442 resected lung adenocarcinomas, EGFR mutation 10.6%, KRAS 34.8% |
| GSE11969 / GSE31852 | not reviewed | GSE11969 overlaps GSE13213 (this project, metadata match); GSE31852 is a trial cohort |

Open checks: (1) confirm in the Okayama paper that EGFR/KRAS/ALK groups are mutually exclusive; (2) any patient overlap between GSE31210 and GSE13213
(different institutions suggest independence, but this is unverified); (3) population composition of GSE72094 (metadata column `race`).

## C. Methodological references to cite (TO VERIFY: from general knowledge)
- Ambroise C, McLachlan GJ. Selection bias in gene extraction on the basis of microarray gene-expression data. PNAS 2002;99:6562-6566.
- Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics 2006;7:91.
- Collins GS et al. TRIPOD+AI statement. BMJ 2024;385:e078378.
- Leek JT et al. Tackling the widespread and critical impact of batch effects in high-throughput data. Nat Rev Genet 2010;11:733-739.
- Subramanian A et al. GSEA. PNAS 2005;102:15545-15550. Liberzon A et al. MSigDB hallmark gene set collection. Cell Syst 2015;1:417-425 (VERIFIED existence via PubMed snippet).

## D. What the project can and cannot claim
- CAN: pre-registered, leakage-free evaluation with leave-one-batch-out; frozen-model validation on two cohorts with different platforms; the gain over EGFR expression alone depends partly on KRAS/ALK separation; calibration does not transfer.
- CANNOT: novelty of "EGFR status can be predicted from expression"; a new biomarker; population generalisation (two of three cohorts are Japanese; GSE72094 composition unchecked); clinical readiness.
