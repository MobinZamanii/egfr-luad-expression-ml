# EGFR-ML — Analysis Protocol (frozen before any modelling)

Commit this file before running Phase 3+. Later changes must be recorded as dated amendments.

## Data and labels
- Development cohort: GSE31210 (GPL570), primary lung tumours only (n=226). Normal lung (n=20) excluded.
- Target: EGFR mutant (1, n=127) vs EGFR wild-type (0, n=99).
- Wild-type = EGFR/KRAS/ALK-negative (68) + KRAS-mutant (20) + ALK-fusion (11).
  ASSUMPTION: EGFR/KRAS/ALK groups are mutually exclusive in this cohort. To verify in the original paper.
- Sensitivity analysis (pre-specified): mutant vs triple-negative only (drop KRAS+/ALK+).
- Outlier: GSM773601 flagged (low correlation). Policy: keep in the main analysis; report results with and without.

## External cohorts (never used for fitting, tuning or feature selection)
- GSE13213 (GPL6480, Agilent): primary external validation; all LUAD; 45 mutant / 72 wild-type.
- GSE11969 (GPL7015, Agilent): LUAD ("AD") only; rows with NA EGFR excluded. Used only if the patient-overlap check
  with GSE13213 shows the cohorts are independent; otherwise overlapping patients are removed from one cohort.
- GSE31852 (GPL6244, Affymetrix Gene ST): exploratory only (trial cohort, mixed histology, 20 mutants).
- All three differ in platform from GSE31210; none tests a non-Asian population (to confirm). Report as a limitation.

## Modelling rules
- Normalisation, batch handling, feature selection and tuning happen inside training folds (nested CV).
- Baselines: EGFR expression alone; a small known-gene panel.
- Metrics: ROC-AUC, PR-AUC, MCC, sensitivity/specificity, calibration; bootstrap CIs.
- No external-cohort performance is inspected before the model, gene list and threshold are frozen.

## Amendments
- 2026-11-22: Metadata matching (age, sex, survival days, status, EGFR) found 87 of 117 GSE13213 samples
  (74%) also in GSE11969, one-to-one. The two cohorts are NOT independent. GSE13213 remains the primary external cohort;
  GSE11969 may be used only after removing the matched samples, and never reported as a second independent confirmation.
  To confirm in the source papers. Overlap with GSE31210 not yet checked (metadata fields differ).
- 2026-11-22: After removing the matched samples GSE11969 keeps 76 samples of which only 3 are LUAD (0 mutant).
  GSE11969 is dropped from external validation. GSE72094 (Moffitt, 442 LUAD, EGFR annotated per its GEO description)
  is added as a candidate second external cohort, pending feasibility check (platform, label column, counts, overlap).
- 2026-11-22: Prior work reports an EGFR-mutation expression signature validated on independent datasets (see GSE31852 page).
- 2026-11-22: GSE72094 passes feasibility (442 LUAD; EGFR 47 mutant / 395 wild-type; column egfr_status).
  Mutation prevalence differs strongly from GSE31210 (~11% vs 56%): external PR-AUC is reported against the prevalence baseline,
  with calibration analysed separately. Earlier "0 overlap" results for GSE31852/GSE72094 were uninformative (field names did not
  match, rows were silently dropped); overlap code fixed to report comparable-sample counts.
- 2026-11-23: EDA on GSE31210: GSM accession order separates EGFR classes almost perfectly (wild-type first, mutant after
  ~GSM773638) and PC1 drifts with order inside each class. Whether this reflects a real processing batch is UNRESOLVED;
  scan dates from CEL headers will be analysed (python main.py batch). Until then within-cohort CV AUC is treated as
  potentially inflated and external validation is the primary evidence.
  Clinical findings (univariate): sex (OR male vs female 0.52) and pathological stage (IA 68% mutant, IB 48%, II 41%)
  associate with EGFR; smoking does not (smoking counts are exactly balanced, 123/123: possible sampling design).
  Pre-specified sensitivity analyses added: autosomal-only genes; stage-stratified and sex-stratified performance;
  with/without GSM773601; leave-one-batch-out validation if scan batches contain both classes.
  Novelty claims must be limited to what a systematic literature review supports; consider that signature as a baseline.
- 2026-11-23: CEL scan dates parsed for all 226 tumours (2009-10 to 2010-01, 4 monthly batches). Every batch contains both
  classes (>=10 each); AUC of scan time for the label is 0.60, so the GSM-accession separation of classes is a submission
  artefact, not a batch confound. PC1 nevertheless tracks scan time (Spearman 0.42) and stage (last 57 accessions are all
  stage IA). Mutant fraction rises across batches (~47% -> 67%): weak batch-label confounding.
  RULE: every within-cohort result is reported under BOTH repeated stratified CV and leave-one-scan-batch-out (LOBO).
  A large drop under LOBO is evidence of batch learning. Reference baselines (clinical; single EGFR gene; clinical+EGFR;
  batch-only negative control) are computed before any multi-gene model (python main.py baselines).
  Gene-level collapsing: one probe per gene = highest mean log2 expression (label-free); multi-gene probes dropped.
- 2026-11-23: BASELINES (GSE31210, n=226, prevalence 0.562). Single-gene EGFR (probe 201983_s_at, chosen label-free by highest mean):
  pooled AUC 0.776 (repeated CV) / 0.775 (LOBO). Clinical-only: 0.60 / 0.63. Clinical+EGFR: 0.787 / 0.789. Batch-only
  negative control: ~0.5. The signal does not drop under leave-one-batch-out.
  DECISION RULE (pre-specified): a multi-gene model is reported as better than the single-gene EGFR baseline only if the paired
  bootstrap 95% CI of the AUC difference excludes 0 under BOTH repeated CV and LOBO. Otherwise the result is reported as 'no
  demonstrable gain over EGFR expression alone'. Pre-filter (top-variance genes), scaling and hyper-parameter tuning run inside
  each training fold only. Per-fold selected genes and coefficients are saved for stability and interpretation analyses.

- 2026-11-23: PRIMARY MODEL pre-specified before the full run: elastic-net logistic regression
  (interpretable, yields a gene signature). enet/l2/svm/rf/gb are reported as comparators only.
  The primary model is not replaced after seeing results, whatever the ranking.

- 2026-11-24: FULL RUN RESULT (GSE31210, nested CV, 3 repeats). Pooled AUC: baseline EGFR 0.775; enet 0.857 (repeated) / 0.843 (LOBO);
  l2 0.862/0.859; svm 0.871/0.860; rf 0.845/0.851; gb 0.859/0.856. Primary model (enet) delta vs baseline: +0.082 [0.005, 0.154]
  repeated, +0.068 [-0.006, 0.140] LOBO -> DOES NOT satisfy the pre-specified rule (CI must exclude 0 under both schemes).
  Reported as such; the primary model is not replaced. l2/svm/gb satisfy the rule but are comparators (10 comparisons, lower CI
  bounds 0.005-0.025). Signature instability: enet selects ~868 genes/fold (Jaccard 0.24; 3 genes in all 15 folds); EGFR not among top genes.
  Sensitivity (OOF-based): gain over EGFR alone is concentrated in EGFR vs KRAS+/ALK+ tumours (AUC 0.93/0.95 vs 0.85/0.63) and in
  ever-smokers (0.89 vs 0.74), ~absent in never-smokers (0.81 vs 0.81) and small vs triple-negative (0.82 vs 0.78). Model score
  correlates with stage (-0.44) and scan batch (+0.31) about twice as strongly as the label does (-0.23, +0.13).
  PRE-SPECIFIED FOLLOW-UP VARIANTS (reported alongside, none replaces the primary): (a) EGFR vs triple-negative only (drop KRAS/ALK);
  (b) autosomal genes only; (c) expression-floor pre-filter (drop genes below the median mean-expression before the variance filter,
  motivated by noisy low-expressed genes and many LOC/LINC genes in the signatures); (d) with/without GSM773601.

- 2026-11-24: VARIANT RESULTS (pooled AUC repeated/LOBO; delta vs EGFR baseline). tn_only (EGFR vs triple-negative, n=194): enet 0.822/0.786
  (+0.046 [-0.038,0.132] / +0.005 [-0.080,0.089]); l2 0.836/0.807 -> gain over EGFR alone not demonstrable once KRAS+/ALK+ removed
  (limited power). exprfilt (expression-floor pre-filter): enet 0.874/0.876 (+0.099 [0.036,0.163] / +0.101 [0.033,0.170]); l2 0.867/0.879.
  autosomal (774 X/Y genes removed): enet 0.851/0.849; l2 0.867/0.866 -> no sex-gene shortcut.
  FREEZE POLICY for external validation: BOTH pipelines (primary; expression-floor variant) are frozen and evaluated unchanged on
  GSE13213 and GSE72094; both results are reported. The expression-floor variant was chosen among variants after seeing development-cohort
  results, so its development AUC is optimistically biased; only external AUC is unbiased. External cohorts are not used for any choice.
  Planned external analysis: performance stratified by KRAS status (KRAS columns exist in GSE13213 and GSE72094).
- 2026-11-27: PRE-VALIDATION FREEZE PLAN (written before any external performance has been computed).
  Shared gene universe: 16,072 genes common to GSE31210, GSE13213 and GSE72094 (built label-free by `build_external`).
  Harmonisation of external data (label-free): PRIMARY = per-gene z-score within the external cohort; SENSITIVITY = within-sample
  percentile rank over the shared universe, then per-gene z-score (models for this arm are trained on rank-transformed development data).
  Frozen models (trained on all 226 development tumours, hyper-parameters by inner 5-fold CV, saved with SHA-256 in
  results/frozen/frozen_manifest.json): enet_primary (PRIMARY hypothesis-testing model), enet_exprfilt (secondary),
  l2_primary and l2_exprfilt (comparators), and the single-gene EGFR logistic baseline, each under both harmonisations.
  External cohorts: GSE13213 (n=117; 45 mutant/72 wild-type) and GSE72094 (n=442; 47/395). GSE11969 is excluded (overlap), GSE31852 is
  not used for any decision. No external-cohort information is used for any modelling choice.
  PRIMARY HYPOTHESIS: AUC(enet_primary, z-score) > AUC(egfr_baseline, z-score) in EACH external cohort, judged by the paired bootstrap 95% CI
  of the AUC difference excluding 0. If not met in a cohort, the result is reported as 'no demonstrable gain over EGFR expression alone'.
  All frozen models are reported, not only the best. Point metrics use the fixed threshold 0.5 (not tuned); calibration slope/intercept and
  the prevalence shift (56% development vs ~38% GSE13213 vs ~11% GSE72094) are reported; any recalibration is post hoc and labelled so.
  KRAS-stratified AUCs (EGFR-mutant vs KRAS-mutant wild-type and vs KRAS-wild-type wild-type) are descriptive.
  RUN DISCIPLINE: `freeze` -> commit/save this protocol -> `validate_external` once. After seeing external results no model, gene list,
  harmonisation or threshold may change. A code bug found later is documented here and the run repeated with the SAME frozen models only.
  Known researcher degrees of freedom already spent on the development cohort: ~15 pipeline variants evaluated (see amendments above).
- 2026-11-27 (second entry): TECHNICAL INCIDENT, BEFORE ANY RESULT WAS SEEN. The first call of `validate_external` crashed before computing
  any score, metric or report: an external gene matrix contained missing values (NaN) and the frozen logistic models reject NaN.
  No performance number was produced or inspected. CODE-ONLY FIX: within the external cohort, missing entries of each model gene are
  median-imputed (label-free) before z-scoring; a gene with no data at all becomes neutral (0); the share of imputed entries is reported
  per model and cohort (above 10% = interpret with caution). Frozen models, SHA-256 hashes, gene lists, harmonisation, threshold and
  decision rules are UNCHANGED. The run is repeated with the same frozen models; the earlier commit keeps the pre-fix code.
- 2026-11-29: POST-VALIDATION EXPLORATORY ANALYSES (not pre-specified; descriptive; no model changed): interpretation of frozen
  linear models (coefficients, direction replication, group contrasts), Hallmark pathway analysis (competitive sample-permutation test,
  with and without KRAS/ALK restriction and with stage-stratified permutations) and a proliferation-confounding check
  (E2F_TARGETS + G2M_CHECKPOINT score). MSigDB release v2026.2.Hs. Findings are hypotheses, reported as exploratory.
