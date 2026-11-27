# EGFR-ML

Cross-cohort generalization and explainable ML for EGFR mutation prediction in lung
adenocarcinoma from transcriptomic data. See `reports/` for generated audits.

## Phase 1 — Data Acquisition & Audit
```bash
pip install -r requirements.txt
python main.py phase1 --offline # (manual file in data/raw) or without --offline to download GSE31210, extract metadata/labels, quality report
python main.py feasibility    # check GSE13213 / GSE11969 / GSE31852 for EGFR labels + platform
pytest -q
python main.py eda            # Phase 2: log2, PCA, confounder analysis (needs phase1 outputs)
python main.py batch          # Phase 2: accession-order and CEL scan-date batch diagnostics
python main.py build          # Phase 3: probe->gene mapping, model table (downloads GPL570 annotation if missing)
python main.py baselines      # Phase 3: clinical / EGFR-gene / batch-only baselines under repeated CV and LOBO
python main.py models --quick # Phase 4-5: nested-CV multi-gene models (enet; add --models enet,l2,svm,rf,gb)
python main.py sensitivity    # stratified AUC / driver-group / covariate analysis from saved OOF predictions
```
Outputs: `data/processed/*_expression_raw.csv.gz`, `data/metadata/*_metadata.csv`,
`data/metadata/*_labels.csv`, `reports/*_quality.md`, `reports/external_feasibility.md`.

**Before Phase 2:** read the "label values" printed by `phase1` and confirm the EGFR
label parsing is correct on the real data.

Methodological rules: feature selection, normalisation, batch correction and tuning must
happen inside training folds only (nested CV). External cohorts are never used for fitting.
