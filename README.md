# egfr-luad-expression-ml

Leakage-controlled machine learning for **EGFR mutation prediction from lung adenocarcinoma gene expression**:
nested and batch-aware validation, frozen-model testing on independent cohorts and platforms, and calibration.

This repository contains the full analysis code, the written protocol with its dated amendment log, the frozen model files
(with SHA-256 hashes) and the scripts that produce every table and figure of the accompanying manuscript.

> **Status:** research code accompanying a manuscript draft. Not a clinical tool.

## What this project does

| Question | Where it is answered |
|---|---|
| How well does EGFR expression alone separate EGFR-mutant from wild-type tumours? | `baselines` |
| Does a multi-gene model beat it under leakage-free, batch-aware validation? | `models`, `sensitivity` |
| Does the model, frozen before testing, generalise to other cohorts and platforms, and are its probabilities usable? | `freeze`, `validate_external` |
| What do the models rely on, and is it EGFR-specific? | `explain`, `pathways`, `proliferation` |

Design principles (all documented in `reports/PROTOCOL.md`):

- every data-dependent step (variance filter, scaling, tuning) runs **inside the training folds**;
- every within-cohort result is reported under **both** repeated stratified CV **and** leave-one-scan-batch-out (LOBO);
- the **simplest baseline** (EGFR expression alone) and a batch-only negative control are always reported;
- a decision rule and the primary model were fixed **before** the full run; models were **frozen and committed before** any external score was computed;
- analyses done after external validation are labelled exploratory.

## Data

Public data only. Nothing is redistributed here.

| Cohort | Role | GEO | Platform |
|---|---|---|---|
| Okayama et al. 2012 | development (226 tumours) | GSE31210 | GPL570 (Affymetrix HG-U133 Plus 2.0) |
| Tomida et al. 2009 | external 1 (117 tumours) | GSE13213 | GPL6480 (Agilent) |
| Schabath et al. 2016 | external 2 (442 tumours) | GSE72094 | GPL15048 (custom Affymetrix) |
| screened, not used for decisions | | GSE11969 (overlaps GSE13213), GSE31852 | |

Download with a browser (or let the code download when your network allows) and place in `data/raw/`:

```
data/raw/GSE31210_series_matrix.txt.gz     (and the same pattern for GSE13213, GSE72094, GSE11969, GSE31852)
data/raw/GPL570.annot.gz                   platform annotation, file name must start with the GPL number
data/raw/GPL6480*  data/raw/GPL15048*      annotation / full table of the external platforms
data/raw/GSE31210_RAW/*.CEL.gz             only for scan dates (batch analysis)
data/raw/h.all.v2026.2.Hs.symbols.gmt      MSigDB Hallmark (free registration), only for pathways
```

## Installation

```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1      macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
pytest -q            # about 4 minutes; all tests use synthetic data
```

Developed with Python 3.12 and 3.13. Exact versions used for the paper: `requirements-lock.txt` (create with `pip freeze`).

## Reproducing the analysis

Run from the repository root, in this order. Commands read `configs/phase1.yaml`.

```bash
# 1. Development cohort: load, label, quality report
python main.py phase1                  # add --offline to forbid downloads
python main.py feasibility             # which external cohorts have EGFR labels / compatible platforms
python main.py overlap                 # patient overlap between external cohorts (metadata matching)

# 2. Exploratory analysis and batch structure
python main.py eda
python main.py batch                   # scan dates from CEL headers, accession-order artefact

# 3. Features and baselines
python main.py build                   # probe -> gene mapping, model table
python main.py baselines               # EGFR alone / clinical / clinical+EGFR / batch-only, repeated CV and LOBO

# 4. Multi-gene models in nested CV (long: tens of minutes to hours)
python main.py models --models enet,l2,svm,rf,gb --repeats 3
python main.py models --models enet,l2 --repeats 3 --exclude-groups KRAS,ALK --tag tn_only
python main.py models --models enet,l2 --repeats 3 --min-expr-quantile 0.5 --tag exprfilt
python main.py models --models enet,l2 --repeats 3 --exclude-sex-genes --tag autosomal
python main.py sensitivity             # stratified AUC, driver-group contrasts (add --tag <name> for a variant)

# 5. Freeze, then validate externally ONCE
python main.py build_external          # gene matrices of the external cohorts, shared gene universe
python main.py freeze                  # fits and hashes the frozen models -> results/frozen/
git add reports/PROTOCOL.md results/frozen && git commit -m "Freeze models and protocol before external validation"
python main.py validate_external       # writes reports/external_validation.md and calibration figures

# 6. Exploratory analyses after validation (labelled post hoc)
python main.py explain
python main.py pathways --gmt data/raw/h.all.v2026.2.Hs.symbols.gmt                 # add --strata stage --tag stage
python main.py proliferation --gmt data/raw/h.all.v2026.2.Hs.symbols.gmt

# 7. Manuscript figures
python scripts/make_manuscript_figures.py --img-dir figures --out manuscript_figures
```

`validate_external` refuses to run if a frozen model file no longer matches its hash in `results/frozen/frozen_manifest.json`.

## Repository layout

```
configs/        phase1.yaml (paths, cohorts, settings)
src/data/       download, series-matrix loader, metadata/label parsing, CEL scan dates, overlap check
src/analysis/   EDA and batch diagnostics
src/preprocessing/  probe-to-gene mapping, development and external dataset builders
src/models/     baselines, penalised/tree models with in-fold pipelines, frozen models
src/evaluation/ CV schemes and metrics, nested-CV runner, sensitivity, external validation, interpretation, pathways
tests/          pytest suite (synthetic data)
reports/        PROTOCOL.md (protocol + dated amendments), generated reports
results/        generated tables; results/frozen/ holds the frozen models and hash manifest
docs/           related-work notes
scripts/        manuscript figure script
```

## Frozen models

`results/frozen/` contains ten files: elastic net and L2 logistic regression, each with and without a label-free expression floor,
under two harmonisations (per-gene z-score within the external cohort; within-sample rank then z-score), plus the single-gene EGFR baselines,
the coefficient tables, and `frozen_manifest.json` with SHA-256 hashes, the shared gene universe and the protocol hash.

## Main results (see the manuscript for intervals and caveats)

| | EGFR expression alone | Primary elastic net |
|---|---|---|
| Development, repeated CV / LOBO (pooled AUC) | 0.775 / 0.775 | 0.857 / 0.843 |
| External GSE13213 (AUC) | 0.683 | 0.821 |
| External GSE72094 (AUC) | 0.772 | 0.868 |

The primary model did **not** satisfy the pre-specified rule under LOBO in development; it did satisfy the external hypothesis in both cohorts.
Predicted probabilities were **not calibrated** under the change in mutation prevalence. Signatures were not unique across pipelines.

## What this repository does not claim

- that EGFR status can newly be predicted from expression (earlier work exists; see `docs/related_work.md`);
- a new biomarker, or readiness for clinical use;
- generalisation to populations or stages not studied (two of three cohorts are from Japan; the development cohort is stage I to II).

## Protocol and deviations

`reports/PROTOCOL.md` records every decision with a date, including the one technical incident (a code-only fix for missing values
in GSE13213 before any performance number had been seen) and the list of exploratory analyses added after validation.

## Citation

[INSERT: manuscript citation and archive DOI (e.g. Zenodo) once available]

## License

[INSERT: e.g. MIT for the code. Data remain under the terms of GEO, the original studies and MSigDB.]

## Acknowledgements

Parts of the code were written with the help of an AI assistant; the authors ran, checked and are responsible for all analyses
[adapt to the journal's policy].
