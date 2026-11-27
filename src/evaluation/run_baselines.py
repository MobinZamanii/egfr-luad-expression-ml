from __future__ import annotations
from pathlib import Path
import pandas as pd
from .cv import evaluate
from ..models.baselines import batch_only_model, clinical_model, clinical_plus_gene_model, single_gene_model

def fmt_ci(ci):
    return f"[{ci[0]:.3f}, {ci[1]:.3f}]"

def run_baselines(X_genes: pd.DataFrame, tab: pd.DataFrame, out_csv: Path, out_md: Path, gene="EGFR",
                  n_repeats=10, seed=0) -> pd.DataFrame:
    data = tab.copy()
    if gene in X_genes.columns:
        data[gene] = X_genes.loc[data.index, gene]
    y = data["label"].values
    have_batch = "scan_batch" in data.columns and data["scan_batch"].notna().all()
    models = {"clinical (sex, smoking, stage, age)": clinical_model(),
              f"single gene ({gene})": single_gene_model(gene) if gene in data.columns else None,
              f"clinical + {gene}": clinical_plus_gene_model(gene) if gene in data.columns else None,
              "scan batch only (negative control)": batch_only_model() if have_batch else None}
    rows, folds_all = [], []
    for name, model in models.items():
        if model is None:
            continue
        for scheme in ("repeated", "lobo"):
            if scheme == "lobo" and not have_batch:
                continue
            if name.startswith("scan batch only") and scheme == "lobo":
                continue                                   # unseen batch -> undefined by construction
            folds, summ, _ = evaluate(model, data, y, scheme, groups=data["scan_batch"].values if have_batch else None,
                                      n_repeats=n_repeats, seed=seed)
            folds.insert(0, "model", name); folds.insert(1, "scheme", scheme)
            folds_all.append(folds)
            rows.append({"model": name, **summ})
    res = pd.DataFrame(rows)
    Path(out_csv).parent.mkdir(parents=True, exist_ok=True)
    pd.concat(folds_all).to_csv(out_csv, index=False)
    L = ["# Baseline models (no feature selection; no tuning)", "",
         f"- n = {len(y)}, prevalence of mutant = {y.mean():.3f}",
         "- 'repeated' = 5-fold stratified x 10 repeats; 'lobo' = leave-one-scan-batch-out",
         "- pooled AUC / PR-AUC = out-of-fold predictions averaged over repeats; 95% CI by bootstrap over samples", ""]
    show = res.assign(pooled_auc_ci=res["pooled_auc_ci"].map(fmt_ci), pooled_pr_auc_ci=res["pooled_pr_auc_ci"].map(fmt_ci))
    cols = ["model", "scheme", "fold_auc_mean", "fold_auc_sd", "pooled_auc", "pooled_auc_ci", "pooled_pr_auc",
            "pooled_pr_auc_ci", "mean_mcc", "mean_sens", "mean_spec", "mean_brier"]
    L += [show[cols].round(3).to_markdown(index=False), "",
          "PR-AUC must be compared with the prevalence baseline (= prevalence)."]
    Path(out_md).write_text("\n".join(L) + "\n")
    return res
