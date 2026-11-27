from __future__ import annotations
import time
from pathlib import Path
import numpy as np
import pandas as pd
from .cv import evaluate, paired_auc_diff
from .stability import selection_stability
from ..models.baselines import single_gene_model
from ..models.gene_models import GenePipeline

def _ci(ci):
    return f"[{ci[0]:.3f}, {ci[1]:.3f}]"

def run_models(X: pd.DataFrame, tab: pd.DataFrame, models, out_dir: Path, out_md: Path, gene="EGFR",
               n_repeats=3, n_prefilter=3000, quick=False, seed=0, n_jobs=-1, exclude_groups=(), min_expr_quantile=0.0,
               exclude_genes=(), tag="") -> pd.DataFrame:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tab = tab.loc[X.index]
    if exclude_groups and "driver_group" in tab.columns:
        keep = ~tab["driver_group"].astype(str).isin(list(exclude_groups))
        X, tab = X.loc[keep.values], tab.loc[keep.values]
    drop = [g for g in exclude_genes if g in X.columns and g != gene]
    if drop:
        X = X.drop(columns=drop)
    y = tab["label"].values
    have_batch = "scan_batch" in tab.columns and tab["scan_batch"].notna().all()
    groups = tab.loc[X.index, "scan_batch"].values if have_batch else None
    schemes = ["repeated"] + (["lobo"] if have_batch else [])
    rows, stab_blocks = [], []
    base_oof = {}
    for scheme in schemes:                       # EGFR single-gene baseline on identical splits
        _, summ, oof = evaluate(single_gene_model(gene), X, y, scheme, groups, n_repeats=n_repeats, seed=seed)
        base_oof[scheme] = np.nanmean(oof, axis=0)
        rows.append({"model": f"baseline: single gene {gene}", **summ, "delta_vs_baseline": "-", "mean_genes": 1.0})
    for name in models:
        for scheme in schemes:
            t0 = time.time()
            est = GenePipeline(model=name, n_prefilter=n_prefilter, quick=quick, seed=seed, n_jobs=n_jobs,
                               min_expr_quantile=min_expr_quantile)
            arts = []
            def collect(m, tr, te):
                c = m.coef_series()
                return {"best_params": str(m.best_params_), "inner_auc": m.inner_auc_,
                        "coef": c[c.abs() > 1e-8] if (c is not None and name == "enet") else None,
                        "n_selected": int((c.abs() > 1e-8).sum()) if c is not None else np.nan}
            folds, summ, oof = evaluate(est, X, y, scheme, groups, n_repeats=n_repeats, seed=seed,
                                        collect=collect, artifacts=arts)
            mean_oof = np.nanmean(oof, axis=0)
            diff = paired_auc_diff(y, mean_oof, base_oof[scheme], seed=seed)
            pd.DataFrame({"sample": X.index, "label": y, "oof_pred_mean": mean_oof}).to_csv(
                out_dir / f"{name}_{scheme}_oof.csv", index=False)
            folds.assign(best_params=[a["best_params"] for a in arts], inner_auc=[a["inner_auc"] for a in arts],
                         n_selected=[a["n_selected"] for a in arts]).to_csv(out_dir / f"{name}_{scheme}_folds.csv", index=False)
            vals = [a["n_selected"] for a in arts if not pd.isna(a["n_selected"])]
            sel_n = float(np.mean(vals)) if vals else np.nan
            rows.append({"model": name, **summ,
                         "delta_vs_baseline": f"{diff['delta_auc']:+.3f} {_ci(diff['ci'])} P(better)={diff['prob_model_better']:.2f}",
                         "mean_genes": sel_n})
            coefs = [a["coef"] for a in arts if a.get("coef") is not None]
            if coefs:
                top, ssum, full = selection_stability(coefs)
                full.to_csv(out_dir / f"{name}_{scheme}_gene_stability.csv", index=False)
                pd.DataFrame([{"fold": a["fold"], "gene": g, "coef": v} for a in arts if a.get("coef") is not None
                              for g, v in a["coef"].items()]).to_csv(out_dir / f"{name}_{scheme}_fold_coefs.csv", index=False)
                stab_blocks.append((name, scheme, ssum, top))
            print(f"[{name}/{scheme}] done in {time.time()-t0:.0f}s  pooled AUC {summ['pooled_auc']:.3f}")
    res = pd.DataFrame(rows)
    res.to_csv(out_dir / "summary.csv", index=False)
    L = ["# Multi-gene models (nested CV: pre-filter, scaling and tuning inside each training fold)", "",
         f"- n = {len(y)}, prevalence = {y.mean():.3f}; outer repeats = {n_repeats}; pre-filter = top {n_prefilter} variance genes (per training fold)",
         f"- quick mode: {quick}",
         f"- variant '{tag or 'primary'}': excluded driver groups={list(exclude_groups)}; genes removed={len(drop)}; "
         f"expression-floor quantile={min_expr_quantile}", "- delta = AUC(model) - AUC(single-gene EGFR baseline), paired bootstrap 95% CI over samples", ""]
    show = res.assign(pooled_auc_ci=res["pooled_auc_ci"].map(_ci), pooled_pr_auc_ci=res["pooled_pr_auc_ci"].map(_ci))
    cols = ["model", "scheme", "fold_auc_mean", "fold_auc_sd", "pooled_auc", "pooled_auc_ci", "pooled_pr_auc",
            "mean_mcc", "mean_brier", "mean_genes", "delta_vs_baseline"]
    L += [show[cols].round(3).to_markdown(index=False), ""]
    for name, scheme, ssum, top in stab_blocks:
        L += [f"## Gene stability: {name} / {scheme}", "", f"- {ssum}", "", top.round(3).to_markdown(index=False), ""]
    L += ["Interpretation rules: a model only counts as better than the baseline if the delta CI excludes 0 under BOTH "
          "schemes; a gap between repeated and LOBO suggests batch learning."]
    Path(out_md).write_text("\n".join(L) + "\n")
    return res
