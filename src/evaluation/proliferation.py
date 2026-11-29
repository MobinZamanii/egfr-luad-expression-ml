"""Is the frozen model just a proliferation (or stage/lineage) detector?

Proliferation score = mean within-cohort z-score of the genes in the E2F_TARGETS and G2M_CHECKPOINT Hallmark sets
(defined BEFORE looking at model behaviour; label-free). Descriptive; no model is changed.
Development uses out-of-fold CV predictions (honest); external cohorts use the frozen-model scores."""
from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from ..models.frozen import cohort_zscore

SETS = ("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")

def proliferation_genes(sets: dict, names=SETS) -> list[str]:
    g = set()
    for n in names:
        g |= set(sets.get(n, []))
    return sorted(g)

def proliferation_score(X: pd.DataFrame, genes, miss_max=0.10) -> pd.Series:
    cols = [g for g in genes if g in X.columns]
    sub = X[cols]
    sub = sub.loc[:, sub.isna().mean() <= miss_max]
    sub = sub.fillna(sub.median())
    return cohort_zscore(sub).mean(axis=1)

def _auc(y, s):
    y = np.asarray(y)
    return float(roc_auc_score(y, s)) if len(np.unique(y)) == 2 and len(y) >= 10 else np.nan

def check_one(label: str, y, model_score, prolif, min_each=5) -> tuple[dict, pd.DataFrame]:
    y = np.asarray(y).astype(int); m = np.asarray(model_score, float); pr = np.asarray(prolif, float)
    def rho(a, b):
        return round(float(stats.spearmanr(a, b)[0]), 3) if len(a) > 10 else np.nan
    row = {"cohort/model": label, "n": len(y), "n_mutant": int(y.sum()), "AUC_model": round(_auc(y, m), 3),
           "AUC_proliferation_score(mutant>wt)": round(_auc(y, pr), 3),
           "rho(model,prolif)_all": rho(m, pr), "rho_within_mutant": rho(m[y == 1], pr[y == 1]),
           "rho_within_wildtype": rho(m[y == 0], pr[y == 0])}
    terc = pd.qcut(pd.Series(pr).rank(method="first"), 3, labels=["low", "mid", "high"])
    rows, num, den = [], 0.0, 0.0
    for t in ["low", "mid", "high"]:
        k = (terc == t).values
        n1, n0 = int((y[k] == 1).sum()), int((y[k] == 0).sum())
        a = _auc(y[k], m[k]) if min(n1, n0) >= min_each else np.nan
        rows.append({"cohort/model": label, "proliferation tertile": t, "n": int(k.sum()), "n_mutant": n1, "n_wildtype": n0,
                     "AUC_model_within": round(a, 3) if a == a else np.nan, "mutant_fraction": round(n1 / max(k.sum(), 1), 3)})
        if a == a:
            num += a * k.sum(); den += k.sum()
    row["AUC_model_stratified(mean of tertiles)"] = round(num / den, 3) if den else np.nan
    return row, pd.DataFrame(rows)

def write_report(rows: list[dict], tables: list[pd.DataFrame], out_md):
    L = ["# Is the model a proliferation detector? (descriptive)", "",
         f"- proliferation score = mean z of genes in {', '.join(SETS)} (within cohort)",
         "- development: out-of-fold CV predictions; external: frozen-model scores",
         "- if the model were only proliferation, AUC within each proliferation tertile would fall to ~0.5", "",
         "## Summary", "", pd.DataFrame(rows).to_markdown(index=False), "",
         "## Model AUC inside proliferation tertiles", "", pd.concat(tables).to_markdown(index=False), ""]
    from pathlib import Path
    Path(out_md).write_text("\n".join(L) + "\n")
