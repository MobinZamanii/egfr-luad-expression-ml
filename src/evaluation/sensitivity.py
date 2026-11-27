"""Sensitivity analyses computed from saved out-of-fold (OOF) predictions: no refitting needed."""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from .cv import evaluate, paired_auc_diff
from ..models.baselines import single_gene_model

def _auc(y, p):
    y = np.asarray(y)
    return float(roc_auc_score(y, p)) if len(np.unique(y)) == 2 else np.nan

def stratified_table(y, p_model, p_base, strata: pd.Series, var: str, min_each=5, n_boot=500, seed=0) -> pd.DataFrame:
    rows = []
    y = np.asarray(y)
    for lv in sorted(strata.dropna().astype(str).unique()):
        m = (strata.astype(str) == lv).values
        n1, n0 = int((y[m] == 1).sum()), int((y[m] == 0).sum())
        row = {"variable": var, "level": lv, "n": int(m.sum()), "n_mutant": n1, "n_wildtype": n0,
               "auc_model": np.nan, "auc_baseline": np.nan, "delta": np.nan, "delta_ci_low": np.nan, "delta_ci_high": np.nan}
        if min(n1, n0) >= min_each:
            d = paired_auc_diff(y[m], p_model[m], p_base[m], n_boot=n_boot, seed=seed)
            row.update({"auc_model": _auc(y[m], p_model[m]), "auc_baseline": _auc(y[m], p_base[m]),
                        "delta": d["delta_auc"], "delta_ci_low": d["ci"][0], "delta_ci_high": d["ci"][1]})
        rows.append(row)
    return pd.DataFrame(rows)

def driver_pairs(tab: pd.DataFrame, p_model, p_base) -> pd.DataFrame:
    rows = []
    g = tab["driver_group"].astype(str).values
    for other in sorted(set(g) - {"EGFR", "nan"}):
        m = (g == "EGFR") | (g == other)
        yy = (g[m] == "EGFR").astype(int)
        rows.append({"EGFR vs": other, "n_other": int((g == other).sum()), "auc_model": _auc(yy, p_model[m]),
                     "auc_baseline": _auc(yy, p_base[m])})
    return pd.DataFrame(rows)

def mean_pred_by_group(tab, p_model, p_base, col="driver_group") -> pd.DataFrame:
    d = pd.DataFrame({"group": tab[col].astype(str).values, "model": p_model, "baseline": p_base})
    return d.groupby("group").agg(n=("model", "size"), mean_p_model=("model", "mean"), mean_p_baseline=("baseline", "mean")).round(3)

def prediction_correlations(tab: pd.DataFrame, p_model, y=None) -> pd.DataFrame:
    """Spearman of the model score with covariates, next to the label's own correlation and the within-class values.
    Within-class correlation removes what is explained by the label: a large value means the model encodes the covariate itself."""
    rows = []
    cand = {}
    if "stage" in tab:
        cand["stage (IA<IB<II)"] = tab["stage"].astype(str).map({"IA": 0, "IB": 1, "II": 2})
    if "sex" in tab:
        cand["female"] = (tab["sex"].astype(str).str.lower() == "female").astype(float)
    if "age" in tab:
        cand["age"] = pd.to_numeric(tab["age"], errors="coerce")
    if "scan_batch" in tab:
        order = {b: i for i, b in enumerate(sorted(tab["scan_batch"].dropna().unique()))}
        cand["scan batch (ordinal)"] = tab["scan_batch"].map(order)
    y = None if y is None else np.asarray(y)
    def rho(a, b):
        ok = ~(pd.isna(a) | pd.isna(b))
        if ok.sum() < 10 or pd.Series(np.asarray(a)[ok]).nunique() < 2 or pd.Series(np.asarray(b)[ok]).nunique() < 2:
            return np.nan, np.nan
        r, p = stats.spearmanr(np.asarray(a)[ok], np.asarray(b)[ok])
        return round(float(r), 3), float(p)
    for k, v in cand.items():
        v = v.values
        r, p = rho(v, p_model)
        row = {"variable": k, "rho_with_score": r, "p": p}
        if y is not None:
            row["rho_label_itself"] = rho(v, y)[0]
            row["rho_score_within_mutant"] = rho(v[y == 1], p_model[y == 1])[0]
            row["rho_score_within_wildtype"] = rho(v[y == 0], p_model[y == 0])[0]
        rows.append(row)
    return pd.DataFrame(rows)

def run_sensitivity(X: pd.DataFrame, tab: pd.DataFrame, models_dir: Path, out_md: Path, model="enet",
                    gene="EGFR", repeats=3, seed=0) -> dict:
    """Works for any variant directory: X/tab are restricted to the samples present in the saved OOF file
    (so 'tn_only' variants that dropped KRAS/ALK are analysed on exactly their own samples)."""
    L = [f"# Sensitivity analyses for '{model}' from {models_dir} (saved out-of-fold predictions)", "",
         f"- baseline = single gene {gene}, recomputed on identical splits (seed {seed}, {repeats} repeats)", ""]
    out = {}
    for scheme in ("repeated", "lobo"):
        f = Path(models_dir) / f"{model}_{scheme}_oof.csv"
        if not f.exists():
            continue
        oof = pd.read_csv(f).set_index("sample")
        Xs, ts = X.loc[oof.index], tab.loc[oof.index]
        have_batch = "scan_batch" in ts.columns and ts["scan_batch"].notna().all()
        if scheme == "lobo" and not have_batch:
            continue
        y = ts["label"].values
        p_m = oof["oof_pred_mean"].values
        _, _, ob = evaluate(single_gene_model(gene), Xs, y, scheme, ts["scan_batch"].values if have_batch else None,
                            n_repeats=repeats, seed=seed)
        p_b = np.nanmean(ob, axis=0)
        L += [f"## Scheme: {scheme} (n = {len(y)})", ""]
        parts = []
        for var in ("stage", "sex", "smoking", "scan_batch"):
            if var in ts.columns:
                parts.append(stratified_table(y, p_m, p_b, ts[var], var, seed=seed))
        if parts:
            L += ["### AUC within strata (min 5 per class)", "", pd.concat(parts).round(3).to_markdown(index=False), ""]
        if "driver_group" in ts.columns:
            L += ["### EGFR-mutant vs each other driver group (model score as the discriminator)", "",
                  driver_pairs(ts, p_m, p_b).round(3).to_markdown(index=False), "",
                  "### Mean predicted probability by driver group", "", mean_pred_by_group(ts, p_m, p_b).to_markdown(), ""]
        L += ["### Correlation of the model score with covariates", "",
              prediction_correlations(ts, p_m, y).round(4).to_markdown(index=False), ""]
        out[scheme] = True
    L += ["Reading guide: rho_score_within_* removes what the label explains; a large value means the model encodes the "
          "covariate itself. AUC that collapses inside a stratum suggests the gain is not EGFR-specific."]
    Path(out_md).parent.mkdir(parents=True, exist_ok=True)
    Path(out_md).write_text("\n".join(L) + "\n")
    return out
