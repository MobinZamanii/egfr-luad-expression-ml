"""Cross-validation schemes and metrics.

Two schemes are ALWAYS reported side by side:
  - repeated stratified k-fold (standard)
  - leave-one-scan-batch-out (LOBO): tests whether the model survives a technical batch it never saw
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.metrics import (average_precision_score, brier_score_loss, matthews_corrcoef,
                             roc_auc_score)
from sklearn.model_selection import LeaveOneGroupOut, RepeatedStratifiedKFold

def point_metrics(y, p, thr=0.5) -> dict:
    y, p = np.asarray(y), np.asarray(p)
    pred = (p >= thr).astype(int)
    tp = int(((pred == 1) & (y == 1)).sum()); tn = int(((pred == 0) & (y == 0)).sum())
    fp = int(((pred == 1) & (y == 0)).sum()); fn = int(((pred == 0) & (y == 1)).sum())
    out = {"auc": np.nan, "pr_auc": np.nan, "mcc": np.nan,
           "sens": tp / max(tp + fn, 1), "spec": tn / max(tn + fp, 1), "brier": brier_score_loss(y, p)}
    if len(np.unique(y)) == 2:
        out["auc"] = roc_auc_score(y, p)
        out["pr_auc"] = average_precision_score(y, p)
    if len(np.unique(pred)) > 1 or len(np.unique(y)) > 1:
        out["mcc"] = matthews_corrcoef(y, pred)
    return out

def make_splits(scheme: str, y, groups=None, n_splits=5, n_repeats=10, seed=0):
    y = np.asarray(y)
    X_dummy = np.zeros((len(y), 1))
    if scheme == "repeated":
        return list(RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed)
                    .split(X_dummy, y)), n_splits
    if scheme == "lobo":
        if groups is None:
            raise ValueError("LOBO needs batch labels")
        return list(LeaveOneGroupOut().split(X_dummy, y, groups)), None
    raise ValueError(scheme)

def evaluate(model, X: pd.DataFrame, y, scheme: str, groups=None, n_splits=5, n_repeats=10, seed=0, n_boot=1000,
             collect=None, artifacts=None):
    """Returns (fold_table, summary dict, oof predictions [n_rep x n])."""
    y = np.asarray(y)
    splits, per_rep = make_splits(scheme, y, groups, n_splits, n_repeats, seed)
    n_rep = (len(splits) // per_rep) if per_rep else 1
    oof = np.full((n_rep, len(y)), np.nan)
    rows = []
    for i, (tr, te) in enumerate(splits):
        m = clone(model).fit(X.iloc[tr], y[tr])
        p = m.predict_proba(X.iloc[te])[:, 1]
        rep = i // per_rep if per_rep else 0
        oof[rep, te] = p
        if collect is not None and artifacts is not None:
            art = collect(m, tr, te) or {}
            art.update({"fold": i, "repeat": rep})
            artifacts.append(art)
        r = point_metrics(y[te], p)
        r.update({"fold": i, "repeat": rep, "n_test": len(te),
                  "test_group": (str(np.unique(np.asarray(groups)[te])[0]) if scheme == "lobo" else "")})
        rows.append(r)
    folds = pd.DataFrame(rows)
    mean_oof = np.nanmean(oof, axis=0)
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) < 2:
            continue
        boots.append((roc_auc_score(y[idx], mean_oof[idx]), average_precision_score(y[idx], mean_oof[idx])))
    boots = np.array(boots)
    summ = {"scheme": scheme, "fold_auc_mean": float(folds["auc"].mean()), "fold_auc_sd": float(folds["auc"].std()),
            "pooled_auc": float(roc_auc_score(y, mean_oof)),
            "pooled_auc_ci": (float(np.percentile(boots[:, 0], 2.5)), float(np.percentile(boots[:, 0], 97.5))),
            "pooled_pr_auc": float(average_precision_score(y, mean_oof)),
            "pooled_pr_auc_ci": (float(np.percentile(boots[:, 1], 2.5)), float(np.percentile(boots[:, 1], 97.5))),
            "prevalence": float(y.mean()),
            "mean_mcc": float(folds["mcc"].mean()), "mean_sens": float(folds["sens"].mean()),
            "mean_spec": float(folds["spec"].mean()), "mean_brier": float(folds["brier"].mean())}
    return folds, summ, oof


def paired_auc_diff(y, p_model, p_base, n_boot=2000, seed=0) -> dict:
    """Paired bootstrap over samples of AUC(model) - AUC(baseline) (same samples, same splits)."""
    y, a, b = np.asarray(y), np.asarray(p_model), np.asarray(p_base)
    rng = np.random.default_rng(seed)
    d = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) < 2:
            continue
        d.append(roc_auc_score(y[idx], a[idx]) - roc_auc_score(y[idx], b[idx]))
    d = np.array(d)
    return {"delta_auc": float(roc_auc_score(y, a) - roc_auc_score(y, b)),
            "ci": (float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))),
            "prob_model_better": float((d > 0).mean())}
