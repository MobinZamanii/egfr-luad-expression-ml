"""Frozen models for external validation.

A frozen model = list of genes + a fitted linear classifier trained on the development cohort only.
External data are harmonised label-free: optional within-sample rank transform, then per-gene z-scoring
WITHIN the external cohort. The development scaler is deliberately bypassed (platforms differ).
"""
from __future__ import annotations
import hashlib, json, time
from pathlib import Path
import joblib
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from .gene_models import GenePipeline

def to_ranks(X: pd.DataFrame) -> pd.DataFrame:
    """Within-sample percentile rank of each gene (removes platform-specific scale/offset per sample)."""
    return X.rank(axis=1, pct=True)

def cohort_zscore(X: pd.DataFrame) -> pd.DataFrame:
    sd = X.std(axis=0, ddof=0).replace(0, 1.0)
    return (X - X.mean(axis=0)) / sd

def harmonise(X: pd.DataFrame, method: str) -> pd.DataFrame:
    if method == "rank":
        return to_ranks(X)
    if method == "zscore":
        return X
    raise ValueError(method)

class FrozenModel:
    def __init__(self, name, harmonisation, genes, clf, params=None, inner_auc=None):
        self.name, self.harmonisation, self.genes = name, harmonisation, list(genes)
        self.clf, self.params, self.inner_auc = clf, params, inner_auc

    def coef_series(self) -> pd.Series:
        return pd.Series(self.clf.coef_.ravel(), index=self.genes)

    def predict_external(self, X_ext: pd.DataFrame, universe: list[str]) -> np.ndarray:
        missing = [g for g in universe if g not in X_ext.columns]
        if missing:
            raise ValueError(f"{len(missing)} universe genes missing in external matrix, e.g. {missing[:5]}")
        Xh = harmonise(X_ext[universe], self.harmonisation)        # ranks use the same gene universe as development
        G = Xh[self.genes].astype(float)
        n_nan = int(G.isna().sum().sum())
        all_nan = int(G.isna().all(axis=0).sum())
        G = G.fillna(G.median(axis=0))              # label-free: within-cohort median imputation of missing entries
        Z = cohort_zscore(G).fillna(0.0)            # a gene with no data at all becomes neutral
        self.last_imputation = {"n_entries": int(G.size), "n_imputed": n_nan,
                                "frac_entries": n_nan / max(int(G.size), 1), "all_missing_genes": all_nan}
        return self.clf.predict_proba(Z.values)[:, 1]

def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def freeze_models(X_dev: pd.DataFrame, y, universe: list[str], out_dir, n_prefilter=3000, quick=False, seed=0,
                  protocol_path=None) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    universe = sorted(set(universe) & set(X_dev.columns))
    if "EGFR" not in universe:
        raise ValueError("EGFR is not in the shared gene universe: the single-gene baseline is impossible.")
    X = X_dev[universe]
    y = np.asarray(y)
    manifest = {"created": time.strftime("%Y-%m-%d %H:%M:%S"), "n_dev": int(len(y)), "n_universe": len(universe),
                "universe": universe, "seed": seed, "models": {}}
    if protocol_path and Path(protocol_path).exists():
        manifest["protocol_sha256"] = sha256(protocol_path)
    for harm in ("zscore", "rank"):
        Xh = harmonise(X, harm)
        for model in ("enet", "l2"):
            for variant, q in (("primary", 0.0), ("exprfilt", 0.5)):
                name = f"{model}_{variant}_{harm}"
                est = GenePipeline(model=model, n_prefilter=n_prefilter, min_expr_quantile=q, seed=seed, quick=quick,
                                   n_jobs=-1).fit(Xh, y)
                fm = FrozenModel(name, harm, est.genes_, est.best_.named_steps["clf"], str(est.best_params_), est.inner_auc_)
                path = out_dir / f"{name}.joblib"
                joblib.dump(fm, path)
                c = fm.coef_series()
                c[c.abs() > 1e-8].sort_values(key=abs, ascending=False).rename("coef").to_csv(out_dir / f"{name}_coefficients.csv")
                manifest["models"][name] = {"file": path.name, "sha256": sha256(path), "n_genes": len(fm.genes),
                                            "n_nonzero": int((c.abs() > 1e-8).sum()), "params": fm.params,
                                            "inner_auc": fm.inner_auc, "harmonisation": harm}
        z = cohort_zscore(Xh[["EGFR"]])                          # single-gene baseline
        lr = LogisticRegression(max_iter=2000).fit(z.values, y)
        fm = FrozenModel(f"egfr_baseline_{harm}", harm, ["EGFR"], lr)
        path = out_dir / f"egfr_baseline_{harm}.joblib"
        joblib.dump(fm, path)
        manifest["models"][fm.name] = {"file": path.name, "sha256": sha256(path), "n_genes": 1, "n_nonzero": 1,
                                       "params": "LogisticRegression on z-scored EGFR", "inner_auc": None, "harmonisation": harm}
    (out_dir / "frozen_manifest.json").write_text(json.dumps(manifest, indent=1))
    return manifest

def load_frozen(out_dir):
    out_dir = Path(out_dir)
    manifest = json.loads((out_dir / "frozen_manifest.json").read_text())
    models = {}
    for name, m in manifest["models"].items():
        f = out_dir / m["file"]
        if sha256(f) != m["sha256"]:
            raise RuntimeError(f"Frozen model {name} was modified after freezing (hash mismatch). Refusing to validate.")
        models[name] = joblib.load(f)
    return manifest, models
