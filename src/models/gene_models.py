"""Multi-gene models with ALL data-dependent steps inside the training fold.

Inside every outer training fold, GenePipeline does:  variance pre-filter (label-free) ->
standardisation -> hyper-parameter search by inner stratified CV -> refit.
Nothing is ever learned from the outer test samples.
"""
from __future__ import annotations
import warnings
import numpy as np
import pandas as pd
import sklearn
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

def _ver():
    return tuple(int(x) for x in sklearn.__version__.split(".")[:2])

def enet_lr(l1_ratio=0.5, C=1.0):
    """Elastic-net logistic regression, compatible with scikit-learn before and after the 1.8 API change."""
    if _ver() >= (1, 8):
        return LogisticRegression(solver="saga", l1_ratio=l1_ratio, C=C, max_iter=5000, tol=1e-3)
    return LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=l1_ratio, C=C, max_iter=5000, tol=1e-3)

def make_model(name: str, seed: int = 0, quick: bool = False):
    """Return (pipeline, param_grid)."""
    sc = ("scale", StandardScaler())
    if name == "enet":
        grid = {"clf__C": [0.03, 0.1, 0.3] if quick else [0.01, 0.03, 0.1, 0.3, 1.0],
                "clf__l1_ratio": [0.5] if quick else [0.2, 0.5, 0.8]}
        return Pipeline([sc, ("clf", enet_lr())]), grid
    if name == "l2":
        return Pipeline([sc, ("clf", LogisticRegression(max_iter=5000))]), \
               {"clf__C": [1e-4, 1e-3, 1e-2] if quick else [1e-5, 1e-4, 1e-3, 1e-2, 1e-1]}
    if name == "svm":
        return Pipeline([sc, ("clf", SVC(kernel="linear", probability=True, random_state=seed))]), \
               {"clf__C": [1e-4, 1e-3] if quick else [1e-4, 1e-3, 1e-2]}
    if name == "rf":
        return Pipeline([("clf", RandomForestClassifier(n_estimators=200 if quick else 500, n_jobs=-1,
                                                        random_state=seed))]), \
               {"clf__max_features": ["sqrt"] if quick else ["sqrt", 0.1], "clf__min_samples_leaf": [1, 3]}
    if name == "gb":
        return Pipeline([("clf", HistGradientBoostingClassifier(max_iter=150, random_state=seed))]), \
               {"clf__learning_rate": [0.05] if quick else [0.03, 0.1], "clf__max_depth": [2] if quick else [2, 3]}
    raise ValueError(f"unknown model {name}")

class GenePipeline(BaseEstimator, ClassifierMixin):
    def __init__(self, model="enet", n_prefilter=3000, inner_cv=5, n_jobs=-1, seed=0, quick=False,
                 min_expr_quantile=0.0):
        self.model = model
        self.n_prefilter = n_prefilter
        self.inner_cv = inner_cv
        self.n_jobs = n_jobs
        self.seed = seed
        self.quick = quick
        self.min_expr_quantile = min_expr_quantile

    def fit(self, X: pd.DataFrame, y):
        y = np.asarray(y)
        self.classes_ = np.unique(y)
        pool = X
        if self.min_expr_quantile > 0:                      # drop weakly expressed genes (their log-scale variance is noise)
            means = X.mean(axis=0)
            pool = X.loc[:, means >= means.quantile(self.min_expr_quantile)]
        self.genes_ = pool.var(axis=0).nlargest(min(self.n_prefilter, pool.shape[1])).index   # label-free, train fold only
        pipe, grid = make_model(self.model, self.seed, self.quick)
        cv = StratifiedKFold(self.inner_cv, shuffle=True, random_state=self.seed)
        gs = GridSearchCV(pipe, grid, cv=cv, scoring="roc_auc", n_jobs=self.n_jobs, refit=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gs.fit(X[self.genes_], y)
        self.best_ = gs.best_estimator_
        self.best_params_ = gs.best_params_
        self.inner_auc_ = float(gs.best_score_)
        return self

    def predict_proba(self, X):
        return self.best_.predict_proba(X[self.genes_])

    def predict(self, X):
        return self.classes_[(self.predict_proba(X)[:, 1] >= 0.5).astype(int)]

    def coef_series(self) -> pd.Series | None:
        clf = self.best_.named_steps.get("clf")
        if self.model in ("enet", "l2") and hasattr(clf, "coef_"):
            return pd.Series(clf.coef_.ravel(), index=self.genes_)
        return None
