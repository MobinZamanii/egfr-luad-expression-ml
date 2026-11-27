"""Stability of selected genes across outer folds (a first, simple stability analysis)."""
from __future__ import annotations
import itertools
import numpy as np
import pandas as pd

def selection_stability(coefs: list[pd.Series], top: int = 30, tol: float = 1e-8):
    """coefs: one Series (gene -> coefficient) per outer fold."""
    n = len(coefs)
    sel = [set(c.index[c.abs() > tol]) for c in coefs]
    allg = sorted(set().union(*sel)) if sel else []
    rows = []
    for g in allg:
        vals = np.array([c.get(g, 0.0) for c in coefs])
        nz = vals[np.abs(vals) > tol]
        rows.append({"gene": g, "freq": len(nz) / n, "mean_coef_when_selected": float(nz.mean()),
                     "sign_consistency": float(max((nz > 0).mean(), (nz < 0).mean()))})
    table = pd.DataFrame(rows).sort_values(["freq", "mean_coef_when_selected"], ascending=[False, False]) \
        if rows else pd.DataFrame(columns=["gene", "freq", "mean_coef_when_selected", "sign_consistency"])
    jac = [len(a & b) / len(a | b) for a, b in itertools.combinations(sel, 2) if (a | b)]
    summary = {"n_folds": n, "mean_signature_size": float(np.mean([len(s) for s in sel])) if sel else 0.0,
               "mean_pairwise_jaccard": float(np.mean(jac)) if jac else np.nan,
               "genes_in_all_folds": int((table["freq"] == 1.0).sum()) if len(table) else 0,
               "genes_in_>=50%_folds": int((table["freq"] >= 0.5).sum()) if len(table) else 0}
    return table.head(top).reset_index(drop=True), summary, table
