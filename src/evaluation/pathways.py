"""Exploratory pathway analysis with gene-set collections (e.g. MSigDB Hallmark).

NOT part of the frozen protocol: descriptive/hypothesis-generating. Method (competitive, sample-permutation test):
  1. per cohort, per gene: AUC of expression, mutant vs wild-type (rank based; genes with >10% missing are dropped);
  2. set score S = mean(AUC-0.5 over the set's genes) - mean(AUC-0.5 over all measured genes)   (S>0: higher in EGFR-mutant);
  3. significance by permuting the SAMPLE labels (within scan batch when available), which keeps the gene-gene correlation
     structure intact, so correlated sets are not over-called; two-sided p, Benjamini-Hochberg FDR over the sets tested.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import rankdata

def read_gmt(path) -> dict[str, list[str]]:
    sets = {}
    for line in open(path, encoding="utf-8", errors="replace"):
        parts = line.rstrip("\n").split("\t")
        if len(parts) > 2:
            sets[parts[0]] = [g for g in parts[2:] if g]
    return sets

def bh_fdr(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / (np.arange(len(p)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(p)
    out[order] = np.minimum(ranked, 1.0)
    return out

def prepare_ranks(X: pd.DataFrame, miss_max=0.10):
    keep = X.columns[X.isna().mean() <= miss_max]
    Xk = X[keep]
    Xk = Xk.fillna(Xk.median())
    R = np.apply_along_axis(rankdata, 0, Xk.values)      # average ranks per gene
    return keep, R

def _auc_from_labels(R, L, n1, n0):
    return (L @ R - n1 * (n1 + 1) / 2.0) / (n1 * n0)       # L: (B x n) 0/1 matrix  ->  (B x genes)

def permuted_labels(y, B, rng, strata=None):
    y = np.asarray(y)
    L = np.empty((B, len(y)), dtype=np.float32)
    groups = [np.arange(len(y))] if strata is None else [np.where(strata == s)[0] for s in pd.unique(strata)]
    for b in range(B):
        yy = y.copy()
        for idx in groups:
            yy[idx] = rng.permutation(y[idx])
        L[b] = yy
    return L

def set_enrichment(X: pd.DataFrame, y, sets: dict, strata=None, B=2000, min_size=10, max_size=500, seed=0, miss_max=0.10):
    y = np.asarray(y).astype(int)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    genes, R = prepare_ranks(X, miss_max)
    gindex = {g: i for i, g in enumerate(genes)}
    names, W = [], []
    for name, members in sets.items():
        idx = [gindex[g] for g in set(members) if g in gindex]
        if min_size <= len(idx) <= max_size:
            w = np.zeros(len(genes)); w[idx] = 1.0 / len(idx)
            names.append(name); W.append(w)
    if not names:
        return pd.DataFrame(columns=["set", "n_genes", "S", "p", "fdr"])
    W = np.array(W).T                                           # genes x sets
    sizes = (W > 0).sum(axis=0)
    def scores(auc):                                            # (B x genes) -> (B x sets)
        d = auc - 0.5
        return d @ W - d.mean(axis=1, keepdims=True)
    obs = scores(_auc_from_labels(R, y[None, :].astype(np.float32), n1, n0))[0]
    rng = np.random.default_rng(seed)
    exceed = np.zeros(len(names))
    done = 0
    while done < B:
        b = min(200, B - done)
        S = scores(_auc_from_labels(R, permuted_labels(y, b, rng, strata), n1, n0))
        exceed += (np.abs(S) >= np.abs(obs)[None, :] - 1e-12).sum(axis=0)
        done += b
    p = (1 + exceed) / (B + 1)
    return pd.DataFrame({"set": names, "n_genes": sizes, "S": obs, "p": p, "fdr": bh_fdr(p)}).sort_values("p").reset_index(drop=True)

def run_pathways(cohorts: dict, sets: dict, out_dir: Path, fig_dir: Path, B=2000, seed=0):
    """cohorts: {name: dict(X=..., y=..., strata=..., variants={'label': boolean mask})}; first cohort is development."""
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)
    res = {}
    for cn, c in cohorts.items():
        for vn, mask in c["variants"].items():
            m = np.asarray(mask)
            st = None if c.get("strata") is None else np.asarray(c["strata"])[m]
            df = set_enrichment(c["X"].loc[m], np.asarray(c["y"])[m], sets, strata=st, B=B, seed=seed)
            df.to_csv(out_dir / f"{cn}_{vn}.csv", index=False)
            res[(cn, vn)] = df
    return res

def replication_table(res: dict, base: str, variant_map: dict, fdr_dev=0.10, p_ext=0.05):
    """variant_map: {'all': (dev_variant, ext_variant), ...}. A set 'replicates' if FDR<fdr_dev in development and the SAME sign with p<p_ext in every external cohort."""
    out = {}
    cohorts = sorted({k[0] for k in res})
    ext = [c for c in cohorts if c != base]
    for label, (dv, ev) in variant_map.items():
        d = res[(base, dv)].set_index("set")
        tab = pd.DataFrame({f"S_{base}": d["S"], f"fdr_{base}": d["fdr"]})
        ok = d["fdr"] < fdr_dev
        for cn in ext:
            e = res[(cn, ev)].set_index("set")
            tab[f"S_{cn}"] = e["S"]; tab[f"p_{cn}"] = e["p"]
            ok = ok & (np.sign(e["S"].reindex(d.index)) == np.sign(d["S"])) & (e["p"].reindex(d.index) < p_ext)
        tab["replicated"] = ok
        out[label] = tab.sort_values(f"fdr_{base}")
    return out

def fig_heatmap(tab: pd.DataFrame, cohorts, path, title, top=25):
    t = tab.head(top)
    M = t[[f"S_{c}" for c in cohorts]].values
    fig, ax = plt.subplots(figsize=(1.2 + 1.3 * len(cohorts), 0.28 * len(t) + 1.5))
    v = np.nanmax(np.abs(M)) or 1
    im = ax.imshow(M, cmap="coolwarm", vmin=-v, vmax=v, aspect="auto")
    ax.set_xticks(range(len(cohorts))); ax.set_xticklabels(cohorts, rotation=30, fontsize=8)
    ax.set_yticks(range(len(t))); ax.set_yticklabels([s.replace("HALLMARK_", "") for s in t.index], fontsize=7)
    for i, (_, r) in enumerate(t.iterrows()):
        if r["replicated"]:
            ax.text(len(cohorts) - 0.5 + 0.1, i, "✓", va="center", fontsize=8, color="green")
    plt.colorbar(im, ax=ax, label="S (red: higher in EGFR-mutant)")
    ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
