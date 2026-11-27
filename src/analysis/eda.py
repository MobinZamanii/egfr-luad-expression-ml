"""Phase 2 - Exploratory Data Analysis on the development cohort (GSE31210 tumours).

Everything here is label-free or purely descriptive. Nothing in this module may be used to
choose genes or tune models (that would leak the labels); feature selection happens later,
inside cross-validation folds.
"""
from __future__ import annotations
import re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from sklearn.compose import ColumnTransformer
from sklearn.decomposition import PCA
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, cross_val_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

LABEL = "egfr_label"

# ----------------------------------------------------------------------------- helpers
def log2_transform(expr: pd.DataFrame, offset: float = 1.0) -> pd.DataFrame:
    return np.log2(expr.clip(lower=0) + offset)

def find_clinical_columns(meta: pd.DataFrame) -> dict:
    cols = {"sex": None, "smoking": None, "age": None, "stage": None}
    for c in meta.columns:
        cl = c.lower()
        if cols["sex"] is None and cl in ("gender", "sex"):
            cols["sex"] = c
        elif cols["smoking"] is None and "smok" in cl:
            cols["smoking"] = c
        elif cols["age"] is None and re.match(r"^age", cl):
            cols["age"] = c
        elif cols["stage"] is None and "stage" in cl and "tnm" not in cl:
            cols["stage"] = c
    return cols

def numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series.astype(str).str.extract(r"(-?\d+\.?\d*)")[0], errors="coerce")

def holm(p: list[float]) -> list[float]:
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, (len(p) - rank) * p[idx])
        adj[idx] = min(1.0, running)
    return adj.tolist()

def or_woolf(a, b, c, d):
    """a,b = exposed mutant/wt ; c,d = unexposed mutant/wt (0.5 continuity correction)."""
    a, b, c, d = (x + 0.5 for x in (a, b, c, d))
    o = (a * d) / (b * c)
    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return o, float(np.exp(np.log(o) - 1.96 * se)), float(np.exp(np.log(o) + 1.96 * se))

def prepare(expr_raw: pd.DataFrame, meta: pd.DataFrame, offset: float = 1.0):
    meta = meta.copy()
    if "is_tumor" in meta.columns:
        meta["is_tumor"] = meta["is_tumor"].astype(str).str.lower().eq("true")
    else:
        meta["is_tumor"] = True
    common = expr_raw.columns.intersection(meta.index)
    expr_log = log2_transform(expr_raw[common], offset)
    meta = meta.loc[common]
    tum = meta.index[meta["is_tumor"] & meta[LABEL].notna()]
    return expr_log, meta, tum

# ----------------------------------------------------------------------------- associations
def clinical_associations(meta_t: pd.DataFrame, cols: dict) -> pd.DataFrame:
    rows = []
    y = meta_t[LABEL].astype(int)
    for name in ("sex", "smoking", "stage"):
        c = cols.get(name)
        if c is None or c not in meta_t.columns:
            continue
        v = meta_t[c].fillna("NA").astype(str)
        tab = pd.crosstab(v, y).reindex(columns=[0, 1], fill_value=0)
        levels = sorted(tab.index)
        p = np.nan
        o = lo = hi = np.nan
        if len(levels) == 2:
            exposed, ref = levels[1], levels[0]
            a, b = tab.loc[exposed, 1], tab.loc[exposed, 0]
            cc, d = tab.loc[ref, 1], tab.loc[ref, 0]
            _, p = stats.fisher_exact([[a, b], [cc, d]])
            o, lo, hi = or_woolf(a, b, cc, d)
            note = f"OR for '{exposed}' vs '{ref}'"
        elif len(levels) > 2:
            _, p, _, _ = stats.chi2_contingency(tab.values)
            note = "chi-square (no single OR)"
        else:
            note = "single level"
        for lv in levels:
            n_mut, n_wt = int(tab.loc[lv, 1]), int(tab.loc[lv, 0])
            rows.append({"variable": c, "level": lv, "n": n_mut + n_wt, "n_mutant": n_mut,
                         "frac_mutant": n_mut / max(n_mut + n_wt, 1), "p_variable": p,
                         "OR": o if lv == levels[-1] else np.nan,
                         "OR_ci_low": lo if lv == levels[-1] else np.nan,
                         "OR_ci_high": hi if lv == levels[-1] else np.nan, "test_note": note})
    ac = cols.get("age")
    if ac is not None and ac in meta_t.columns:
        age = numeric(meta_t[ac])
        ok = age.notna()
        if ok.sum() > 10 and y[ok].nunique() == 2:
            u, p = stats.mannwhitneyu(age[ok][y[ok] == 1], age[ok][y[ok] == 0])
            auc = u / ((y[ok] == 1).sum() * (y[ok] == 0).sum())
            rows.append({"variable": ac, "level": "age (continuous)", "n": int(ok.sum()),
                         "n_mutant": int((y[ok] == 1).sum()),
                         "frac_mutant": np.nan, "p_variable": p, "OR": np.nan,
                         "OR_ci_low": np.nan, "OR_ci_high": np.nan,
                         "test_note": f"Mann-Whitney; AUC(age predicts mutant)={auc:.3f}; "
                                      f"median mut={age[ok][y[ok]==1].median():.1f}, wt={age[ok][y[ok]==0].median():.1f}"})
    out = pd.DataFrame(rows)
    if len(out):
        per_var = out.drop_duplicates("variable")[["variable", "p_variable"]].copy()
        per_var["p_holm"] = holm(per_var["p_variable"].fillna(1.0).tolist())
        out = out.merge(per_var[["variable", "p_holm"]], on="variable", how="left")
    return out

def clinical_baseline_cv(meta_t: pd.DataFrame, cols: dict, seed=0) -> dict:
    """Clinical-only reference model (no expression). Repeated stratified 5-fold CV AUC."""
    cat = [cols[k] for k in ("sex", "smoking", "stage") if cols.get(k)]
    num = []
    X = pd.DataFrame(index=meta_t.index)
    for c in cat:
        X[c] = meta_t[c].fillna("NA").astype(str)
    if cols.get("age"):
        X["__age"] = numeric(meta_t[cols["age"]])
        num = ["__age"]
    if X.shape[1] == 0:
        return {}
    y = meta_t[LABEL].astype(int).values
    pre = ColumnTransformer([
        ("cat", OneHotEncoder(handle_unknown="ignore", drop="if_binary"), cat),
        ("num", Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]), num)])
    model = Pipeline([("pre", pre), ("clf", LogisticRegression(max_iter=1000))])
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=seed)
    s = cross_val_score(model, X, y, cv=cv, scoring="roc_auc")
    return {"variables": cat + (["age"] if num else []), "auc_mean": float(s.mean()),
            "auc_sd": float(s.std()), "n_folds": int(len(s))}

# ----------------------------------------------------------------------------- PCA
def run_pca(expr_log: pd.DataFrame, samples, n_top=5000, n_comp=10):
    sub = expr_log[list(samples)]
    top = sub.var(axis=1).nlargest(min(n_top, len(sub))).index
    X = sub.loc[top].T.values
    X = X - X.mean(axis=0)
    pca = PCA(n_components=min(n_comp, X.shape[0] - 1), random_state=0)
    scores = pca.fit_transform(X)
    cols = [f"PC{i+1}" for i in range(scores.shape[1])]
    return pd.DataFrame(scores, index=list(samples), columns=cols), pca.explained_variance_ratio_

def pc_associations(scores: pd.DataFrame, meta_t: pd.DataFrame, cols: dict) -> pd.DataFrame:
    res = {}
    y = meta_t.loc[scores.index, LABEL].astype(int)
    res["EGFR label"] = [stats.mannwhitneyu(scores.loc[y == 1, c], scores.loc[y == 0, c])[1] for c in scores]
    for name in ("sex", "smoking", "stage"):
        c = cols.get(name)
        if c is None or c not in meta_t.columns:
            continue
        v = meta_t.loc[scores.index, c].fillna("NA").astype(str)
        groups = [g for _, g in v.groupby(v)]
        ps = []
        for pc in scores:
            arrs = [scores.loc[g.index, pc].values for g in groups if len(g) > 1]
            if len(arrs) == 2:
                ps.append(stats.mannwhitneyu(*arrs)[1])
            elif len(arrs) > 2:
                ps.append(stats.kruskal(*arrs)[1])
            else:
                ps.append(np.nan)
        res[c] = ps
    ac = cols.get("age")
    if ac is not None and ac in meta_t.columns:
        age = numeric(meta_t.loc[scores.index, ac])
        ok = age.notna()
        res["age"] = [stats.spearmanr(scores.loc[ok, c], age[ok])[1] for c in scores]
    return pd.DataFrame(res, index=scores.columns).T

def robust_outliers(scores: pd.DataFrame, z=4.0) -> list[str]:
    flagged = set()
    for c in scores.columns[:2]:
        v = scores[c]
        mad = 1.4826 * (v - v.median()).abs().median() + 1e-12
        flagged |= set(v.index[((v - v.median()).abs() / mad) > z])
    return sorted(flagged)

# ----------------------------------------------------------------------------- figures
def _scatter_panel(ax, scores, values, title, annotate):
    if pd.api.types.is_numeric_dtype(values) and values.nunique() > 8:
        sc = ax.scatter(scores["PC1"], scores["PC2"], c=values, s=14, cmap="viridis")
        plt.colorbar(sc, ax=ax, fraction=0.046)
    else:
        v = values.fillna("NA").astype(str)
        for i, lv in enumerate(sorted(v.unique())):
            m = v == lv
            ax.scatter(scores.loc[m, "PC1"], scores.loc[m, "PC2"], s=14, label=f"{lv} (n={int(m.sum())})",
                       color=plt.cm.tab10(i % 10))
        ax.legend(fontsize=7, loc="best")
    for s in annotate:
        if s in scores.index:
            ax.annotate(s, (scores.loc[s, "PC1"], scores.loc[s, "PC2"]), fontsize=6)
    ax.set_title(title, fontsize=9)

def fig_pca_grid(scores, evr, meta_t, cols, annotate, path):
    panels = [("EGFR label", meta_t.loc[scores.index, LABEL].map({1.0: "mutant", 0.0: "wild-type"}))]
    if "driver_group" in meta_t.columns:
        panels.append(("driver group", meta_t.loc[scores.index, "driver_group"]))
    for name, title in (("sex", "sex"), ("smoking", "smoking"), ("stage", "stage"), ("age", "age")):
        c = cols.get(name)
        if c in meta_t.columns:
            v = meta_t.loc[scores.index, c]
            panels.append((title, numeric(v) if name == "age" else v))
    n = len(panels)
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5 * ncol, 4.2 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax, (t, v) in zip(axes, panels):
        _scatter_panel(ax, scores, v, t, annotate)
        ax.set_xlabel(f"PC1 ({evr[0]*100:.1f}%)")
        ax.set_ylabel(f"PC2 ({evr[1]*100:.1f}%)")
    for ax in axes[n:]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)

def fig_pc_heatmap(pcassoc, path):
    m = -np.log10(pcassoc.astype(float).clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(1 + 0.7 * m.shape[1], 1 + 0.55 * m.shape[0]))
    im = ax.imshow(m.values, aspect="auto", cmap="magma_r")
    ax.set_xticks(range(m.shape[1]))
    ax.set_xticklabels(m.columns)
    ax.set_yticks(range(m.shape[0]))
    ax.set_yticklabels(m.index)
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            if pcassoc.values[i, j] < 0.05:
                ax.text(j, i, "*", ha="center", va="center", color="black")
    plt.colorbar(im, ax=ax, label="-log10 p  (* p<0.05, unadjusted)")
    ax.set_title("Which principal components track which variables?", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)

def fig_expression_distribution(expr_log, tum, meta_t, path, seed=0):
    rng = np.random.default_rng(seed)
    vals = expr_log[tum].to_numpy().ravel()
    vals = rng.choice(vals, size=min(300_000, len(vals)), replace=False)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].hist(vals, bins=80, color="steelblue")
    ax[0].set_title("log2 expression values (random subsample)")
    ax[0].set_xlabel("log2(x+1)")
    med = expr_log[tum].median(axis=0)
    y = meta_t.loc[tum, LABEL]
    ax[1].boxplot([med[y == 0], med[y == 1]])
    ax[1].set_xticks([1, 2])
    ax[1].set_xticklabels(["wild-type", "mutant"])
    ax[1].set_title("per-sample median expression by EGFR status")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)

def fig_tissue_pca(expr_log, meta, path):
    if "tissue" not in meta.columns:
        return
    scores, evr = run_pca(expr_log, expr_log.columns, n_comp=3)
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    t = meta.loc[scores.index, "tissue"].fillna("NA").astype(str)
    for i, lv in enumerate(sorted(t.unique())):
        m = t == lv
        ax.scatter(scores.loc[m, "PC1"], scores.loc[m, "PC2"], s=14, label=f"{lv} (n={int(m.sum())})")
    ax.legend(fontsize=7)
    ax.set_title("Sanity check: normal vs tumour (all samples)", fontsize=9)
    ax.set_xlabel(f"PC1 ({evr[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({evr[1]*100:.1f}%)")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)

# ----------------------------------------------------------------------------- batch proxy
def sample_order(ids) -> pd.Series:
    """Numeric part of GEO accession (GSM######) as a crude proxy for submission/processing order."""
    vals = []
    for s_ in ids:
        m = re.findall(r"\d+", str(s_))
        vals.append(float(m[-1]) if m else np.nan)
    return pd.Series(vals, index=list(ids))

def order_association(scores: pd.DataFrame, meta_t: pd.DataFrame) -> dict:
    order = sample_order(scores.index)
    ok = order.notna()
    y = meta_t.loc[scores.index, LABEL].astype(int)
    out = {"n": int(ok.sum())}
    if ok.sum() > 10 and y[ok].nunique() == 2:
        out["auc_order_predicts_mutant"] = float(roc_auc_score(y[ok], order[ok]))
        out["mwu_p_label"] = float(stats.mannwhitneyu(order[ok][y[ok] == 1], order[ok][y[ok] == 0])[1])
        for pc in ("PC1", "PC2"):
            if scores.loc[ok, pc].nunique() < 2 or order[ok].nunique() < 2:
                continue
            rho, pv = stats.spearmanr(order[ok], scores.loc[ok, pc])
            out[f"spearman_{pc}"] = float(rho)
            out[f"p_{pc}"] = float(pv)
    return out

def fig_order(scores, meta_t, path):
    order = sample_order(scores.index)
    y = meta_t.loc[scores.index, LABEL]
    idx = order.sort_values().index
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for lv, name, col in ((1.0, "mutant", "tab:blue"), (0.0, "wild-type", "tab:orange")):
        m = y == lv
        ax[0].scatter(order[m], scores.loc[m, "PC1"], s=12, label=name, color=col)
    ax[0].set_xlabel("GSM accession number (batch proxy)")
    ax[0].set_ylabel("PC1")
    ax[0].legend(fontsize=8)
    roll = y.loc[idx].rolling(25, min_periods=10).mean()
    ax[1].plot(order.loc[idx].values, roll.values)
    ax[1].axhline(float(y.mean()), ls="--", color="gray")
    ax[1].set_xlabel("GSM accession number")
    ax[1].set_ylabel("rolling mutant fraction (window 25)")
    ax[1].set_title("dashed = overall fraction", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)

# ----------------------------------------------------------------------------- EGFR baseline
def egfr_probe_table(expr_log, tum, meta_t, probes) -> pd.DataFrame:
    y = meta_t.loc[tum, LABEL].astype(int)
    rows = []
    for p in probes:
        if p not in expr_log.index:
            rows.append({"probe": p, "present": False})
            continue
        v = expr_log.loc[p, tum]
        rows.append({"probe": p, "present": True, "auc_mutant_higher": float(roc_auc_score(y, v)),
                     "mean_mutant": float(v[y == 1].mean()), "mean_wildtype": float(v[y == 0].mean()),
                     "mwu_p": float(stats.mannwhitneyu(v[y == 1], v[y == 0])[1])})
    return pd.DataFrame(rows)

# ----------------------------------------------------------------------------- driver
def run_eda(expr_raw, meta, out_fig: Path, out_res: Path, out_report: Path,
            egfr_probes=(), watch_samples=(), n_top=5000, offset=1.0, gse="GSE31210") -> dict:
    for d in (out_fig, out_res, Path(out_report).parent):
        Path(d).mkdir(parents=True, exist_ok=True)
    expr_log, meta, tum = prepare(expr_raw, meta, offset)
    meta_t = meta.loc[tum]
    cols = find_clinical_columns(meta)
    y = meta_t[LABEL].astype(int)

    assoc = clinical_associations(meta_t, cols)
    assoc.to_csv(Path(out_res) / "clinical_associations.csv", index=False)
    base = clinical_baseline_cv(meta_t, cols)
    scores, evr = run_pca(expr_log, tum, n_top=n_top)
    scores.to_csv(Path(out_res) / "pca_scores.csv")
    pcassoc = pc_associations(scores, meta_t, cols)
    pcassoc.to_csv(Path(out_res) / "pc_associations_p.csv")
    flagged = robust_outliers(scores)
    annotate = sorted(set(flagged) | set(s for s in watch_samples if s in scores.index))

    fig_pca_grid(scores, evr, meta_t, cols, annotate, Path(out_fig) / "pca_overview.png")
    fig_pc_heatmap(pcassoc, Path(out_fig) / "pc_associations.png")
    fig_expression_distribution(expr_log, tum, meta_t, Path(out_fig) / "expression_distribution.png")
    fig_tissue_pca(expr_log, meta, Path(out_fig) / "tissue_sanity_pca.png")

    order_res = order_association(scores, meta_t)
    fig_order(scores, meta_t, Path(out_fig) / "order_batch_proxy.png")
    probes = egfr_probe_table(expr_log, tum, meta_t, list(egfr_probes))
    probes.to_csv(Path(out_res) / "egfr_probe_baseline.csv", index=False)

    driver_tabs = {}
    if "driver_group" in meta_t.columns:
        for name in ("sex", "smoking"):
            c = cols.get(name)
            if c:
                driver_tabs[c] = pd.crosstab(meta_t["driver_group"].fillna("NA"), meta_t[c].fillna("NA"))

    # watch-sample diagnostics
    watch = {}
    for s in watch_samples:
        if s in scores.index:
            watch[s] = {c: round(float((scores.loc[s, c] - scores[c].median()) /
                                       (1.4826 * (scores[c] - scores[c].median()).abs().median() + 1e-12)), 2)
                        for c in ("PC1", "PC2")}

    # ------------- report
    L = [f"# EDA report - {gse} (tumours only)", "",
         f"- Samples analysed: {len(tum)} (mutant {int((y==1).sum())}, wild-type {int((y==0).sum())})",
         f"- Probes: {expr_log.shape[0]}; log2(x+{offset:g}); PCA on top {n_top} variance probes (label-free)",
         f"- Clinical columns detected: {cols}",
         f"- Variance explained PC1-PC5: {[round(float(v)*100, 1) for v in evr[:5]]}", ""]
    L += ["## Clinical associations with EGFR status (univariate; confounder check)", ""]
    L += [assoc.round(4).to_markdown(index=False) if len(assoc) else "(no clinical columns detected)", ""]
    L += ["## Driver group by clinical variable", ""]
    for c, t in driver_tabs.items():
        L += [f"**{c}**", "", t.to_markdown(), ""]
    L += ["## Clinical-only baseline (no expression)", ""]
    L += [f"- {base}" if base else "- not computed (no clinical columns)", ""]
    L += ["## Principal components vs variables (unadjusted p)", "", pcassoc.round(4).to_markdown(), ""]
    L += [f"## Outliers / watch list", "", f"- Flagged on PC1/PC2 (robust z>4): {flagged or 'none'}",
          f"- Watch samples (robust z on PC1/PC2): {watch or 'n/a'}", ""]
    L += ["## Batch proxy: GSM accession order (not proof of batches; a screening check)", "",
          f"- {order_res}", ""]
    L += ["## EGFR probe baseline (descriptive; probe IDs must be verified against the platform annotation in Phase 3)", ""]
    L += [probes.round(4).to_markdown(index=False) if len(probes) else "- no probes configured", ""]
    L += ["## Figures", "", "- figures/eda/pca_overview.png", "- figures/eda/pc_associations.png",
          "- figures/eda/expression_distribution.png", "- figures/eda/tissue_sanity_pca.png", "- figures/eda/order_batch_proxy.png", ""]
    Path(out_report).write_text("\n".join(L))
    return {"cols": cols, "baseline": base, "flagged": flagged, "n": len(tum)}
