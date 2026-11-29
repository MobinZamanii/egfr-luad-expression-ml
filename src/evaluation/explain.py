"""Interpretation of FROZEN linear models. Nothing here changes a model; labels of external cohorts are used only
to describe (direction replication, group contrasts), never to select or tune anything.

For a linear model the exact additive explanation of a prediction is  logit = intercept + sum_j coef_j * z_ij,
so per-gene contributions are coef_j * z_ij (identical to linear SHAP with independent features)."""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from sklearn.metrics import roc_auc_score
from ..models.frozen import cohort_zscore, harmonise

def contributions(fm, X: pd.DataFrame, universe: list[str]):
    Xh = harmonise(X[universe], fm.harmonisation)
    raw = Xh[fm.genes].astype(float)
    miss = raw.isna().mean()
    G = raw.fillna(raw.median(axis=0))
    Z = cohort_zscore(G).fillna(0.0)
    C = Z * fm.coef_series().values
    return C, Z, raw, miss, float(fm.clf.intercept_[0])

def _auc(y, v):
    ok = ~pd.isna(v)
    y, v = np.asarray(y)[ok], np.asarray(v)[ok]
    return float(roc_auc_score(y, v)) if len(np.unique(y)) == 2 and len(y) > 5 else np.nan

def group_labels(tab: pd.DataFrame) -> pd.Series:
    """Development: driver_group. External: EGFR-mutant / wild-type with KRAS status where known."""
    if "driver_group" in tab.columns:
        return tab["driver_group"].astype(str)
    g = pd.Series(np.where(tab["label"] == 1, "EGFR-mutant", "wild-type"), index=tab.index)
    if "kras" in tab.columns:
        g = pd.Series(np.where(tab["label"] == 1, "EGFR-mutant",
                      np.where(tab["kras"] == 1, "wt/KRAS-mut", np.where(tab["kras"] == 0, "wt/KRAS-wt", "wt/KRAS-NA"))), index=tab.index)
    return g

def explain_model(name, fm, cohorts: dict, universe, fig_dir: Path, top_k=25, miss_max=0.10, min_effect=0.10):
    """cohorts: {cohort_name: (X, tab)}; the first one is the development cohort.
    Genes with more than `miss_max` missing values in a cohort are treated as NOT measured there (their contribution is
    mostly imputed): they are excluded from direction/concordance statistics."""
    coef = fm.coef_series()
    coef = coef[coef.abs() > 1e-8].sort_values(key=abs, ascending=False)
    rows = pd.DataFrame({"coef": coef})
    store = {}
    for cn, (X, tab) in cohorts.items():
        X = X.loc[tab.index]
        C, Z, raw, miss, icpt = contributions(fm, X, universe)
        C, Z, raw, miss = C[coef.index], Z[coef.index], raw[coef.index], miss[coef.index]
        y = tab["label"].values
        store[cn] = {"C": C, "Z": Z, "y": y, "tab": tab, "icpt": icpt}
        rows[f"auc_{cn}"] = [_auc(y, raw[g]) for g in coef.index]
        rows[f"missing_{cn}"] = miss.round(3)
        # label-informed importance: how much the gene moves the score of mutants relative to wild-type in this cohort
        rows[f"contrib_gap_{cn}"] = (C[y == 1].mean() - C[y == 0].mean()).round(4)
    base = list(cohorts)[0]
    ext = [c for c in cohorts if c != base]
    summ, conc = {}, {}
    for cn in cohorts:
        reliable = (rows[f"missing_{cn}"] < miss_max) & rows[f"auc_{cn}"].notna()
        agree = ((rows[f"auc_{cn}"] > 0.5) == (rows["coef"] > 0)).where(reliable)
        rows[f"dir_agree_{cn}"] = agree
        a_all, a20 = agree.dropna().astype(bool), agree.head(20).dropna().astype(bool)
        summ[cn] = {"model_genes": len(rows), "reliably_measured": int(reliable.sum()),
                    "direction_agree": round(float(a_all.mean()), 3), "direction_agree_top20": round(float(a20.mean()), 3)}
    for cn in ext:
        ok = (rows[f"missing_{cn}"] < miss_max) & rows[f"auc_{cn}"].notna() & rows[f"auc_{base}"].notna()
        r1 = stats.spearmanr(rows.loc[ok, f"auc_{base}"] - 0.5, rows.loc[ok, f"auc_{cn}"] - 0.5)[0]
        r2 = stats.spearmanr(rows.loc[ok, f"contrib_gap_{base}"], rows.loc[ok, f"contrib_gap_{cn}"])[0]
        conc[f"{base} vs {cn} (n={int(ok.sum())} measurable genes): spearman of univariate effect (AUC-0.5)"] = round(float(r1), 3)
        conc[f"{base} vs {cn}: spearman of contribution gap (mutant minus wild-type)"] = round(float(r2), 3)
    # genes whose effect replicates in EVERY external cohort (same sign as the coefficient, |AUC-0.5| >= min_effect, measurable)
    okall = pd.Series(True, index=rows.index)
    for cn in ext:
        okall &= (rows[f"missing_{cn}"] < miss_max) & ((rows[f"auc_{cn}"] - 0.5).abs() >= min_effect) \
                 & (np.sign(rows[f"auc_{cn}"] - 0.5) == np.sign(rows["coef"]))
    replicated = rows.loc[okall, ["coef"] + [f"auc_{c}" for c in cohorts]]

    # top-k ablation: AUC of the partial score using only the k largest-|coef| genes
    abl = []
    for k in (1, 3, 5, 10, 20, len(coef)):
        r = {"k_genes": k}
        for cn, d in store.items():
            part = d["C"].iloc[:, :k].sum(axis=1)
            r[cn + (" (in-sample)" if cn == base else "")] = round(_auc(d["y"], part.values), 3)
        abl.append(r)
    abl = pd.DataFrame(abl)

    # group contrasts: which genes separate EGFR-mutant tumours from each other group
    tables = {}
    for cn, d in store.items():
        g = group_labels(d["tab"])
        C = d["C"].copy()
        C["__score"] = C.sum(axis=1) + d["icpt"]
        mean_by = C.groupby(g.values).mean()
        mut = "EGFR" if "EGFR" in mean_by.index else "EGFR-mutant"
        contr = []
        for other in mean_by.index:
            if other == mut:
                continue
            diff = (mean_by.loc[mut] - mean_by.loc[other]).drop("__score")
            top = diff.sort_values(ascending=False).head(4)
            bot = diff.sort_values().head(2)
            contr.append({"EGFR-mutant vs": other, "n_other": int((g == other).sum()),
                          "score_gap (logit)": round(float(mean_by.loc[mut, "__score"] - mean_by.loc[other, "__score"]), 2),
                          "genes pushing towards EGFR-mut": ", ".join(f"{k}({v:+.2f})" for k, v in top.items()),
                          "genes pulling against": ", ".join(f"{k}({v:+.2f})" for k, v in bot.items())})
        tables[cn] = (mean_by, pd.DataFrame(contr))

    # figures
    fig_dir.mkdir(parents=True, exist_ok=True)
    top = coef.head(top_k)[::-1]
    fig, ax = plt.subplots(figsize=(5.5, 0.28 * len(top) + 1.2))
    ax.barh(top.index, top.values, color=["tab:blue" if v > 0 else "tab:red" for v in top.values])
    ax.set_title(f"{name}: top {len(top)} coefficients (blue = higher in mutant)", fontsize=9)
    fig.tight_layout()
    fig.savefig(fig_dir / f"coef_{name}.png", dpi=150)
    plt.close(fig)
    mean_dev = tables[base][0].drop(columns="__score")[coef.head(20).index]
    fig, ax = plt.subplots(figsize=(9, 0.6 * len(mean_dev) + 1.5))
    im = ax.imshow(mean_dev.values, aspect="auto", cmap="coolwarm", vmin=-np.abs(mean_dev.values).max(), vmax=np.abs(mean_dev.values).max())
    ax.set_xticks(range(mean_dev.shape[1]))
    ax.set_xticklabels(mean_dev.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(mean_dev.shape[0]))
    ax.set_yticklabels(mean_dev.index, fontsize=8)
    plt.colorbar(im, ax=ax, label="mean contribution to logit")
    ax.set_title(f"{name}: mean contribution of the 20 top genes by group ({base})", fontsize=9)
    fig.tight_layout()
    fig.savefig(fig_dir / f"group_contrib_{name}.png", dpi=150)
    plt.close(fig)
    return {"coef_table": rows, "dir_summary": summ, "concordance": conc, "ablation": abl, "contrasts": tables,
            "replicated": replicated}

def write_report(results: dict, out_md: Path, n_show=30):
    L = ["# Interpretation of frozen models (descriptive; no model is changed by anything below)", "",
         "Contribution of gene j to a sample = coef_j * z_ij (exact for a linear model). External labels are used only to describe.",
         "A gene counts as 'reliably measured' in a cohort if fewer than 10% of its values are missing there; other genes are ignored in the statistics.",
         "Direction agreement = share of reliably measured genes whose univariate AUC (mutant vs wild-type) is on the same side of 0.5 as the coefficient sign "
         "(chance ~50%; genes are correlated, so this is a consistency check, not a test).",
         "contrib_gap = mean contribution in mutants minus mean contribution in wild-type (label-informed importance).", ""]
    for name, r in results.items():
        L += [f"## {name}", "", "### Direction replication", "", pd.DataFrame(r["dir_summary"]).T.to_markdown(), ""]
        L += ["### Cross-cohort concordance of gene effects", "", *(f"- {k}: {v}" for k, v in r["concordance"].items()), ""]
        rep = r["replicated"]
        L += [f"### Genes whose effect replicates in every external cohort ({len(rep)} of {len(r['coef_table'])}; same sign, |AUC-0.5| >= 0.10, measurable)", "",
              rep.round(3).to_markdown(), ""]
        L += ["### How many genes does the model need? AUC of the partial score from the k largest-|coef| genes", "",
              r["ablation"].to_markdown(index=False), ""]
        t = r["coef_table"].head(n_show).copy()
        L += [f"### Top {n_show} genes", "", t.round(3).to_markdown(), ""]
        for cn, (mean_by, contr) in r["contrasts"].items():
            L += [f"### Which genes separate EGFR-mutant from the other groups in {cn}", "", contr.to_markdown(index=False), ""]
    Path(out_md).parent.mkdir(parents=True, exist_ok=True)
    Path(out_md).write_text("\n".join(L) + "\n")
