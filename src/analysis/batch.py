"""Batch / ordering diagnostics for the development cohort."""
from __future__ import annotations
import re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from sklearn.metrics import roc_auc_score
from .eda import LABEL, prepare, run_pca, sample_order, find_clinical_columns

def title_prefix(t) -> str:
    m = re.match(r"[A-Za-z]+", str(t))
    return m.group(0) if m else "NA"

def _spearman(x, y):
    ok = x.notna() & y.notna()
    if ok.sum() < 8 or x[ok].nunique() < 2:
        return {"rho": np.nan, "p": np.nan, "n": int(ok.sum())}
    r, p = stats.spearmanr(x[ok], y[ok])
    return {"rho": round(float(r), 3), "p": float(p), "n": int(ok.sum())}

def run_batch(expr_raw, meta, scan_df, out_fig: Path, out_report: Path,
              n_top=5000, offset=1.0, gse="GSE31210") -> dict:
    Path(out_fig).mkdir(parents=True, exist_ok=True)
    Path(out_report).parent.mkdir(parents=True, exist_ok=True)
    expr_log, meta, tum = prepare(expr_raw, meta, offset)
    meta_t = meta.loc[tum]
    cols = find_clinical_columns(meta)
    scores, _ = run_pca(expr_log, tum, n_top=n_top)
    y = meta_t[LABEL].astype(int)
    info = pd.DataFrame({"label": y, "order": sample_order(tum), "PC1": scores["PC1"], "PC2": scores["PC2"]})
    if "title" in meta_t.columns:
        info["title_prefix"] = meta_t["title"].map(title_prefix)
    if cols.get("stage"):
        info["stageIA"] = (meta_t[cols["stage"]].astype(str) == "IA").astype(float)
    if cols.get("sex"):
        info["female"] = (meta_t[cols["sex"]].astype(str).str.lower() == "female").astype(float)

    L = [f"# Batch diagnostics - {gse} (tumours)", ""]
    res = {}

    # ---- A. accession order
    info["order_bin"] = pd.qcut(info["order"], 8, labels=False, duplicates="drop")
    agg = {"n": ("label", "size"), "mutant_frac": ("label", "mean"), "mean_PC1": ("PC1", "mean")}
    if "stageIA" in info:
        agg["frac_stageIA"] = ("stageIA", "mean")
    if "female" in info:
        agg["frac_female"] = ("female", "mean")
    tab = info.groupby("order_bin").agg(**agg).round(3)
    L += ["## A. Accession order in 8 bins (low -> high GSM number)", "", tab.to_markdown(), ""]
    within = {f"label={lv}": _spearman(info.loc[info.label == lv, "order"], info.loc[info.label == lv, "PC1"])
              for lv in (0, 1)}
    L += ["Spearman(order, PC1) within each class (drift inside a class suggests ordering/batch structure):", "",
          f"- {within}", ""]

    # ---- B. title prefix
    if "title_prefix" in info:
        ct = pd.crosstab(info["title_prefix"], info["label"])
        L += ["## B. Sample-title prefix (possible centre / collection) vs EGFR label", "", ct.to_markdown(), ""]

    # ---- C. scan date
    if scan_df is not None and len(scan_df):
        sd = scan_df.set_index("sample_id")["scan_datetime"]
        info["scan"] = sd.reindex(info.index)
        got = int(info["scan"].notna().sum())
        L += ["## C. CEL scan dates", "", f"- Parsed scan date for {got} of {len(info)} tumours"]
        if got > 10:
            ok = info["scan"].notna()
            t_days = (info.loc[ok, "scan"] - info.loc[ok, "scan"].min()).dt.total_seconds() / 86400
            info.loc[ok, "scan_day"] = t_days
            info["scan_batch"] = info["scan"].dt.strftime("%Y-%m")
            if info["scan_batch"].nunique() < 3:
                info["scan_batch"] = info["scan"].dt.strftime("%Y-%m-%d")
            ct = pd.crosstab(info["scan_batch"], info["label"]).rename(columns={0: "wild-type", 1: "mutant"})
            ct["both_classes_>=5"] = (ct.min(axis=1) >= 5)
            auc = roc_auc_score(info.loc[ok, "label"], info.loc[ok, "scan_day"])
            L += [f"- Scan span: {info['scan'].min()} to {info['scan'].max()}; distinct batches: {info['scan_batch'].nunique()}",
                  f"- AUC of scan time as a predictor of 'mutant': {auc:.3f} (0.5 = no relation)",
                  f"- Spearman(scan time, PC1) overall: {_spearman(info['scan_day'], info['PC1'])}",
                  f"- Batches with >=5 samples of BOTH classes: {int(ct['both_classes_>=5'].sum())} of {len(ct)}",
                  "", ct.to_markdown(), ""]
            res.update({"scan_auc": float(auc), "n_batches": int(info["scan_batch"].nunique()),
                        "n_mixed_batches": int(ct["both_classes_>=5"].sum())})
            fig, ax = plt.subplots(1, 2, figsize=(12, 4))
            for lv, name, col in ((1, "mutant", "tab:blue"), (0, "wild-type", "tab:orange")):
                m = ok & (info["label"] == lv)
                ax[0].scatter(info.loc[m, "scan"].values, info.loc[m, "PC1"], s=12, label=name, color=col)
            ax[0].set_xlabel("CEL scan date")
            ax[0].set_ylabel("PC1")
            ax[0].legend(fontsize=8)
            ax[0].tick_params(axis="x", rotation=30)
            ct[["wild-type", "mutant"]].plot(kind="bar", stacked=True, ax=ax[1], color=["tab:orange", "tab:blue"])
            ax[1].set_title("samples per scan batch", fontsize=9)
            fig.tight_layout()
            fig.savefig(Path(out_fig) / "scan_date_vs_label.png", dpi=150)
            plt.close(fig)
        else:
            L += ["- Too few parsed dates; inspect header_snippet in data/metadata/*_scan_dates.csv", ""]
    else:
        L += ["## C. CEL scan dates", "", "- not available (CEL folder not found)", ""]

    L += ["## Reading guide", "",
          "- If scan batches contain both classes: use batch-aware validation (e.g. leave-one-batch-out) and report it.",
          "- If scan batch ~ label (near-perfect separation): batch cannot be corrected without removing the label signal; "
          "within-cohort CV is then unreliable and external validation is the primary evidence.",
          "- If scan date is unrelated to label but accession order is not: the ordering is a submission artefact.", ""]
    Path(out_report).write_text("\n".join(L))
    return res
