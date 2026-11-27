"""One-shot evaluation of frozen models on an external cohort."""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from .cv import paired_auc_diff, point_metrics

def _boot_ci(y, p, fn, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    v = []
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        if len(np.unique(y[i])) == 2:
            v.append(fn(y[i], p[i]))
    return (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) if v else (np.nan, np.nan)

def calibration(y, p):
    """Slope and intercept of logit(y) ~ logit(p). Ideal: slope 1, intercept 0. Also calibration-in-the-large."""
    pc = np.clip(p, 1e-4, 1 - 1e-4)
    lg = np.log(pc / (1 - pc)).reshape(-1, 1)
    m = LogisticRegression(C=1e6, max_iter=1000).fit(lg, y)
    return {"cal_slope": float(m.coef_[0, 0]), "cal_intercept": float(m.intercept_[0]),
            "mean_pred": float(np.mean(p)), "observed": float(np.mean(y))}

def evaluate_cohort(cohort, X_ext, tab, manifest, models, out_dir, fig_dir, n_boot=2000, seed=0):
    out_dir, fig_dir = Path(out_dir), Path(fig_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)
    X_ext = X_ext.loc[tab.index]
    y = tab["label"].values.astype(int)
    universe = manifest["universe"]
    scores = {n: m.predict_external(X_ext, universe) for n, m in models.items()}
    pd.DataFrame(scores, index=X_ext.index).assign(label=y).to_csv(out_dir / f"{cohort}_scores.csv")
    prev = float(y.mean())
    rows = []
    for n, p in scores.items():
        base = scores["egfr_baseline_" + models[n].harmonisation]
        pm = point_metrics(y, p)
        ci_auc = _boot_ci(y, p, roc_auc_score, n_boot, seed)
        ci_pr = _boot_ci(y, p, average_precision_score, n_boot, seed)
        row = {"cohort": cohort, "model": n, "n": len(y), "n_mutant": int(y.sum()), "prevalence": prev,
               "auc": pm["auc"], "auc_ci": f"[{ci_auc[0]:.3f}, {ci_auc[1]:.3f}]", "pr_auc": pm["pr_auc"],
               "pr_auc_ci": f"[{ci_pr[0]:.3f}, {ci_pr[1]:.3f}]", "mcc@0.5": pm["mcc"], "sens@0.5": pm["sens"],
               "spec@0.5": pm["spec"], "brier": pm["brier"], **calibration(y, p)}
        if n != "egfr_baseline_" + models[n].harmonisation:
            d = paired_auc_diff(y, p, base, n_boot=n_boot, seed=seed)
            row["delta_auc_vs_egfr"] = f"{d['delta_auc']:+.3f} [{d['ci'][0]:.3f}, {d['ci'][1]:.3f}]"
        else:
            row["delta_auc_vs_egfr"] = "-"
        rows.append(row)
    res = pd.DataFrame(rows)
    res["imputed_frac"] = res["model"].map(lambda n: getattr(models[n], "last_imputation", {}).get("frac_entries", np.nan))
    res.to_csv(out_dir / f"{cohort}_summary.csv", index=False)

    # KRAS strata: EGFR-mutant vs (wild-type & KRAS-mutant) and vs (wild-type & KRAS-wild-type)
    kr = None
    if "kras" in tab.columns:
        k = tab["kras"].values
        recs = []
        for label, mask in (("EGFR-mut vs EGFR-wt/KRAS-mut", (y == 1) | ((y == 0) & (k == 1))),
                            ("EGFR-mut vs EGFR-wt/KRAS-wt", (y == 1) | ((y == 0) & (k == 0)))):
            n0 = int(((y == 0) & mask).sum())
            for n in ("egfr_baseline_zscore", "enet_primary_zscore", "enet_exprfilt_zscore"):
                if n in scores and len(np.unique(y[mask])) == 2 and n0 >= 5:
                    # the wild-type group is restricted by KRAS status; EGFR-mutants are kept whatever their KRAS value
                    recs.append({"cohort": cohort, "comparison": label, "model": n, "n_wildtype_group": n0,
                                 "n_mutant": int((y[mask] == 1).sum()), "auc": float(roc_auc_score(y[mask], scores[n][mask]))})
        kr = pd.DataFrame(recs)
        kr.to_csv(out_dir / f"{cohort}_kras_strata.csv", index=False)

    # calibration figure (primary model and baseline, z-score harmonisation)
    fig, ax = plt.subplots(figsize=(4.8, 4.5))
    for n, col in (("enet_primary_zscore", "tab:blue"), ("egfr_baseline_zscore", "tab:gray")):
        p = scores[n]
        bins = pd.qcut(p, 5, duplicates="drop")
        d = pd.DataFrame({"p": p, "y": y, "b": bins}).groupby("b", observed=True).agg(p=("p", "mean"), y=("y", "mean"))
        ax.plot(d["p"], d["y"], "o-", label=n, color=col)
    ax.plot([0, 1], [0, 1], "k--", lw=0.8)
    ax.axhline(prev, color="red", lw=0.6, ls=":")
    ax.set_xlabel("mean predicted probability")
    ax.set_ylabel("observed mutant fraction")
    ax.set_title(f"{cohort}: calibration (red dotted = prevalence)", fontsize=9)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(fig_dir / f"calibration_{cohort}.png", dpi=150)
    plt.close(fig)
    return res, kr
