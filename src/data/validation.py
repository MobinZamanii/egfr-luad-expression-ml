"""Data-quality audit. Produces a JSON-serialisable dict and a Markdown report."""
from __future__ import annotations
import numpy as np
import pandas as pd

def audit(expr: pd.DataFrame, meta: pd.DataFrame, outlier_robust_z=4.0, max_missing=0.05) -> dict:
    r: dict = {"warnings": []}
    warn = r["warnings"].append
    r["n_probes"], r["n_samples"] = int(expr.shape[0]), int(expr.shape[1])

    r["duplicate_probe_ids"] = int(expr.index.duplicated().sum())
    r["duplicate_sample_ids"] = int(pd.Index(expr.columns).duplicated().sum())
    if r["duplicate_probe_ids"] or r["duplicate_sample_ids"]:
        warn("Duplicate IDs found")

    miss = float(expr.isna().mean().mean())
    r["missing_fraction"] = miss
    if miss > max_missing:
        warn(f"Missing fraction {miss:.3f} > {max_missing}")
    r["all_nan_probes"] = int(expr.isna().all(axis=1).sum())

    vals = expr.to_numpy(dtype=float)
    r["value_min"], r["value_max"] = float(np.nanmin(vals)), float(np.nanmax(vals))
    r["looks_log2_scale"] = bool(r["value_max"] < 30 and r["value_min"] > -5)
    if not r["looks_log2_scale"]:
        warn("INFO: values are on a linear scale (e.g. MAS5); Phase 3 must apply log2 before modelling")
    r["constant_probes"] = int((expr.std(axis=1, skipna=True) == 0).sum())

    in_both = expr.columns.intersection(meta.index)
    r["samples_missing_metadata"] = sorted(set(expr.columns) - set(meta.index))
    r["metadata_without_expression"] = sorted(set(meta.index) - set(expr.columns))
    if r["samples_missing_metadata"] or r["metadata_without_expression"]:
        warn("Expression/metadata sample mismatch")

    # outlier samples: median correlation with all others, on log2 scale, robust z-score
    sub = expr.loc[expr.var(axis=1).nlargest(min(5000, len(expr))).index]
    if not r["looks_log2_scale"]:
        sub = np.log2(sub.clip(lower=0) + 1.0)
    corr = sub.corr().to_numpy(copy=True)
    np.fill_diagonal(corr, np.nan)
    med = pd.Series(np.nanmedian(corr, axis=1), index=expr.columns)
    mad = 1.4826 * (med - med.median()).abs().median() + 1e-12
    rz = (med - med.median()) / mad
    r["median_sample_corr_min"] = float(med.min())
    r["median_sample_corr_median"] = float(med.median())
    r["low_corr_samples"] = med[rz < -outlier_robust_z].round(3).to_dict()
    if r["low_corr_samples"]:
        warn(f"{len(r['low_corr_samples'])} samples are low-correlation outliers (robust z < -{outlier_robust_z})")
    if "tissue" in meta.columns:
        t = meta["tissue"].reindex(expr.columns).fillna("NA").astype(str)
        r["median_corr_by_tissue"] = {k: round(float(med[t == k].median()), 3) for k in t.unique()}

    sm = expr.median(axis=0)
    z = (sm - sm.median()) / (1.4826 * (sm - sm.median()).abs().median() + 1e-12)
    r["median_shift_outliers"] = z[z.abs() > 4].round(2).to_dict()

    if "egfr_label" in meta.columns:
        m = meta.loc[in_both]
        tum = m["is_tumor"] if "is_tumor" in m.columns else pd.Series(True, index=m.index)
        lab = m.loc[tum, "egfr_label"]
        r["label_counts"] = {"mutant(1)": int((lab == 1).sum()), "wildtype(0)": int((lab == 0).sum()),
                             "unresolved_tumor": int(lab.isna().sum()), "non_tumor_excluded": int((~tum).sum())}
        if "driver_group" in m.columns:
            r["driver_group_counts"] = m.loc[tum, "driver_group"].fillna("NA").value_counts().to_dict()
        if r["label_counts"]["unresolved_tumor"]:
            warn(f"{r['label_counts']['unresolved_tumor']} tumour samples without resolved EGFR label")
    for col in ("tissue", "gender", "stage", "smoking_status"):
        if col in meta.columns:
            r[f"{col}_counts"] = meta[col].astype(str).value_counts().to_dict()
    return r

def to_markdown(r: dict, title: str) -> str:
    L = [f"# Data Quality Report — {title}", ""]
    L += [f"- Probes: {r['n_probes']}", f"- Samples: {r['n_samples']}",
          f"- Missing fraction: {r['missing_fraction']:.4f}",
          f"- Value range: [{r['value_min']:.2f}, {r['value_max']:.2f}] (log2-like: {r['looks_log2_scale']})",
          f"- Constant probes: {r['constant_probes']}",
          f"- Median inter-sample corr (log2): typical {r['median_sample_corr_median']:.3f}, min {r['median_sample_corr_min']:.3f}"]
    if "median_corr_by_tissue" in r:
        L.append(f"- Median corr by tissue: {r['median_corr_by_tissue']}")
    if "driver_group_counts" in r:
        L.append(f"- Driver groups (tumours): {r['driver_group_counts']}")
    if "label_counts" in r:
        L.append(f"- EGFR labels: {r['label_counts']}")
    for k in ("tissue_counts", "gender_counts", "stage_counts", "smoking_status_counts"):
        if k in r:
            L.append(f"- {k}: {r[k]}")
    L += ["", "## Warnings"] + ([f"- {w}" for w in r["warnings"]] or ["- none"])
    if r["low_corr_samples"]:
        L += ["", "## Low-correlation outlier samples", *(f"- {k}: {v}" for k, v in r["low_corr_samples"].items())]
    return "\n".join(L) + "\n"
