"""Check whether candidate external cohorts can support EGFR validation.

Needs: EGFR label present? platform compatible with primary? sample count?
Downloads each series matrix (can be large) but parses only the header.
"""
from __future__ import annotations
import pandas as pd
from .download import download_series
from .loader import parse_series_matrix
from .metadata import extract_sample_table, candidate_label_columns, derive_egfr_label, parse_column

def check_cohort(gse: str, raw_dir, primary_platform: str = "GPL570", offline: bool = False) -> dict:
    path = download_series(gse, raw_dir, offline=offline)
    header, _ = parse_series_matrix(path, metadata_only=True)
    meta = extract_sample_table(header)
    plat = sorted(set(meta.get("platform_id", pd.Series(dtype=str)).dropna()))
    cols = candidate_label_columns(meta)
    n_mut = n_wt = 0
    if cols:
        try:
            lab = derive_egfr_label(meta)["egfr_label"]
            n_mut, n_wt = int((lab == 1).sum()), int((lab == 0).sum())
        except ValueError:
            pass
    values = {}
    for c in cols:
        vc = meta[c].astype(str).value_counts(dropna=False).head(12)
        parsed = parse_column(meta[c], c)
        values[c] = {"top_values": vc.to_dict(),
                     "parsed": {"mutant": int((parsed == 1).sum()), "wildtype": int((parsed == 0).sum()),
                                "unresolved": int(parsed.isna().sum())}}
    hist = {}
    for hc in ("histology", "histologic_type", "histological_type"):
        if hc in meta.columns:
            hist = meta[hc].astype(str).value_counts().head(10).to_dict()
    return {"gse": gse, "egfr_values": values, "histology_counts": hist, "n_samples": len(meta), "platforms": plat,
            "same_platform_as_primary": plat == [primary_platform],
            "characteristic_columns": [c for c in meta.columns if c not in ("title", "source_name", "platform_id")],
            "egfr_candidate_columns": cols, "n_egfr_mutant": n_mut, "n_egfr_wildtype": n_wt,
            "usable_for_validation": bool(cols) and n_mut >= 10 and n_wt >= 10}

def feasibility_report(gses, raw_dir, primary_platform="GPL570", offline=False) -> str:
    rows, L = [], ["# External Validation Feasibility", ""]
    for g in gses:
        try:
            rows.append(check_cohort(g, raw_dir, primary_platform, offline))
        except Exception as e:  # noqa: BLE001
            rows.append({"gse": g, "error": str(e)})
    for r in rows:
        L.append(f"## {r['gse']}")
        if "error" in r:
            L += [f"- ERROR: {r['error']}", ""]
            continue
        L += [f"- Samples: {r['n_samples']}", f"- Platform(s): {r['platforms']} "
              f"(same as primary: {r['same_platform_as_primary']})",
              f"- Metadata columns: {r['characteristic_columns']}",
              f"- EGFR-related columns: {r['egfr_candidate_columns'] or 'NONE'}",
              f"- EGFR mutant / wild-type (combined parse): {r['n_egfr_mutant']} / {r['n_egfr_wildtype']}",
              f"- Histology: {r['histology_counts'] or 'n/a'}"]
        for col, info in r["egfr_values"].items():
            L.append(f"  - `{col}`: parsed {info['parsed']}; raw values: {info['top_values']}")
        L += [
              f"- **Usable for validation (auto-check only): {r['usable_for_validation']}**", ""]
    L.append("Note: cohorts without a parsed EGFR label may still have it in supplementary "
             "files or the paper. Check manually before discarding. Also consider TCGA-LUAD.")
    return "\n".join(L) + "\n"
