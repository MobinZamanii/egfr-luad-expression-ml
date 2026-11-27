"""Metadata-based check for patients shared between two GEO cohorts.

Cohorts from the same group often reuse patients. A match on (age, sex, survival days,
vital status, EGFR status) is not proof of identity but is strong evidence; confirm in the
papers before dropping samples.
"""
from __future__ import annotations
import pandas as pd

KEYS = ["age", "sex", "survival", "status", "egfr"]

def _norm(meta: pd.DataFrame) -> pd.DataFrame:
    def pick(*names):
        for n in names:
            if n in meta.columns:
                return meta[n].astype(str).str.strip().str.lower()
        return pd.Series("na", index=meta.index)
    out = pd.DataFrame(index=meta.index)
    out["age"], out["sex"] = pick("age", "age_at_diagnosis"), pick("sex", "gender")
    out["survival"] = pick("survival_(days)", "survival_time_in_days", "survival")
    out["status"] = pick("status", "vital_status")
    out["egfr"] = pick("egfr_status", "egfr_mutation")
    return out

def metadata_overlap(meta_a: pd.DataFrame, meta_b: pd.DataFrame):
    a, b = _norm(meta_a), _norm(meta_b)
    a = a[(a["age"] != "na") & (a["survival"] != "na")]
    b = b[(b["age"] != "na") & (b["survival"] != "na")]
    a = a.rename_axis("sample_id_a").reset_index()
    b = b.rename_axis("sample_id_b").reset_index()
    pairs = a.merge(b, on=KEYS)
    summary = {"n_a": len(meta_a), "n_b": len(meta_b),
               "comparable_a": len(a), "comparable_b": len(b),   # 0 => check is uninformative, NOT 'no overlap'

               "pairs": len(pairs),
               "unique_a_matched": int(pairs["sample_id_a"].nunique()) if len(pairs) else 0,
               "unique_b_matched": int(pairs["sample_id_b"].nunique()) if len(pairs) else 0}
    return pairs, summary


def remaining_after_overlap(meta_b: pd.DataFrame, matched_ids, settings: dict) -> dict:
    """Describe cohort B after removing samples matched to another cohort.

    settings: {'label_column':..., 'histology_column':..., 'luad_values': [...]}
    """
    from .metadata import parse_column
    rest = meta_b.loc[~meta_b.index.isin(set(matched_ids))]
    res = {"n_after_removal": int(len(rest))}
    hc = settings.get("histology_column")
    if hc and hc in rest.columns:
        luad = rest[rest[hc].astype(str).str.strip().isin(settings.get("luad_values", []))]
        res["n_luad"] = int(len(luad))
    else:
        luad = rest
    lc = settings.get("label_column")
    if lc and lc in luad.columns:
        lab = parse_column(luad[lc], lc)
        res["luad_mutant"], res["luad_wildtype"] = int((lab == 1).sum()), int((lab == 0).sum())
        res["luad_unresolved"] = int(lab.isna().sum())
    return res
