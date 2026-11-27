"""Sample metadata extraction and EGFR label derivation.

IMPORTANT: GEO characteristic wording differs between series. The label parser is
deliberately tolerant and records *how* each label was derived. Always inspect
`label_value_audit()` output on the real GSE31210 before trusting the labels.
"""
from __future__ import annotations
import re
import pandas as pd

def _flat_single(header, key):
    rows = header.get(key, [])
    return rows[0] if rows else None

def extract_sample_table(header: dict) -> pd.DataFrame:
    """One row per sample; 'key: value' characteristics become columns."""
    acc = _flat_single(header, "!Sample_geo_accession")
    if acc is None:
        raise ValueError("!Sample_geo_accession missing from series header")
    df = pd.DataFrame(index=pd.Index(acc, name="sample_id"))
    for key, out in [("!Sample_title", "title"), ("!Sample_source_name_ch1", "source_name"),
                     ("!Sample_platform_id", "platform_id")]:
        v = _flat_single(header, key)
        if v is not None and len(v) == len(acc):
            df[out] = v
    for row in header.get("!Sample_characteristics_ch1", []):
        if len(row) != len(acc):
            continue
        cells: dict[str, dict[str, str]] = {}
        for sid, cell in zip(acc, row):
            if ":" in cell:
                k, v = cell.split(":", 1)
                k = re.sub(r"\s+", "_", k.strip().lower())
                if v.strip():
                    cells.setdefault(k, {})[sid] = v.strip()
        for k, vals in cells.items():
            col, n = k, 2
            # same key in a later row: fill if it covers different samples, else keep as a duplicate column
            if col in df.columns and df.loc[list(vals), col].isna().all():
                df.loc[list(vals), col] = pd.Series(vals)
                continue
            while col in df.columns:
                col = f"{k}_dup{n}"
                n += 1
            df[col] = pd.Series(vals)
    return df

_POS = re.compile(r"egfr[^a-z0-9]{0,3}(?:mutation|mutant|mut)?\s*(?:\+|positive|pos\b|mutated)")
_NEG = re.compile(r"egfr[^a-z0-9]{0,3}(?:mutation|mutant|mut)?\s*(?:-|negative|neg\b|wild|wt\b)")
_NEG_WORDS = re.compile(r"wild[\s\-_]?type|wildtype|\bwt\b|negative|\bnone\b|no[\s_]mutation|\bnormal\b|\bneg\b")
_POS_WORDS = re.compile(r"mutant|mutated|mutation|\bmut\b|positive|del(?:etion)?\b|l858r|l861q|g719|exon[\s_]*\d+|insertion")
_TRIPLE_NEG = re.compile(r"egfr\s*/\s*kras\s*/\s*alk\s*-")
_OTHER_DRIVER_POS = re.compile(r"\b(kras|alk)\b[\s\-]*(?:mutation|fusion|mut)?\s*\+")

def driver_group(text):
    """GSE31210-style driver category: EGFR / KRAS / ALK / triple_negative / None."""
    if text is None or (isinstance(text, float) and pd.isna(text)):
        return None
    t = str(text).lower()
    if _TRIPLE_NEG.search(t):
        return "triple_negative"
    if "egfr" in t and _POS.search(t) and not _NEG.search(t):
        return "EGFR"
    m = _OTHER_DRIVER_POS.search(t)
    return m.group(1).upper() if m else None

def parse_egfr_value(text, infer_wt_from_other_drivers: bool = False) -> float:
    """Map one characteristic string to 1 (mutant), 0 (wild-type) or NaN (unresolved).

    infer_wt_from_other_drivers: treat KRAS+/ALK+ tumours as EGFR wild-type. Valid ONLY
    when the cohort defines EGFR/KRAS/ALK as mutually exclusive categories (GSE31210).
    """
    if text is None or (isinstance(text, float) and pd.isna(text)):
        return float("nan")
    g = driver_group(text)
    if g == "EGFR":
        return 1.0
    if g == "triple_negative":
        return 0.0
    if g in ("KRAS", "ALK"):
        return 0.0 if infer_wt_from_other_drivers else float("nan")
    t = str(text).lower()
    if "egfr" not in t:
        return float("nan")
    if _NEG.search(t) and not _POS.search(t):
        return 0.0
    # word-style values: "mutant", "wild type", "exon 19 deletion", "no mutation" ...
    if _NEG_WORDS.search(t):          # negation wins over any mutation word
        return 0.0
    if _POS_WORDS.search(t):
        return 1.0
    return float("nan")                # unknown / n.a. / unrecognised -> unresolved

def candidate_label_columns(df: pd.DataFrame) -> list[str]:
    cols = []
    for c in df.columns:
        if "egfr" in c.lower() or "alteration" in c.lower() or "mutation" in c.lower():
            cols.append(c)
        elif df[c].astype(str).str.contains("egfr", case=False, na=False).any():
            cols.append(c)
    return cols

def label_value_audit(df: pd.DataFrame) -> dict[str, dict[str, int]]:
    """Unique values per candidate label column -> verify parsing by eye."""
    return {c: df[c].astype(str).value_counts(dropna=False).to_dict() for c in candidate_label_columns(df)}

def is_tumor(df: pd.DataFrame) -> pd.Series:
    if "tissue" not in df.columns:
        return pd.Series(True, index=df.index)
    return ~df["tissue"].fillna("").astype(str).str.contains("normal", case=False)

def parse_column(series: pd.Series, colname: str, infer_wt_from_other_drivers: bool = False) -> pd.Series:
    """Parse a whole column; if the column name itself says EGFR (e.g. 'egfr_status') and the
    value does not, the name is prepended so 'wild type' becomes 'egfr wild type'."""
    named = "egfr" in colname.lower()
    def f(v):
        if v is None or (isinstance(v, float) and pd.isna(v)):
            return float("nan")
        txt = str(v)
        if named and "egfr" not in txt.lower():
            txt = "egfr " + txt
        return parse_egfr_value(txt, infer_wt_from_other_drivers)
    return series.map(f)

def derive_egfr_label(df: pd.DataFrame, column: str | None = None,
                      infer_wt_from_other_drivers: bool = False) -> pd.DataFrame:
    """Add 'is_tumor', 'egfr_label' (1/0/NaN), 'driver_group', 'label_source'.
    Non-tumour (normal) samples always get NaN labels. Never guesses silently."""
    out = df.copy()
    cols = [column] if column else candidate_label_columns(out)
    if not cols:
        raise ValueError("No EGFR-related metadata column found; inspect metadata manually.")
    labels = pd.Series(float("nan"), index=out.index)
    groups = pd.Series([None] * len(out), index=out.index, dtype=object)
    for c in cols:
        labels = labels.fillna(parse_column(out[c], c, infer_wt_from_other_drivers))
        groups = groups.where(groups.notna(), out[c].map(driver_group))
    out["is_tumor"] = is_tumor(out)
    out["egfr_label"] = labels.where(out["is_tumor"])
    out["driver_group"] = groups.where(out["is_tumor"])
    out["label_source"] = ",".join(cols) + (" (KRAS/ALK+ inferred EGFR-WT)" if infer_wt_from_other_drivers else "")
    return out
