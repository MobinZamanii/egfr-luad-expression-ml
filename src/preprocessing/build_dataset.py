"""Build the model-ready tables for the development cohort (tumours only)."""
from __future__ import annotations
import re
from pathlib import Path
import numpy as np
import pandas as pd
from ..analysis.eda import LABEL, find_clinical_columns, log2_transform, numeric
from .gene_mapping import clean_mapping, collapse_to_genes, load_annotation, parse_chromosome

def build(expr_raw, meta, annot, scan_df=None, offset: float = 1.0):
    meta = meta.copy()
    meta["is_tumor"] = meta["is_tumor"].astype(str).str.lower().eq("true") if "is_tumor" in meta else True
    common = expr_raw.columns.intersection(meta.index)
    meta = meta.loc[common]
    tum = meta.index[meta["is_tumor"] & meta[LABEL].notna()]
    expr_log = log2_transform(expr_raw[tum], offset)
    mapping, mstats = clean_mapping(annot)
    genes, chosen = collapse_to_genes(expr_log, mapping)
    if "chromosome_text" in chosen.columns:
        chosen["chromosome"] = chosen["chromosome_text"].map(parse_chromosome)
    X = genes.T                                   # samples x genes
    cols = find_clinical_columns(meta)
    tab = pd.DataFrame(index=tum)
    tab["label"] = meta.loc[tum, LABEL].astype(int)
    tab["sex"] = meta.loc[tum, cols["sex"]].astype(str) if cols["sex"] else "NA"
    tab["smoking"] = meta.loc[tum, cols["smoking"]].astype(str) if cols["smoking"] else "NA"
    tab["stage"] = meta.loc[tum, cols["stage"]].astype(str) if cols["stage"] else "NA"
    tab["age"] = numeric(meta.loc[tum, cols["age"]]) if cols["age"] else np.nan
    if "driver_group" in meta.columns:
        tab["driver_group"] = meta.loc[tum, "driver_group"]
    if scan_df is not None and len(scan_df):
        sd = scan_df.set_index("sample_id")["scan_datetime"]
        scan = pd.to_datetime(sd.reindex(tum))
        tab["scan_batch"] = scan.dt.strftime("%Y-%m")
    info = {"n_samples": len(tum), "n_genes": X.shape[1], **mstats,
            "EGFR_probe_chosen": chosen.loc["EGFR", "probe"] if "EGFR" in chosen.index else None}
    return X, tab, chosen, info
