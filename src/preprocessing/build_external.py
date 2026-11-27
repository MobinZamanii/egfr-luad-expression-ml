"""Gene-level matrices for external cohorts. Uses expression and metadata only for QC; no model, no performance."""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
from ..data.loader import parse_series_matrix
from ..data.metadata import extract_sample_table, parse_column
from .gene_mapping import clean_mapping, collapse_to_genes, entrez_to_symbol, load_annotation, find_annotation

def parse_mut_wt(v) -> float:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return np.nan
    t = str(v).strip().lower()
    if t.startswith(("mut", "yes", "+", "pos")):
        return 1.0
    if t.startswith(("wt", "wild", "no", "-", "neg")):
        return 0.0
    return np.nan

def decide_scale(expr: pd.DataFrame):
    lo, hi = float(np.nanmin(expr.values)), float(np.nanmax(expr.values))
    if lo < 0:
        return expr, f"as is (range [{lo:.2f}, {hi:.2f}] has negatives: log-ratio-like)", lo, hi
    if hi > 100:
        return np.log2(expr.clip(lower=0) + 1.0), f"log2(x+1) applied (range [{lo:.2f}, {hi:.2f}] looks linear)", lo, hi
    return expr, f"as is (range [{lo:.2f}, {hi:.2f}] looks log2-scale)", lo, hi

def build_external(gse: str, settings: dict, raw_dir, gpl570_annot: pd.DataFrame | None = None):
    raw_dir = Path(raw_dir)
    path = raw_dir / f"{gse}_series_matrix.txt.gz"
    header, expr = parse_series_matrix(path)
    meta = extract_sample_table(header)
    info = {"gse": gse, "n_series_samples": int(meta.shape[0]), "n_probes": int(expr.shape[0])}

    keep = pd.Series(True, index=meta.index)
    hc = settings.get("histology_column")
    if hc and hc in meta.columns:
        keep &= meta[hc].astype(str).str.strip().isin(settings.get("luad_values", []))
    info["n_luad"] = int(keep.sum())
    lc = settings["label_column"]
    lab = parse_column(meta[lc], lc)
    info["n_label_unresolved_among_luad"] = int((lab[keep].isna()).sum())
    keep &= lab.notna()
    samples = [s for s in meta.index[keep] if s in expr.columns]
    expr = expr[samples]
    expr, scale_note, lo, hi = decide_scale(expr)
    info["scale"] = scale_note

    # probe -> symbol
    plat = settings.get("platform")
    ann_path = find_annotation(raw_dir, plat) if plat else None
    mapping_note = ""
    if ann_path is not None:
        annot = load_annotation(ann_path)
        sym = annot["symbol"].astype(object).fillna("").astype(str).str.strip()      # fillna first: pandas>=3 keeps NaN in str columns
        n_sym = int((~sym.isin(["", "---", "nan", "NA"])).sum())
        if n_sym >= 0.2 * len(annot):
            mapping, mstats = clean_mapping(annot)
            mapping_note = f"symbols from {ann_path.name}"
        elif "entrez" in annot.columns and gpl570_annot is not None:
            e2s = entrez_to_symbol(gpl570_annot)
            a2 = annot.copy()
            a2["symbol"] = a2["entrez"].astype(str).str.strip().map(e2s)
            mapping, mstats = clean_mapping(a2)
            mapping_note = f"Entrez ids of {ann_path.name} mapped to symbols with GPL570"
        else:
            raise ValueError(f"{ann_path.name}: no usable symbol column. Columns: {list(annot.columns)}")
    else:
        idx = pd.Series(expr.index.astype(str))
        if idx.str.fullmatch(r"\d+").mean() > 0.8 and gpl570_annot is not None:      # probe ids are Entrez ids
            e2s = entrez_to_symbol(gpl570_annot)
            mapping, mstats = clean_mapping(pd.DataFrame({"probe": idx, "symbol": idx.map(e2s)}))
            mapping_note = "probe ids are Entrez ids -> symbols via GPL570"
        else:
            raise FileNotFoundError(f"No annotation file found for {plat} in {raw_dir} and probe ids are not Entrez ids "
                                    f"(first ids: {list(expr.index[:5])}).")
    info["mapping"] = mapping_note
    info.update({f"map_{k}": v for k, v in mstats.items()})
    genes, chosen = collapse_to_genes(expr, mapping)
    X = genes.T
    info["n_genes"] = int(X.shape[1])
    info["n_samples_used"] = int(X.shape[0])
    info["EGFR_probe_chosen"] = chosen.loc["EGFR", "probe"] if "EGFR" in chosen.index else None

    tab = pd.DataFrame(index=X.index)
    tab["label"] = lab.loc[X.index].astype(int)
    for nm, cands in {"sex": ("sex", "gender"), "age": ("age", "age_at_diagnosis"), "smoking": ("smoking_status", "smoking_(bi)"),
                      "stage": ("stage", "stage_(pathological_)", "pstage")}.items():
        for c in cands:
            if c in meta.columns:
                tab[nm] = meta.loc[X.index, c]
                break
    kc = settings.get("kras_column")
    if kc and kc in meta.columns:
        tab["kras"] = meta.loc[X.index, kc].map(parse_mut_wt)
    info["label_counts"] = tab["label"].value_counts().to_dict()
    if "kras" in tab:
        info["kras_counts"] = tab["kras"].value_counts(dropna=False).to_dict()
        info["egfr_x_kras_mutant_both"] = int(((tab["label"] == 1) & (tab["kras"] == 1)).sum())
    return X, tab, chosen, info
