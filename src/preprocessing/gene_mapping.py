"""Probe -> gene mapping (GEO platform annotation) and label-free probe collapsing."""
from __future__ import annotations
import gzip, io, re
from pathlib import Path
import numpy as np
import pandas as pd

def load_annotation(path) -> pd.DataFrame:
    """Read a GEO '*.annot.gz' / SOFT platform table. Returns ID, symbol, entrez (+ chromosome text if present)."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    lines, in_table, all_lines = [], False, []
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table:
                lines.append(line)
            elif not line.startswith(("^", "!", "#")) and line.strip():
                all_lines.append(line)      # fallback: plain tab-delimited table without SOFT markers
    if not lines:
        lines = all_lines
    if not lines:
        raise ValueError(f"No platform table found in {path}")
    raw = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, quoting=3, low_memory=False)
    low = {c.lower().strip(): c for c in raw.columns}
    def col(*names):
        for n in names:
            if n in low:
                return low[n]
        return None
    c_id = col("id", "id_ref", "probe_id", "probeid", "probe", "name")
    c_sym = col("gene symbol", "gene_symbol", "genesymbol", "symbol", "gene name", "gene_name", "gene")
    c_ent = col("entrez_gene_id", "entrez gene id", "entrezgene", "entrez_id", "gene id", "entrez gene", "locuslink", "locus link")
    if c_id is None:
        c_id = raw.columns[0]
    if c_sym is None and c_ent is None:
        raise ValueError(f"Annotation has neither a gene-symbol nor an Entrez column. Columns: {list(raw.columns)[:20]}")
    out = pd.DataFrame({"probe": raw[c_id].astype(str).str.strip(),
                        "symbol": raw[c_sym] if c_sym else np.nan})
    if c_ent:
        out["entrez"] = raw[c_ent]
    c_chr = col("chromosomal location", "chromosome annotation", "chromosome")
    if c_chr:
        out["chromosome_text"] = raw[c_chr]
    return out

def find_annotation(raw_dir, gpl):
    cands = [c for c in sorted(Path(raw_dir).glob(f"{gpl}*"))
             if c.is_file() and c.suffix not in (".sha256", ".part") and c.stat().st_size > 100]
    cands.sort(key=lambda c: ("annot" not in c.name.lower() and "family" not in c.name.lower(), c.name))
    return cands[0] if cands else None

def entrez_to_symbol(annot: pd.DataFrame) -> dict:
    """Entrez id -> symbol from an annotation that has both (e.g. GPL570); ambiguous ids are dropped."""
    if "entrez" not in annot.columns:
        return {}
    a = annot.dropna(subset=["entrez", "symbol"]).copy()
    a["entrez"] = a["entrez"].astype(str).str.strip()
    a = a[~a["entrez"].str.contains("///", regex=False) & ~a["symbol"].astype(str).str.contains("///", regex=False)]
    a = a[a["entrez"].str.fullmatch(r"\d+") & (a["symbol"].astype(str).str.strip() != "")]
    return a.drop_duplicates("entrez").set_index("entrez")["symbol"].astype(str).str.strip().to_dict()

def clean_mapping(annot: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Keep probes that map to exactly one gene symbol."""
    a = annot.copy()
    a["symbol"] = a["symbol"].fillna("").astype(str).str.strip()
    n0 = len(a)
    unmapped = (a["symbol"] == "") | a["symbol"].isin(["---", "NA", "nan"])
    multi = a["symbol"].str.contains("///", regex=False)
    keep = a[~unmapped & ~multi].drop_duplicates("probe")
    stats = {"probes_in_annotation": n0, "unmapped": int(unmapped.sum()),
             "multi_gene_dropped": int((multi & ~unmapped).sum()), "probes_kept": len(keep),
             "genes": int(keep["symbol"].nunique())}
    return keep.reset_index(drop=True), stats

_CHR = re.compile(r"(?i)^\s*chr(?:omosome)?[_ ]*([0-9]{1,2}|X|Y|M)")

def parse_chromosome(text):
    m = _CHR.match(str(text)) if text is not None else None
    return m.group(1).upper() if m else None

def collapse_to_genes(expr_log: pd.DataFrame, mapping: pd.DataFrame):
    """probes x samples (log2) -> genes x samples, one probe per gene = highest mean expression.

    The choice is label-free (uses expression only), so it cannot leak the target.
    Returns (gene matrix, table gene->chosen probe).
    """
    m = mapping[mapping["probe"].isin(expr_log.index)].copy()
    m["mean_expr"] = expr_log.loc[m["probe"]].mean(axis=1).values
    best = m.sort_values("mean_expr", ascending=False).drop_duplicates("symbol")
    best = best.set_index("symbol")
    genes = expr_log.loc[best["probe"].values].copy()
    genes.index = best.index
    keep = ["probe", "mean_expr"] + (["chromosome_text"] if "chromosome_text" in best.columns else [])
    return genes.sort_index(), best[keep].sort_index()
