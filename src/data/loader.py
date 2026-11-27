"""Parse a GEO series-matrix file into (raw sample header, expression matrix)."""
from __future__ import annotations
import gzip, io
from collections import defaultdict
from pathlib import Path
import pandas as pd

TABLE_BEGIN = "!series_matrix_table_begin"
TABLE_END = "!series_matrix_table_end"

def _open(path):
    path = Path(path)
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.suffix == ".gz" \
        else open(path, encoding="utf-8", errors="replace")

def _split(line: str) -> list[str]:
    return [x.strip().strip('"') for x in line.rstrip("\n").split("\t")]

def parse_series_matrix(path, metadata_only: bool = False):
    """Return (header: dict[str, list[list[str]]], expr: DataFrame | None).

    header maps '!Sample_xxx' / '!Series_xxx' keys to a list of rows (a key such as
    '!Sample_characteristics_ch1' repeats once per characteristic line).
    expr is probes x samples (float).
    """
    header: dict[str, list[list[str]]] = defaultdict(list)
    table_lines: list[str] = []
    in_table = False
    with _open(path) as f:
        for line in f:
            if line.startswith(TABLE_BEGIN):
                if metadata_only:
                    break
                in_table = True
                continue
            if line.startswith(TABLE_END):
                break
            if in_table:
                table_lines.append(line)
            elif line.startswith("!"):
                parts = _split(line)
                header[parts[0]].append(parts[1:])
    expr = None
    if table_lines:
        expr = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t", index_col=0,
                           quotechar='"', na_values=["null", "NA", ""])
        expr.index = expr.index.astype(str).str.strip('"')
        expr.columns = [str(c).strip('"') for c in expr.columns]
        expr = expr.apply(pd.to_numeric, errors="coerce")
    return dict(header), expr

def load_expression(path) -> pd.DataFrame:
    _, expr = parse_series_matrix(path)
    if expr is None or expr.empty:
        raise ValueError(f"No expression table found in {path}")
    return expr
