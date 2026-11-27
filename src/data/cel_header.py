"""Extract array scan dates from Affymetrix CEL headers (true processing batch information).

GEO series-matrix files carry no scan date; the CEL header does (GCOS CEL v3/v4 'DatHeader'
text, or 'affymetrix-scan-date' in command-console files). Dates are a batch proxy, not proof.
"""
from __future__ import annotations
import gzip, re
from pathlib import Path
import pandas as pd

DATE_RE = re.compile(r"(\d{1,2})/(\d{1,2})/(\d{2,4})\s+(\d{1,2}):(\d{2}):(\d{2})")
ISO_RE = re.compile(r"(\d{4})-(\d{2})-(\d{2})T(\d{2}):(\d{2}):(\d{2})")

def read_header_text(path, nbytes: int = 200_000) -> str:
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as f:
        raw = f.read(nbytes)
    return raw.decode("latin-1").replace("\x00", "")  # drops UTF-16 padding too

def parse_scan_datetime(text: str):
    m = ISO_RE.search(text)
    if m:
        y, mo, d, h, mi, se = map(int, m.groups())
        return pd.Timestamp(y, mo, d, h, mi, se), text[max(0, m.start() - 60): m.end() + 40]
    m = DATE_RE.search(text)
    if m:
        a, b, y, h, mi, se = map(int, m.groups())
        y = y + (2000 if y < 70 else 1900) if y < 100 else y
        mo, d = (a, b) if a <= 12 else (b, a)          # assume MM/DD/YY unless impossible
        try:
            return pd.Timestamp(y, mo, d, h, mi, se), text[max(0, m.start() - 60): m.end() + 40]
        except ValueError:
            return pd.NaT, text[max(0, m.start() - 60): m.end() + 40]
    return pd.NaT, ""

def scan_table(cel_dir) -> pd.DataFrame:
    rows = []
    for p in sorted(Path(cel_dir).glob("*.CEL*")):
        m = re.match(r"(GSM\d+)", p.name)
        if not m:
            continue
        dt, snip = parse_scan_datetime(read_header_text(p))
        rows.append({"sample_id": m.group(1), "scan_datetime": dt, "header_snippet": snip.strip()})
    return pd.DataFrame(rows)
