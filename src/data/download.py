"""Download GEO series-matrix files (stdlib only, with retries and skip-if-exists)."""
from __future__ import annotations
import hashlib, time, urllib.request
from pathlib import Path

GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo"

def series_matrix_url(gse: str) -> str:
    stub = gse[:-3] + "nnn"
    return f"{GEO_FTP}/series/{stub}/{gse}/matrix/{gse}_series_matrix.txt.gz"

def platform_annot_url(gpl: str) -> str:
    stub = gpl[:-3] + "nnn"
    return f"{GEO_FTP}/platforms/{stub}/{gpl}/annot/{gpl}.annot.gz"

def _fetch(url: str, dest: Path, retries: int = 3) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    for attempt in range(1, retries + 1):
        try:
            tmp = dest.with_suffix(dest.suffix + ".part")
            with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            tmp.rename(dest)
            return dest
        except Exception as e:  # noqa: BLE001
            if attempt == retries:
                raise RuntimeError(f"Failed to download {url}: {e}") from e
            time.sleep(2 * attempt)
    return dest

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()

def download_series(gse: str, raw_dir: str | Path, offline: bool = False) -> Path:
    raw_dir = Path(raw_dir)
    dest = raw_dir / f"{gse}_series_matrix.txt.gz"
    if offline:  # never touch the network; use the manually downloaded file
        if not dest.exists():
            raise FileNotFoundError(f"Offline mode: expected file not found: {dest}")
        path = dest
    else:
        print(f"[{gse}] using local file" if dest.exists() and dest.stat().st_size > 0
              else f"[{gse}] not found locally -> downloading")
        path = _fetch(series_matrix_url(gse), dest)
    (raw_dir / f"{gse}.sha256").write_text(sha256(path) + "\n")  # provenance
    return path

def download_platform_annotation(gpl: str, raw_dir: str | Path) -> Path:
    return _fetch(platform_annot_url(gpl), Path(raw_dir) / f"{gpl}.annot.gz")
