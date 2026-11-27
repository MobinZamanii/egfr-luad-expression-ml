import gzip, numpy as np, pandas as pd
from src.data.cel_header import parse_scan_datetime, scan_table
from src.data.metadata import extract_sample_table
from src.analysis.batch import run_batch

def test_scan_date_parsing(tmp_path):
    txt = "DatHeader=[0..20367] 215L-T2:CLS=4733 RWS=4733 XIN=3 YIN=3 VE=30 2.0 06/21/07 12:03:35 50205710 M10 U133_Plus_2.1sq 6"
    dt, _ = parse_scan_datetime(txt)
    assert dt == pd.Timestamp(2007, 6, 21, 12, 3, 35)
    iso = "a\x00f\x002\x000\x00"  # padding must not break search
    assert pd.isna(parse_scan_datetime(iso)[0])
    for i, d in enumerate(["06/21/07", "07/02/07"]):
        with gzip.open(tmp_path / f"GSM{100+i}.CEL.gz", "wb") as f:
            f.write(b"[CEL]\nVersion=3\nDatHeader=[0..1] X " + f"{d} 10:00:00 abc".encode())
    t = scan_table(tmp_path)
    assert list(t["sample_id"]) == ["GSM100", "GSM101"] and t["scan_datetime"].notna().all()

def test_mixed_key_rows():
    ids = ["GSM1", "GSM2", "GSM3"]
    h = {"!Sample_geo_accession": [ids],
         "!Sample_characteristics_ch1": [["age (years): 55", "age (years): 60", "tissue: normal"],
                                         ["gender: f", "gender: m", "gender: f"]]}
    df = extract_sample_table(h)
    assert df.loc["GSM1", "age_(years)"] == "55" and pd.isna(df.loc["GSM3", "age_(years)"])
    assert df.loc["GSM3", "tissue"] == "normal" and df.loc["GSM2", "gender"] == "m"

def test_run_batch_smoke(tmp_path):
    rng = np.random.default_rng(0)
    n, g = 60, 300
    ids = [f"GSM{773540+i}" for i in range(n)]
    y = np.r_[np.zeros(30), np.ones(30)]
    expr = pd.DataFrame(2 ** rng.normal(7, 1, (g, n)), index=[f"p{i}" for i in range(g)], columns=ids)
    meta = pd.DataFrame({"title": [f"KH{i:03d}" for i in range(n)], "tissue": "primary lung tumor",
                         "gender": rng.choice(["female", "male"], n), "is_tumor": True, "egfr_label": y,
                         "pathological_stage": rng.choice(["IA", "IB"], n)}, index=ids)
    scan = pd.DataFrame({"sample_id": ids, "scan_datetime": pd.Timestamp(2007, 1, 1) + pd.to_timedelta(np.arange(n) * 3, unit="D"),
                         "header_snippet": ""})
    res = run_batch(expr, meta, scan, tmp_path / "f", tmp_path / "r.md", n_top=100)
    assert res["scan_auc"] > 0.9 and (tmp_path / "r.md").exists()
