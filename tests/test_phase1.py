import gzip
import numpy as np
from src.data.loader import parse_series_matrix
from src.data.metadata import extract_sample_table, derive_egfr_label, parse_egfr_value
from src.data.validation import audit

def make_fake(tmp_path, n=12, g=300):
    rng = np.random.default_rng(0)
    ids = [f"GSM{i}" for i in range(n)]
    alt = ["EGFR mutation+" if i % 2 == 0 else "EGFR mutation-" for i in range(n)]
    q = lambda xs: "\t".join(f'"{x}"' for x in xs)
    lines = ['!Series_title\t"fake"',
             "!Sample_geo_accession\t" + q(ids),
             "!Sample_platform_id\t" + q(["GPL570"] * n),
             "!Sample_characteristics_ch1\t" + q([f"gender: {'male' if i % 3 else 'female'}" for i in range(n)]),
             "!Sample_characteristics_ch1\t" + q([f"gene alteration status: {a}" for a in alt]),
             "!series_matrix_table_begin", '"ID_REF"\t' + q(ids)]
    for j in range(g):
        lines.append(f'"p{j}"\t' + "\t".join(f"{v:.3f}" for v in rng.normal(7, 1, n)))
    lines.append("!series_matrix_table_end")
    p = tmp_path / "fake_series_matrix.txt.gz"
    with gzip.open(p, "wt") as f:
        f.write("\n".join(lines) + "\n")
    return p

def test_parse_and_labels(tmp_path):
    h, expr = parse_series_matrix(make_fake(tmp_path))
    assert expr.shape == (300, 12)
    meta = derive_egfr_label(extract_sample_table(h))
    assert meta["egfr_label"].sum() == 6 and meta["egfr_label"].notna().all()

def test_label_parser():
    assert parse_egfr_value("EGFR mutation+") == 1
    assert parse_egfr_value("EGFR mutation-") == 0
    assert np.isnan(parse_egfr_value("KRAS mutation+"))

def test_audit(tmp_path):
    h, expr = parse_series_matrix(make_fake(tmp_path))
    meta = derive_egfr_label(extract_sample_table(h))
    r = audit(expr, meta)
    assert r["label_counts"]["unresolved_tumor"] == 0 and r["looks_log2_scale"]

def test_metadata_only(tmp_path):
    h, expr = parse_series_matrix(make_fake(tmp_path), metadata_only=True)
    assert expr is None and "!Sample_geo_accession" in h


def test_gse31210_style_labels():
    f = lambda t, inf=True: parse_egfr_value(t, inf)
    assert f("EGFR mutation +") == 1
    assert f("EGFR/KRAS/ALK -") == 0
    assert f("KRAS mutation +") == 0 and f("ALK-fusion +") == 0
    assert np.isnan(f("KRAS mutation +", False)) and np.isnan(f("ALK-fusion +", False))

def test_normal_tissue_excluded():
    import pandas as pd
    from src.data.metadata import derive_egfr_label
    df = pd.DataFrame({"tissue": ["primary lung tumor", "normal lung", "primary lung tumor"],
                       "gene_alteration_status": ["EGFR mutation +", None, "EGFR/KRAS/ALK -"]},
                      index=["a", "b", "c"])
    out = derive_egfr_label(df, infer_wt_from_other_drivers=True)
    assert out["egfr_label"].tolist()[0] == 1 and np.isnan(out["egfr_label"].iloc[1]) and out["egfr_label"].iloc[2] == 0


def test_word_style_values():
    import pandas as pd
    from src.data.metadata import parse_column
    ser = pd.Series(["wild type", "mutant", "Exon 19 deletion", "unknown", "no mutation", "L858R", None, "WT"])
    out = parse_column(ser, "egfr_status")
    assert out.iloc[:6].tolist()[:3] == [0, 1, 1] and np.isnan(out.iloc[3])
    assert out.iloc[4] == 0 and out.iloc[5] == 1 and np.isnan(out.iloc[6]) and out.iloc[7] == 0
