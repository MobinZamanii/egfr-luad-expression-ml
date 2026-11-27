import gzip, numpy as np, pandas as pd
from src.preprocessing.build_external import build_external, parse_mut_wt, decide_scale
from src.preprocessing.gene_mapping import load_annotation, entrez_to_symbol

def write_series(path, n=20, probes=("r1", "r2", "r3", "r4"), values=None, hist=True):
    q = lambda xs: "\t".join(f'"{x}"' for x in xs)
    ids = [f"GSM{i}" for i in range(n)]
    L = ["!Sample_geo_accession\t" + q(ids), "!Sample_platform_id\t" + q(["GPLX"] * n)]
    if hist:
        L.append("!Sample_characteristics_ch1\t" + q(["histology: " + ("AD" if i < n - 2 else "SQ") for i in range(n)]))
    L.append("!Sample_characteristics_ch1\t" + q([f"egfr_status: {'Mut' if i % 3 == 0 else 'Wt'}" for i in range(n)]))
    L.append("!Sample_characteristics_ch1\t" + q([f"k-ras_status: {'Mut' if i % 5 == 0 else 'Wt'}" for i in range(n)]))
    L += ["!series_matrix_table_begin", '"ID_REF"\t' + q(ids)]
    rng = np.random.default_rng(0)
    for pr in probes:
        v = rng.normal(8, 1, n) if values is None else values
        L.append(f'"{pr}"\t' + "\t".join(f"{x:.3f}" for x in v))
    L.append("!series_matrix_table_end")
    with gzip.open(path, "wt") as f:
        f.write("\n".join(L) + "\n")

def test_symbol_annotation_path(tmp_path):
    write_series(tmp_path / "GSEX_series_matrix.txt.gz")
    (tmp_path / "GPLX_table.txt").write_text("ID\tGENE_SYMBOL\tGB_ACC\nr1\tEGFR\tA\nr2\tEGFR\tB\nr3\tTP53\tC\nr4\t\tD\n" + "# pad\n" * 60)
    st = {"platform": "GPLX", "label_column": "egfr_status", "histology_column": "histology", "luad_values": ["AD"], "kras_column": "k-ras_status"}
    X, tab, chosen, info = build_external("GSEX", st, tmp_path)
    assert info["n_luad"] == 18 and set(X.columns) == {"EGFR", "TP53"} and tab["label"].isin([0, 1]).all()
    assert "kras" in tab and info["egfr_x_kras_mutant_both"] >= 0 and "log2-scale" in info["scale"]

def test_entrez_only_annotation_uses_gpl570(tmp_path):
    write_series(tmp_path / "GSEX_series_matrix.txt.gz", hist=False)
    (tmp_path / "GPLX_table.txt").write_text("ID\tENTREZ_GENE_ID\nr1\t1956\nr2\t7157\nr3\t7157\nr4\t\n" + "# pad\n" * 60)
    a570 = pd.DataFrame({"probe": ["a", "b"], "symbol": ["EGFR", "TP53"], "entrez": ["1956", "7157"]})
    assert entrez_to_symbol(a570) == {"1956": "EGFR", "7157": "TP53"}
    X, tab, _, info = build_external("GSEX", {"platform": "GPLX", "label_column": "egfr_status"}, tmp_path, a570)
    assert set(X.columns) == {"EGFR", "TP53"} and "GPL570" in info["mapping"]

def test_entrez_probe_ids_without_annotation(tmp_path):
    write_series(tmp_path / "GSEY_series_matrix.txt.gz", probes=("1956", "7157"), hist=False)
    a570 = pd.DataFrame({"probe": ["a", "b"], "symbol": ["EGFR", "TP53"], "entrez": ["1956", "7157"]})
    X, tab, _, info = build_external("GSEY", {"platform": None, "label_column": "egfr_status"}, tmp_path, a570)
    assert set(X.columns) == {"EGFR", "TP53"}

def test_helpers():
    assert parse_mut_wt("Mut") == 1 and parse_mut_wt("Wt") == 0 and np.isnan(parse_mut_wt("NA"))
    lin, note, *_ = decide_scale(pd.DataFrame({"a": [10.0, 5000.0]}))
    assert "log2(x+1)" in note and lin.max().max() < 14
