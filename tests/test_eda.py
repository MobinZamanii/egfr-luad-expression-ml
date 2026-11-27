import numpy as np, pandas as pd
from src.analysis.eda import or_woolf, holm, run_eda, find_clinical_columns

def test_or_and_holm():
    o, lo, hi = or_woolf(30, 10, 10, 30)
    assert o > 1 and lo < o < hi
    adj = holm([0.01, 0.04, 0.03])
    assert adj[0] == 0.03 and max(adj) <= 1

def test_find_columns():
    m = pd.DataFrame(columns=["gender", "smoking_status", "age_(years)", "pathological_stage", "tnm_x_stage"])
    c = find_clinical_columns(m)
    assert c["sex"] == "gender" and c["smoking"] == "smoking_status" and c["age"] == "age_(years)"
    assert c["stage"] == "pathological_stage"

def test_run_eda_smoke(tmp_path):
    rng = np.random.default_rng(0)
    n, g = 60, 400
    ids = [f"S{i}" for i in range(n)]
    y = rng.integers(0, 2, n).astype(float)
    expr = pd.DataFrame(2 ** rng.normal(7, 1, (g, n)), index=[f"p{i}" for i in range(g)], columns=ids)
    meta = pd.DataFrame({"tissue": ["primary lung tumor"] * n, "gender": rng.choice(["m", "f"], n),
                         "smoking_status": rng.choice(["a", "b"], n), "age": rng.integers(40, 80, n),
                         "is_tumor": True, "egfr_label": y}, index=ids)
    out = run_eda(expr, meta, tmp_path / "f", tmp_path / "r", tmp_path / "rep.md", egfr_probes=["p0", "nope"], n_top=200)
    assert out["n"] == n and (tmp_path / "rep.md").exists() and (tmp_path / "f" / "pca_overview.png").exists()


def test_order_association():
    from src.analysis.eda import order_association, sample_order
    ids = [f"GSM{1000+i}" for i in range(40)]
    y = np.r_[np.zeros(20), np.ones(20)]
    meta = pd.DataFrame({"egfr_label": y}, index=ids)
    scores = pd.DataFrame({"PC1": np.arange(40.0), "PC2": np.zeros(40)}, index=ids)
    r = order_association(scores, meta)
    assert r["auc_order_predicts_mutant"] > 0.99 and sample_order(ids).iloc[0] == 1000
