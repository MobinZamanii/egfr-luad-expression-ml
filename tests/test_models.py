import numpy as np, pandas as pd
from src.models.gene_models import GenePipeline
from src.evaluation.stability import selection_stability
from src.evaluation.cv import evaluate, paired_auc_diff
from src.evaluation.run_models import run_models

def synth_genes(n=100, g=300, seed=0):
    rng = np.random.default_rng(seed)
    y = rng.integers(0, 2, n)
    X = rng.normal(0, 1, (n, g))
    X[:, 0] += 1.5 * y            # 'EGFR'
    X[:, 1] += 1.0 * y
    cols = ["EGFR", "GENE1"] + [f"G{i}" for i in range(2, g)]
    X = pd.DataFrame(X, index=[f"S{i}" for i in range(n)], columns=cols)
    tab = pd.DataFrame({"label": y, "scan_batch": rng.choice(["a", "b", "c", "d"], n)}, index=X.index)
    return X, tab

def test_gene_pipeline_no_leak_api():
    X, tab = synth_genes()
    y = tab["label"].values
    est = GenePipeline(model="enet", n_prefilter=100, quick=True, n_jobs=1).fit(X.iloc[:70], y[:70])
    p = est.predict_proba(X.iloc[70:])
    assert p.shape == (30, 2) and set(est.genes_) <= set(X.columns) and len(est.genes_) == 100
    assert est.coef_series() is not None

def test_models_and_stability(tmp_path):
    X, tab = synth_genes()
    res = run_models(X, tab, ["enet", "rf"], tmp_path / "m", tmp_path / "r.md", n_repeats=1, n_prefilter=100,
                     quick=True, n_jobs=1)
    assert {"enet", "rf"} <= set(res["model"]) and (tmp_path / "r.md").exists()
    assert res.loc[res.model == "enet", "pooled_auc"].min() > 0.7
    assert (tmp_path / "m" / "enet_repeated_gene_stability.csv").exists()

def test_stability_function():
    a = pd.Series({"A": 1.0, "B": -0.5}); b = pd.Series({"A": 0.8, "C": 0.2})
    top, summ, _ = selection_stability([a, b])
    assert top.iloc[0]["gene"] == "A" and top.iloc[0]["freq"] == 1.0
    assert abs(summ["mean_pairwise_jaccard"] - 1 / 3) < 1e-9

def test_paired_diff():
    rng = np.random.default_rng(0); y = rng.integers(0, 2, 200)
    good = y + rng.normal(0, .5, 200); bad = rng.normal(0, 1, 200)
    d = paired_auc_diff(y, good, bad, n_boot=300)
    assert d["delta_auc"] > 0.2 and d["ci"][0] > 0


def test_expr_floor_and_exclusions(tmp_path):
    X, tab = synth_genes()
    X.iloc[:, 5:30] = X.iloc[:, 5:30] * 0.01 - 10          # weakly expressed genes with tiny means
    est = GenePipeline(model="l2", n_prefilter=50, quick=True, n_jobs=1, min_expr_quantile=0.5).fit(X, tab["label"].values)
    assert not set(est.genes_) & set(X.columns[5:30])
    tab["driver_group"] = np.where(tab["label"] == 1, "EGFR", np.where(np.arange(len(tab)) % 3 == 0, "KRAS", "triple_negative"))
    res = run_models(X, tab, ["l2"], tmp_path / "m", tmp_path / "r.md", n_repeats=1, n_prefilter=50, quick=True, n_jobs=1,
                     exclude_groups=["KRAS"], exclude_genes=["G7", "G9"], tag="x")
    assert "excluded driver groups=['KRAS']" in (tmp_path / "r.md").read_text() and (tmp_path / "m" / "summary.csv").exists()
