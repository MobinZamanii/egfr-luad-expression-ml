import numpy as np, pandas as pd
from src.evaluation.sensitivity import stratified_table, driver_pairs, prediction_correlations, run_sensitivity
from src.evaluation.run_models import run_models

def make(n=160, seed=0):
    rng = np.random.default_rng(seed)
    y = rng.integers(0, 2, n)
    X = pd.DataFrame(rng.normal(0, 1, (n, 200)), index=[f"S{i}" for i in range(n)], columns=["EGFR"] + [f"G{i}" for i in range(1, 200)])
    X["EGFR"] += 1.3 * y
    tab = pd.DataFrame({"label": y, "scan_batch": rng.choice(["a", "b", "c", "d"], n), "stage": rng.choice(["IA", "IB", "II"], n),
                        "sex": rng.choice(["female", "male"], n), "age": rng.integers(40, 80, n).astype(float),
                        "driver_group": np.where(y == 1, "EGFR", rng.choice(["triple_negative", "KRAS"], n))}, index=X.index)
    return X, tab

def test_strata_and_pairs():
    X, tab = make()
    y = tab.label.values; p = y + np.random.default_rng(1).normal(0, .6, len(y)); b = np.random.default_rng(2).normal(0, 1, len(y))
    t = stratified_table(y, p, b, tab["stage"], "stage", n_boot=100)
    assert (t["auc_model"] > t["auc_baseline"]).all() and len(t) == 3
    d = driver_pairs(tab, p, b)
    assert set(d["EGFR vs"]) == {"triple_negative", "KRAS"}
    c = prediction_correlations(tab, p)
    assert "stage (IA<IB<II)" in set(c["variable"])

def test_run_sensitivity(tmp_path):
    X, tab = make()
    run_models(X, tab, ["enet"], tmp_path / "m", tmp_path / "r.md", n_repeats=1, n_prefilter=60, quick=True, n_jobs=1)
    out = run_sensitivity(X, tab, tmp_path / "m", tmp_path / "s.md", repeats=1)
    assert out == {"repeated": True, "lobo": True} and (tmp_path / "s.md").exists()
    assert "EGFR-mutant vs each other driver group" in (tmp_path / "s.md").read_text()


def test_sensitivity_on_variant_subset(tmp_path):
    X, tab = make()
    run_models(X, tab, ["enet"], tmp_path / "m", tmp_path / "r.md", n_repeats=1, n_prefilter=60, quick=True, n_jobs=1,
               exclude_groups=["KRAS"], tag="tn_only")
    out = run_sensitivity(X, tab, tmp_path / "m", tmp_path / "s.md", repeats=1)   # X has MORE samples than the OOF file
    assert out.get("repeated") is True
