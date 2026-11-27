import numpy as np, pandas as pd
from src.models.frozen import freeze_models, load_frozen, to_ranks, cohort_zscore
from src.evaluation.external import evaluate_cohort, calibration

def make(n, g, shift_scale, seed, prevalence=0.5):
    rng = np.random.default_rng(seed)
    y = (rng.random(n) < prevalence).astype(int)
    Z = rng.normal(0, 1, (n, g))
    Z[:, 0] += 1.5 * y            # EGFR
    Z[:, 1] += 1.0 * y
    scale = rng.uniform(0.5, 2, g) if shift_scale else np.ones(g)
    off = rng.uniform(5, 9, g) if shift_scale else 8 * np.ones(g)
    X = pd.DataFrame(Z * scale + off, columns=["EGFR", "G1"] + [f"G{i}" for i in range(2, g)],
                     index=[f"S{seed}_{i}" for i in range(n)])
    return X, y

def test_freeze_validate_roundtrip(tmp_path):
    Xd, yd = make(120, 150, False, 0)
    Xe, ye = make(90, 150, True, 1, prevalence=0.2)         # different platform scale + prevalence
    man = freeze_models(Xd, yd, list(Xd.columns), tmp_path / "fr", n_prefilter=60, quick=True)
    assert len(man["models"]) == 10                           # 8 models + 2 baselines
    man2, models = load_frozen(tmp_path / "fr")
    tab = pd.DataFrame({"label": ye, "kras": np.where(ye == 0, np.arange(len(ye)) % 2, np.nan)}, index=Xe.index)
    res, kr = evaluate_cohort("EXT", Xe, tab, man2, models, tmp_path / "o", tmp_path / "f", n_boot=100)
    r = res.set_index("model")
    assert r.loc["enet_primary_zscore", "auc"] > 0.7 and r.loc["egfr_baseline_zscore", "auc"] > 0.7
    assert (tmp_path / "f" / "calibration_EXT.png").exists() and len(kr) > 0
    assert r.loc["enet_primary_zscore", "cal_intercept"] < 0     # prevalence 0.2 vs 0.5 in development

def test_tamper_detection(tmp_path):
    Xd, yd = make(80, 80, False, 0)
    freeze_models(Xd, yd, list(Xd.columns), tmp_path / "fr", n_prefilter=40, quick=True)
    f = next((tmp_path / "fr").glob("enet_primary_zscore.joblib"))
    f.write_bytes(f.read_bytes() + b"x")
    try:
        load_frozen(tmp_path / "fr")
        assert False, "should have refused"
    except RuntimeError as e:
        assert "hash mismatch" in str(e)

def test_harmonisation_helpers():
    X = pd.DataFrame({"a": [1.0, 2, 3], "b": [10.0, 20, 30]})
    z = cohort_zscore(X)
    assert abs(z["a"].mean()) < 1e-12 and abs(z["a"].std(ddof=0) - 1) < 1e-12
    r = to_ranks(X)
    assert r.iloc[0].tolist() == [0.5, 1.0]
    c = calibration(np.array([0, 0, 1, 1, 0, 1]), np.array([.1, .2, .8, .9, .3, .7]))
    assert c["cal_slope"] > 0


def test_missing_values_are_imputed_label_free(tmp_path):
    Xd, yd = make(100, 100, False, 0)
    freeze_models(Xd, yd, list(Xd.columns), tmp_path / "fr", n_prefilter=40, quick=True)
    man, models = load_frozen(tmp_path / "fr")
    Xe, ye = make(60, 100, True, 1)
    Xe.iloc[3:9, 0] = np.nan                 # a few missing values in EGFR
    Xe.iloc[:, 1] = np.nan                   # one gene with no data at all
    tab = pd.DataFrame({"label": ye}, index=Xe.index)
    res, _ = evaluate_cohort("NAN", Xe, tab, man, models, tmp_path / "o", tmp_path / "f", n_boot=50)
    assert np.isfinite(res["auc"]).all()
    b = res.set_index("model").loc["egfr_baseline_zscore", "imputed_frac"]
    assert abs(b - 6 / 60) < 1e-9            # baseline uses EGFR only: 6 of 60 entries imputed
