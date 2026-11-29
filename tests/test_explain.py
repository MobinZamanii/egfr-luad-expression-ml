import numpy as np, pandas as pd
from src.models.frozen import freeze_models, load_frozen
from src.evaluation.explain import explain_model, write_report, contributions
from tests.test_frozen_external import make

def test_explain_roundtrip(tmp_path):
    Xd, yd = make(120, 120, False, 0)
    freeze_models(Xd, yd, list(Xd.columns), tmp_path / "fr", n_prefilter=50, quick=True)
    man, models = load_frozen(tmp_path / "fr")
    Xe, ye = make(80, 120, True, 1)
    td = pd.DataFrame({"label": yd, "driver_group": np.where(yd == 1, "EGFR", np.where(np.arange(len(yd)) % 3 == 0, "KRAS", "triple_negative"))}, index=Xd.index)
    te = pd.DataFrame({"label": ye, "kras": np.where(ye == 0, np.arange(len(ye)) % 2, 0)}, index=Xe.index)
    res = explain_model("enet_primary_zscore", models["enet_primary_zscore"], {"DEV": (Xd, td), "EXT": (Xe, te)}, man["universe"], tmp_path / "fig")
    assert res["dir_summary"]["EXT"]["direction_agree"] > 0.6 and "replicated" in res          # planted signal replicates in the shifted cohort
    assert res["ablation"].iloc[-1]["EXT"] > 0.7 and (tmp_path / "fig" / "coef_enet_primary_zscore.png").exists()
    assert "EGFR-mutant vs" in res["contrasts"]["DEV"][1].columns
    write_report({"enet_primary_zscore": res}, tmp_path / "r.md")
    assert (tmp_path / "r.md").exists()
    fm = models["enet_primary_zscore"]
    C, Z, raw, miss, icpt = contributions(fm, Xe, man["universe"])
    logit = C.sum(axis=1) + icpt
    p = fm.predict_external(Xe, man["universe"])
    assert np.allclose(1 / (1 + np.exp(-logit.values)), p, atol=1e-8)       # additive explanation reproduces the prediction exactly


def test_missing_genes_are_not_counted_as_replicated(tmp_path):
    Xd, yd = make(120, 120, False, 0)
    freeze_models(Xd, yd, list(Xd.columns), tmp_path / "fr", n_prefilter=50, quick=True)
    man, models = load_frozen(tmp_path / "fr")
    Xe, ye = make(80, 120, True, 1)
    Xe["EGFR"] = np.nan                                           # EGFR unmeasured in the external cohort
    td = pd.DataFrame({"label": yd}, index=Xd.index); te = pd.DataFrame({"label": ye}, index=Xe.index)
    res = explain_model("enet_primary_zscore", models["enet_primary_zscore"], {"DEV": (Xd, td), "EXT": (Xe, te)}, man["universe"], tmp_path / "fig")
    assert "EGFR" not in res["replicated"].index
    assert res["dir_summary"]["EXT"]["reliably_measured"] < res["dir_summary"]["EXT"]["model_genes"] or "EGFR" not in res["coef_table"].index
