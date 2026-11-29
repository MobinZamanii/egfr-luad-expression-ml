import numpy as np, pandas as pd
from src.evaluation.pathways import set_enrichment, read_gmt, bh_fdr, replication_table, run_pathways

def synth(n=120, g=600, seed=0, shift=0.9):
    rng = np.random.default_rng(seed)
    y = rng.integers(0, 2, n)
    X = pd.DataFrame(rng.normal(0, 1, (n, g)), columns=[f"G{i}" for i in range(g)])
    X.iloc[:, :30] += shift * y[:, None]            # planted pathway: genes 0..29 higher in mutants
    return X, y

def test_planted_set_detected_and_null_not():
    X, y = synth()
    sets = {"UP": [f"G{i}" for i in range(30)], "NULL": [f"G{i}" for i in range(300, 340)], "SMALL": ["G1", "G2"]}
    r = set_enrichment(X, y, sets, B=400).set_index("set")
    assert r.loc["UP", "S"] > 0 and r.loc["UP", "p"] < 0.01 and r.loc["UP", "fdr"] < 0.05
    assert r.loc["NULL", "p"] > 0.05 and "SMALL" not in r.index          # sets below min size are skipped

def test_stratified_permutation_runs_and_missing_genes_dropped():
    X, y = synth()
    X.iloc[:60, 500] = np.nan
    X.iloc[:, 400:410] = np.where(np.arange(len(X))[:, None] < 40, np.nan, X.iloc[:, 400:410])   # >10% missing -> dropped
    strata = np.where(np.arange(len(X)) % 2 == 0, "a", "b")
    r = set_enrichment(X, y, {"UP": [f"G{i}" for i in range(30)], "MISS": [f"G{i}" for i in range(400, 415)]}, strata=strata, B=200, min_size=5)
    assert "UP" in set(r["set"])
    assert r.set_index("set").loc["MISS", "n_genes"] <= 5                   # most of its genes were dropped

def test_gmt_and_replication(tmp_path):
    f = tmp_path / "x.gmt"
    f.write_text("HALLMARK_A\tdesc\t" + "\t".join(f"G{i}" for i in range(30)) + "\nHALLMARK_B\tdesc\t" + "\t".join(f"G{i}" for i in range(300, 340)) + "\n")
    sets = read_gmt(f)
    assert set(sets) == {"HALLMARK_A", "HALLMARK_B"}
    Xd, yd = synth(seed=0); Xe, ye = synth(seed=1, shift=0.7)
    cohorts = {"DEV": {"X": Xd, "y": yd, "strata": None, "variants": {"all": np.ones(len(yd), bool)}},
               "EXT": {"X": Xe, "y": ye, "strata": None, "variants": {"all": np.ones(len(ye), bool)}}}
    res = run_pathways(cohorts, sets, tmp_path / "o", tmp_path / "f", B=300)
    rep = replication_table(res, "DEV", {"all": ("all", "all")})["all"]
    assert bool(rep.loc["HALLMARK_A", "replicated"]) and not bool(rep.loc["HALLMARK_B", "replicated"])
    p = bh_fdr([0.01, 0.04, 0.03, 0.5])
    assert p[0] <= p[2] <= p[1] + 1e-12 and p.max() <= 1
