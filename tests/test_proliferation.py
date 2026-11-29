import numpy as np, pandas as pd
from src.evaluation.proliferation import proliferation_genes, proliferation_score, check_one, write_report

def test_proliferation_check_distinguishes_pure_proliferation_from_independent_signal(tmp_path):
    rng = np.random.default_rng(0)
    n = 300
    y = rng.integers(0, 2, n)
    prolif = rng.normal(0, 1, n) - 0.8 * y                         # mutants less proliferative
    X = pd.DataFrame({f"P{i}": prolif + rng.normal(0, 0.5, n) for i in range(20)})
    genes = proliferation_genes({"HALLMARK_E2F_TARGETS": list(X.columns[:10]), "HALLMARK_G2M_CHECKPOINT": list(X.columns[10:])})
    pr = proliferation_score(X, genes)
    pure = -pr.values                                                # model = proliferation only
    indep = -pr.values + 2.0 * y + rng.normal(0, 0.5, n)             # model also carries an independent signal
    r1, t1 = check_one("pure", y, pure, pr.values)
    r2, t2 = check_one("independent", y, indep, pr.values)
    assert r1["AUC_model_stratified(mean of tertiles)"] < 0.65 < 0.9 < r2["AUC_model_stratified(mean of tertiles)"]
    assert r1["AUC_proliferation_score(mutant>wt)"] < 0.5 and len(t1) == 3
    write_report([r1, r2], [t1, t2], tmp_path / "r.md")
    assert (tmp_path / "r.md").exists()
