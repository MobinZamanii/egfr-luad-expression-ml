import gzip, numpy as np, pandas as pd
from src.preprocessing.gene_mapping import load_annotation, clean_mapping, collapse_to_genes
from src.preprocessing.build_dataset import build
from src.evaluation.cv import evaluate, point_metrics
from src.evaluation.run_baselines import run_baselines

def fake_annot(tmp_path):
    rows = ["ID\tGene Title\tGene Symbol\tENTREZ_GENE_ID\tChromosomal Location",
            "p1\tegfr a\tEGFR\t1956\tchr7p11.2", "p2\tegfr b\tEGFR\t1956\tchr7p11.2", "p3\tmulti\tAAA /// BBB\t5\tchr1",
            "p4\tnone\t\t\t", "p5\tother\tTP53\t7157\tchrX", "p6\tdash\t---\t\t"]
    p = tmp_path / "GPLX.annot.gz"
    with gzip.open(p, "wt") as f:
        f.write("^PLATFORM = GPLX\n!Platform_title = x\n!platform_table_begin\n" + "\n".join(rows) + "\n!platform_table_end\n")
    return p

def test_annotation_and_collapse(tmp_path):
    a = load_annotation(fake_annot(tmp_path))
    m, st = clean_mapping(a)
    assert st["multi_gene_dropped"] == 1 and st["unmapped"] == 2 and set(m["symbol"]) == {"EGFR", "TP53"}
    expr = pd.DataFrame({"s1": [5, 9, 1, 2], "s2": [6, 10, 1, 3]}, index=["p1", "p2", "p5", "p3"])
    g, chosen = collapse_to_genes(expr, m)
    assert chosen.loc["EGFR", "probe"] == "p2" and set(g.index) == {"EGFR", "TP53"}

def synth(n=120, seed=0):
    rng = np.random.default_rng(seed)
    y = rng.integers(0, 2, n)
    batch = rng.choice(["2009-10", "2009-11", "2009-12", "2010-01"], n)
    ids = [f"S{i}" for i in range(n)]
    egfr = rng.normal(0, 1, n) + 1.2 * y
    tab = pd.DataFrame({"label": y, "sex": rng.choice(["f", "m"], n), "smoking": rng.choice(["a", "b"], n),
                        "stage": rng.choice(["IA", "IB", "II"], n), "age": rng.integers(40, 80, n).astype(float),
                        "scan_batch": batch, "EGFR": egfr}, index=ids)
    return tab

def test_cv_and_baselines(tmp_path):
    tab = synth()
    X = tab[["EGFR"]].copy()
    res = run_baselines(X, tab.drop(columns=["EGFR"]), tmp_path / "f.csv", tmp_path / "b.md", n_repeats=2)
    g = res[res.model.str.startswith("single gene")].set_index("scheme")
    assert g.loc["repeated", "pooled_auc"] > 0.7 and g.loc["lobo", "pooled_auc"] > 0.7
    assert (tmp_path / "b.md").exists()
    assert not ((res.model.str.startswith("scan batch only")) & (res.scheme == "lobo")).any()

def test_metrics():
    m = point_metrics([0, 0, 1, 1], [0.1, 0.4, 0.6, 0.9])
    assert m["auc"] == 1.0 and m["sens"] == 1.0 and m["spec"] == 1.0


def test_chromosome_parsing(tmp_path):
    from src.preprocessing.gene_mapping import parse_chromosome
    assert parse_chromosome("chr7p11.2") == "7" and parse_chromosome("Chromosome X, NC_000023") == "X"
    assert parse_chromosome("---") is None
    m, _ = clean_mapping(load_annotation(fake_annot(tmp_path)))
    expr = pd.DataFrame({"s1": [5, 9, 3], "s2": [6, 10, 3]}, index=["p1", "p2", "p5"])
    _, chosen = collapse_to_genes(expr, m)
    assert chosen.loc["TP53", "chromosome_text"] == "chrX" and parse_chromosome(chosen.loc["TP53", "chromosome_text"]) == "X"


def test_plain_table_without_soft_markers(tmp_path):
    p = tmp_path / "GPLY_table.txt"
    p.write_text("ID\tGENE_SYMBOL\tGB_ACC\nr1\tEGFR\tX1\nr2\tTP53\tX2\nr3\t\tX3\n")
    a = load_annotation(p)
    m, st = clean_mapping(a)
    assert set(m["symbol"]) == {"EGFR", "TP53"} and st["unmapped"] == 1
