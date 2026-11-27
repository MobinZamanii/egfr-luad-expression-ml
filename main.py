"""EGFR-ML entry point.  Usage:
    python main.py phase1 --offline  # use data/raw file, no download
    python main.py feasibility       # check external cohorts
"""
import argparse, json
from pathlib import Path
import yaml
from src.data.download import download_series
from src.data.loader import parse_series_matrix
from src.data.metadata import extract_sample_table, derive_egfr_label, label_value_audit
from src.data.validation import audit, to_markdown
from src.data.external_feasibility import feasibility_report
from src.data.overlap import metadata_overlap, remaining_after_overlap

def phase1(cfg, offline=False):
    gse, p = cfg["primary"]["gse"], cfg["paths"]
    path = download_series(gse, p["raw"], offline=offline)
    header, expr = parse_series_matrix(path)
    meta = extract_sample_table(header)
    print("\nCandidate label columns and their raw values (VERIFY THESE):")
    print(json.dumps(label_value_audit(meta), indent=2, ensure_ascii=False))
    meta = derive_egfr_label(meta, infer_wt_from_other_drivers=cfg["primary"].get("infer_wt_from_other_drivers", False))
    Path(p["metadata"]).mkdir(parents=True, exist_ok=True)
    Path(p["processed"]).mkdir(parents=True, exist_ok=True)
    meta.to_csv(Path(p["metadata"]) / f"{gse}_metadata.csv")
    expr.to_csv(Path(p["processed"]) / f"{gse}_expression_raw.csv.gz")
    meta[["egfr_label"]].to_csv(Path(p["metadata"]) / f"{gse}_labels.csv")
    rep = audit(expr, meta, outlier_robust_z=cfg["validation"]["outlier_robust_z"],
                max_missing=cfg["validation"]["max_missing_fraction"])
    Path(p["reports"]).mkdir(exist_ok=True)
    (Path(p["reports"]) / f"{gse}_quality.json").write_text(json.dumps(rep, indent=2, default=str))
    (Path(p["reports"]) / f"{gse}_quality.md").write_text(to_markdown(rep, gse))
    print(to_markdown(rep, gse))

def feasibility(cfg, offline=False):
    p = cfg["paths"]
    txt = feasibility_report(cfg["external_candidates"], p["raw"], cfg["primary"]["platform"], offline=offline)
    Path(p["reports"]).mkdir(exist_ok=True)
    (Path(p["reports"]) / "external_feasibility.md").write_text(txt)
    print(txt)

def eda(cfg, offline=False):
    import pandas as pd
    from src.analysis.eda import run_eda
    p, gse = cfg["paths"], cfg["primary"]["gse"]
    expr = pd.read_csv(Path(p["processed"]) / f"{gse}_expression_raw.csv.gz", index_col=0)
    meta = pd.read_csv(Path(p["metadata"]) / f"{gse}_metadata.csv", index_col=0)
    e = cfg.get("eda", {})
    out = run_eda(expr, meta, Path("figures/eda"), Path("results/eda"), Path(p["reports"]) / f"{gse}_eda.md",
                  egfr_probes=e.get("egfr_probes", []), watch_samples=e.get("watch_samples", []),
                  n_top=e.get("n_top_variance_probes", 5000), offset=e.get("log2_offset", 1.0), gse=gse)
    print(Path(p["reports"]) / f"{gse}_eda.md", "written;", out)

def batch(cfg, offline=False):
    import pandas as pd
    from src.analysis.batch import run_batch
    from src.data.cel_header import scan_table
    p, gse = cfg["paths"], cfg["primary"]["gse"]
    expr = pd.read_csv(Path(p["processed"]) / f"{gse}_expression_raw.csv.gz", index_col=0)
    meta = pd.read_csv(Path(p["metadata"]) / f"{gse}_metadata.csv", index_col=0)
    cel_dir = Path(p.get("cel_dir", f"data/raw/{gse}_RAW"))
    scan = scan_table(cel_dir) if cel_dir.exists() else None
    if scan is not None:
        scan.to_csv(Path(p["metadata"]) / f"{gse}_scan_dates.csv", index=False)
        print(f"read {len(scan)} CEL headers from {cel_dir}")
    else:
        print(f"CEL folder not found: {cel_dir}")
    out = run_batch(expr, meta, scan, Path("figures/eda"), Path(p["reports"]) / f"{gse}_batch.md", gse=gse)
    print(Path(p["reports"]) / f"{gse}_batch.md", "written;", out)

def build(cfg, offline=False):
    import pandas as pd
    from src.data.download import download_platform_annotation
    from src.preprocessing.gene_mapping import load_annotation, find_annotation
    from src.preprocessing.build_dataset import build as build_tables
    p, gse, gpl = cfg["paths"], cfg["primary"]["gse"], cfg["primary"]["platform"]
    expr = pd.read_csv(Path(p["processed"]) / f"{gse}_expression_raw.csv.gz", index_col=0)
    meta = pd.read_csv(Path(p["metadata"]) / f"{gse}_metadata.csv", index_col=0)
    ann_path = find_annotation(p["raw"], gpl)
    if ann_path is None:
        if not offline:
            try:
                print(f"[{gpl}] annotation not found locally -> trying to download")
                download_platform_annotation(gpl, p["raw"])
                ann_path = find_annotation(p["raw"], gpl)
            except Exception as e:  # noqa: BLE001
                print(f"Download failed ({type(e).__name__}). Python may not reach NCBI even if your browser does.")
        if ann_path is None:
            raise SystemExit(
                f"\nPlatform annotation for {gpl} is missing. Download it with your browser and put it in {p['raw']}/ :\n"
                f"  https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/{gpl}/annot/{gpl}.annot.gz\n"
                f"(file name must start with '{gpl}', e.g. {gpl}.annot.gz). Then run: python main.py build")
    print("using annotation file:", ann_path)
    annot = load_annotation(ann_path)
    scan_csv = Path(p["metadata"]) / f"{gse}_scan_dates.csv"
    scan = pd.read_csv(scan_csv, parse_dates=["scan_datetime"]) if scan_csv.exists() else None
    X, tab, chosen, info = build_tables(expr, meta, annot, scan)
    X.to_csv(Path(p["processed"]) / f"{gse}_gene_log2.csv.gz")
    tab.to_csv(Path(p["metadata"]) / f"{gse}_model_table.csv")
    chosen.to_csv(Path(p["metadata"]) / f"{gse}_gene_probe_choice.csv")
    Path(p["reports"]).mkdir(exist_ok=True)
    (Path(p["reports"]) / f"{gse}_build.md").write_text("# Dataset build\n\n" + "\n".join(f"- {k}: {v}" for k, v in info.items()) + "\n")
    print(info)

def baselines(cfg, offline=False):
    import pandas as pd
    from src.evaluation.run_baselines import run_baselines
    p, gse = cfg["paths"], cfg["primary"]["gse"]
    X = pd.read_csv(Path(p["processed"]) / f"{gse}_gene_log2.csv.gz", index_col=0)
    tab = pd.read_csv(Path(p["metadata"]) / f"{gse}_model_table.csv", index_col=0)
    res = run_baselines(X, tab, Path("results") / "baselines_folds.csv", Path(p["reports"]) / "baselines.md")
    print(res[["model", "scheme", "fold_auc_mean", "pooled_auc", "pooled_auc_ci"]].round(3).to_string(index=False))

def models(cfg, offline=False, model_names=("enet",), repeats=3, quick=False, exclude_groups=(),
           min_expr_quantile=0.0, exclude_sex_genes=False, tag="", gene_subset=None):
    import pandas as pd
    from src.evaluation.run_models import run_models
    p, gse = cfg["paths"], cfg["primary"]["gse"]
    X = pd.read_csv(Path(p["processed"]) / f"{gse}_gene_log2.csv.gz", index_col=0)
    tab = pd.read_csv(Path(p["metadata"]) / f"{gse}_model_table.csv", index_col=0)
    if gene_subset:
        keep = set(pd.read_csv(gene_subset)["gene"]) | {"EGFR"}
        X = X[[g for g in X.columns if g in keep]]
        print(f"restricted to {X.shape[1]} genes from {gene_subset}")
    drop_genes = []
    if exclude_sex_genes:
        ch = pd.read_csv(Path(p["metadata"]) / f"{gse}_gene_probe_choice.csv", index_col=0)
        if "chromosome" not in ch.columns or ch["chromosome"].notna().sum() == 0:
            raise SystemExit("No chromosome information: run `python main.py build` again (needs the GPL570 annotation "
                             "to contain a chromosome column). If it still fails, send me the annotation column names.")
        drop_genes = ch.index[ch["chromosome"].isin(["X", "Y"])].tolist()
        print(f"excluding {len(drop_genes)} X/Y-linked genes")
    suffix = f"_{tag}" if tag else ""
    res = run_models(X, tab, list(model_names), Path(f"results/models{suffix}"), Path(p["reports"]) / f"models_cv{suffix}.md",
                     n_repeats=repeats, n_prefilter=cfg.get("models", {}).get("n_prefilter", 3000), quick=quick,
                     exclude_groups=exclude_groups, min_expr_quantile=min_expr_quantile, exclude_genes=drop_genes, tag=tag)
    print(res[["model", "scheme", "fold_auc_mean", "pooled_auc", "delta_vs_baseline", "mean_genes"]].round(3).to_string(index=False))

def sensitivity(cfg, offline=False, model_name="enet", repeats=3, tag=""):
    import pandas as pd
    from src.evaluation.sensitivity import run_sensitivity
    p, gse = cfg["paths"], cfg["primary"]["gse"]
    suffix = f"_{tag}" if tag else ""
    X = pd.read_csv(Path(p["processed"]) / f"{gse}_gene_log2.csv.gz", index_col=0)
    tab = pd.read_csv(Path(p["metadata"]) / f"{gse}_model_table.csv", index_col=0)
    out = Path(p["reports"]) / f"sensitivity{suffix}.md"
    run_sensitivity(X, tab, Path(f"results/models{suffix}"), out, model=model_name, repeats=repeats)
    print(out, "written")

def build_external(cfg, offline=False):
    import pandas as pd
    from src.preprocessing.build_external import build_external as build_one
    from src.preprocessing.gene_mapping import find_annotation, load_annotation
    p, gse0, gpl0 = cfg["paths"], cfg["primary"]["gse"], cfg["primary"]["platform"]
    ann570 = find_annotation(p["raw"], gpl0)
    a570 = load_annotation(ann570) if ann570 else None
    dev_genes = set(pd.read_csv(Path(p["processed"]) / f"{gse0}_gene_log2.csv.gz", index_col=0, nrows=0).columns)
    lines, gene_sets = ["# External cohort build (QC only: no model, no performance)", ""], {}
    for gse in cfg.get("external_validation", ["GSE13213", "GSE72094"]):
        st = cfg["cohort_settings"][gse]
        try:
            X, tab, chosen, info = build_one(gse, st, p["raw"], a570)
        except Exception as e:  # noqa: BLE001
            lines += [f"## {gse}", f"- FAILED: {type(e).__name__}: {e}", ""]
            print(f"[{gse}] FAILED: {e}")
            continue
        X.to_csv(Path(p["processed"]) / f"{gse}_gene_log2.csv.gz")
        tab.to_csv(Path(p["metadata"]) / f"{gse}_ext_table.csv")
        chosen.to_csv(Path(p["metadata"]) / f"{gse}_gene_probe_choice.csv")
        g = set(X.columns)
        gene_sets[gse] = g
        info["genes_shared_with_dev"] = len(g & dev_genes)
        info["frac_dev_genes_present"] = round(len(g & dev_genes) / max(len(dev_genes), 1), 3)
        lines += [f"## {gse}"] + [f"- {k}: {v}" for k, v in info.items()] + [""]
        print(f"[{gse}] samples={info['n_samples_used']} genes={info['n_genes']} shared_with_dev={info['genes_shared_with_dev']}")
    if gene_sets:
        inter = sorted(dev_genes.intersection(*gene_sets.values()))
        pd.Series(inter, name="gene").to_csv(Path(p["metadata"]) / "gene_intersection.csv", index=False)
        lines += ["## Gene intersection (development cohort and all external cohorts that built)",
                  f"- {len(inter)} genes -> data/metadata/gene_intersection.csv", ""]
        print("gene intersection:", len(inter))
    Path(p["reports"]).mkdir(exist_ok=True)
    (Path(p["reports"]) / "external_build.md").write_text("\n".join(lines) + "\n")

def freeze(cfg, offline=False, quick=False):
    import pandas as pd
    from src.models.frozen import freeze_models
    p, gse = cfg["paths"], cfg["primary"]["gse"]
    inter = Path(p["metadata"]) / "gene_intersection.csv"
    if not inter.exists():
        raise SystemExit("gene_intersection.csv missing: run `python main.py build_external` first (needs annotation files).")
    universe = pd.read_csv(inter)["gene"].tolist()
    X = pd.read_csv(Path(p["processed"]) / f"{gse}_gene_log2.csv.gz", index_col=0)
    tab = pd.read_csv(Path(p["metadata"]) / f"{gse}_model_table.csv", index_col=0)
    man = freeze_models(X, tab.loc[X.index, "label"].values, universe, Path("results/frozen"),
                        n_prefilter=cfg.get("models", {}).get("n_prefilter", 3000), quick=quick,
                        protocol_path=Path(p["reports"]) / "PROTOCOL.md")
    print(f"frozen {len(man['models'])} models on {man['n_dev']} samples, universe {man['n_universe']} genes")
    for n, m in man["models"].items():
        print(f"  {n:28s} nonzero={m['n_nonzero']:5d} sha256={m['sha256'][:12]}")

def validate_external(cfg, offline=False):
    import pandas as pd
    from src.models.frozen import load_frozen
    from src.evaluation.external import evaluate_cohort
    p = cfg["paths"]
    manifest, models = load_frozen(Path("results/frozen"))
    print("frozen manifest verified:", manifest["created"], f"({len(models)} models)")
    L = ["# External validation of frozen models", "",
         f"- manifest created: {manifest['created']}; development n = {manifest['n_dev']}; shared genes = {manifest['n_universe']}",
         "- harmonisation: 'zscore' = per-gene z-score within the external cohort (PRIMARY); 'rank' = within-sample rank, then z-score (sensitivity)",
         "- models trained on the development cohort only; no external information used for any choice", ""]
    for gse in cfg.get("external_validation", []):
        fx, ft = Path(p["processed"]) / f"{gse}_gene_log2.csv.gz", Path(p["metadata"]) / f"{gse}_ext_table.csv"
        if not (fx.exists() and ft.exists()):
            L += [f"## {gse}", "- not built (run build_external)", ""]
            continue
        X, tab = pd.read_csv(fx, index_col=0), pd.read_csv(ft, index_col=0)
        nan_frac = float(X.isna().mean().mean())
        print(f"[{gse}] QC: {X.shape[0]} samples x {X.shape[1]} genes; missing entries = {nan_frac:.4%}; "
              f"genes with any missing = {int((X.isna().sum(axis=0) > 0).sum())}")
        res, kr = evaluate_cohort(gse, X, tab, manifest, models, Path("results/external"), Path("figures/external"))
        cols = ["model", "auc", "auc_ci", "pr_auc", "pr_auc_ci", "mcc@0.5", "sens@0.5", "spec@0.5", "brier", "cal_slope",
                "cal_intercept", "mean_pred", "observed", "delta_auc_vs_egfr", "imputed_frac"]
        L += [f"## {gse} (n = {len(tab)}, mutant = {int(tab['label'].sum())}, prevalence = {tab['label'].mean():.3f})", "",
              res[cols].round(3).to_markdown(index=False), "",
              "PR-AUC must be read against the prevalence. cal_slope < 1 = over-confident; cal_intercept shows the prevalence shift. "
              f"imputed_frac = share of model-gene entries that were missing and median-imputed (>0.10: interpret with caution). "
              f"Raw missing entries in this cohort's gene matrix: {nan_frac:.4%}.", ""]
        if kr is not None and len(kr):
            L += ["### Stratified by KRAS (EGFR-mutant vs each kind of wild-type)", "", kr.round(3).to_markdown(index=False), ""]
    Path(p["reports"]).mkdir(exist_ok=True)
    (Path(p["reports"]) / "external_validation.md").write_text("\n".join(L) + "\n")
    print("reports/external_validation.md written")

def overlap(cfg, offline=False):
    p = cfg["paths"]
    ids = cfg["external_candidates"]
    metas = {}
    for g in ids:
        header, _ = parse_series_matrix(download_series(g, p["raw"], offline=offline), metadata_only=True)
        metas[g] = extract_sample_table(header)
    Path(p["reports"]).mkdir(exist_ok=True)
    lines = ["# Metadata overlap between external cohorts", ""]
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            pairs, summ = metadata_overlap(metas[ids[i]], metas[ids[j]])
            lines.append(f"- {ids[i]} vs {ids[j]}: {summ}")
            if len(pairs):
                pairs.to_csv(Path(p["reports"]) / f"overlap_{ids[i]}_{ids[j]}.csv", index=False)
                st = cfg.get("cohort_settings", {}).get(ids[j], {})
                rem = remaining_after_overlap(metas[ids[j]], pairs["sample_id_b"], st)
                lines.append(f"  - {ids[j]} after removing samples shared with {ids[i]}: {rem}")
    txt = "\n".join(lines) + "\n"
    (Path(p["reports"]) / "external_overlap.md").write_text(txt)
    print(txt)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=["phase1", "feasibility", "overlap", "eda", "batch", "build", "baselines", "models", "sensitivity", "build_external", "freeze", "validate_external"])
    ap.add_argument("--config", default="configs/phase1.yaml")
    ap.add_argument("--offline", action="store_true",
                    help="never download; use files already in data/raw/")
    ap.add_argument("--models", default="enet", help="comma list from: enet,l2,svm,rf,gb")
    ap.add_argument("--repeats", type=int, default=3, help="outer CV repeats for 'models'")
    ap.add_argument("--quick", action="store_true", help="smaller hyper-parameter grids")
    ap.add_argument("--exclude-groups", default="", help="driver groups to drop, e.g. KRAS,ALK")
    ap.add_argument("--min-expr-quantile", type=float, default=0.0, help="drop genes below this mean-expression quantile before the variance filter")
    ap.add_argument("--exclude-sex-genes", action="store_true", help="drop X/Y-linked genes (needs `build` with chromosome info)")
    ap.add_argument("--gene-subset", default=None, help="CSV with a column `gene` to restrict the feature space (e.g. data/metadata/gene_intersection.csv)")
    ap.add_argument("--tag", default="", help="suffix for output files of a sensitivity variant")
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.config))
    cmds = {"phase1": phase1, "feasibility": feasibility, "overlap": overlap, "eda": eda,
            "batch": batch, "build": build, "baselines": baselines, "build_external": build_external,
            "validate_external": validate_external}
    if a.command == "freeze":
        freeze(cfg, quick=a.quick)
    elif a.command == "sensitivity":
        sensitivity(cfg, model_name=a.models.split(",")[0].strip(), repeats=a.repeats, tag=a.tag)
    elif a.command == "models":
        models(cfg, offline=a.offline, model_names=[m.strip() for m in a.models.split(",") if m.strip()],
               repeats=a.repeats, quick=a.quick, tag=a.tag, min_expr_quantile=a.min_expr_quantile,
               exclude_groups=[g.strip() for g in a.exclude_groups.split(",") if g.strip()],
               exclude_sex_genes=a.exclude_sex_genes, gene_subset=a.gene_subset)
    else:
        cmds[a.command](cfg, offline=a.offline)
