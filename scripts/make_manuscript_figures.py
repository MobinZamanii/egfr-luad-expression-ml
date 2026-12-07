"""Manuscript figures. Figures 1, 2, 3 and 5 are drawn from the numbers reported in the project reports
(baselines/models_cv/external_validation/sensitivity .md). Figures 4, 6, 7 and S1-S4 are composites of the PNG files produced by the pipeline.
Usage: python scripts/make_manuscript_figures.py --img-dir figures --out manuscript_figures
(the img-dir must contain calibration_*.png, coef_*.png, group_contrib_*.png, pathways_*.png, pca_overview.png, ... in any subfolder)"""
import argparse, glob, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import matplotlib.image as mpimg

ap = argparse.ArgumentParser()
ap.add_argument("--img-dir", default="figures")
ap.add_argument("--out", default="manuscript_figures")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
DPI = 300
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

def find(name):
    hits = glob.glob(os.path.join(a.img_dir, "**", name), recursive=True)
    if not hits:
        raise FileNotFoundError(f"{name} not found under {a.img_dir}")
    return sorted(hits)[0]

def save(fig, name):
    fig.savefig(os.path.join(a.out, name + ".png"), dpi=DPI, bbox_inches="tight")
    fig.savefig(os.path.join(a.out, name + ".pdf"), bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)

def dot_panel(ax, rows, xlim, ref=None, title=None, colors=None):
    ys = list(range(len(rows)))[::-1]
    for y, (lab, v, lo, hi) in zip(ys, rows):
        c = (colors or {}).get(lab, "tab:blue")
        ax.plot([lo, hi], [y, y], color=c, lw=1.6)
        ax.plot([v], [y], "o", color=c, ms=5)
    ax.set_yticks(ys); ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlim(*xlim)
    if ref is not None:
        ax.axvline(ref, color="gray", ls=":", lw=1)
    if title:
        ax.set_title(title, fontsize=9)

# ---------------- Figure 1: design
fig, ax = plt.subplots(figsize=(11, 5.6)); ax.axis("off"); ax.set_xlim(0, 11); ax.set_ylim(0, 5.6)
def box(x, y, w, h, text, fc="#e8f0fe", ec="#3b5bdb", fs=7.5):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04", fc=fc, ec=ec, lw=1.2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, wrap=True)
def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", lw=1.2, color="#444"))
box(0.1, 4.2, 2.3, 1.1, "Development cohort\nGSE31210 (GPL570)\n226 tumours\n127 EGFR-mutant / 99 wild-type")
box(0.1, 2.7, 2.3, 1.1, "Label-free processing\nlog2, probe-to-gene map,\nQC, scan batches (CEL dates)")
box(3.0, 3.1, 2.6, 2.2, "Nested CV: all steps inside\ntraining folds (filter, scaling,\ntuning); repeated 5-fold and\nleave-one-batch-out\nBaselines: EGFR alone, clinical,\nbatch-only control")
box(6.2, 3.7, 2.2, 1.6, "Pre-specified rule:\nCI of AUC gain over\nEGFR excludes 0 under\nBOTH CV schemes", fc="#fff3bf", ec="#e67700")
box(6.2, 1.9, 2.2, 1.4, "FREEZE (commit 4e9a179)\n4 penalised models\n+ EGFR baseline, SHA-256", fc="#ffe3e3", ec="#c92a2a")
box(0.1, 0.2, 2.3, 1.1, "External cohort 1\nGSE13213 (Agilent)\n117: 45 mut / 72 wt", fc="#e6fcf5", ec="#099268")
box(0.1, 1.45, 2.3, 1.0, "External cohort 2\nGSE72094 (custom Affymetrix)\n442: 47 mut / 395 wt", fc="#e6fcf5", ec="#099268")
box(3.0, 0.5, 2.6, 1.6, "Label-free harmonisation\nz-score within cohort (primary)\nwithin-sample rank (sensitivity)\nshared genes: 16,072", fc="#e6fcf5", ec="#099268")
box(6.2, 0.2, 2.2, 1.4, "One-shot evaluation\nAUC, PR-AUC, calibration,\nKRAS strata", fc="#e6fcf5", ec="#099268")
box(8.8, 0.9, 2.1, 3.6, "Exploratory, after\nvalidation (post hoc)\n\nGene replication\nHallmark pathways\nProliferation check", fc="#f3f0ff", ec="#7048e8")
arrow(1.25, 4.2, 1.25, 3.8); arrow(2.4, 3.3, 3.0, 3.8); arrow(5.6, 4.2, 6.2, 4.4); arrow(7.3, 3.7, 7.3, 3.3)
arrow(2.4, 0.8, 3.0, 1.1); arrow(2.4, 1.95, 3.0, 1.6); arrow(5.6, 1.3, 6.2, 1.0); arrow(7.3, 1.9, 7.3, 1.6)
arrow(8.4, 0.9, 8.8, 1.8)
ax.text(5.5, 5.5, "Protocol written and version-controlled before external testing", ha="center", fontsize=9, style="italic")
save(fig, "Fig1_study_design")

# ---------------- Figure 2: development performance
dev = {
 "Repeated stratified CV": [("EGFR expression alone", .775, .708, .832), ("Clinical variables", .597, .521, .667), ("Clinical + EGFR", .787, .725, .841),
   ("Scan batch only (control)", .454, .373, .528), ("Elastic net (primary)", .857, .801, .905), ("L2 logistic", .862, .805, .910),
   ("Linear SVM", .871, .818, .916), ("Random forest", .845, .783, .896), ("Gradient boosting", .859, .804, .907)],
 "Leave-one-batch-out": [("EGFR expression alone", .775, .709, .834), ("Clinical variables", .632, .554, .695), ("Clinical + EGFR", .789, .727, .842),
   ("Elastic net (primary)", .843, .784, .892), ("L2 logistic", .859, .806, .905), ("Linear SVM", .860, .809, .907),
   ("Random forest", .851, .793, .900), ("Gradient boosting", .856, .802, .902)]}
col = {"EGFR expression alone": "tab:gray", "Clinical variables": "tab:orange", "Clinical + EGFR": "tab:orange", "Scan batch only (control)": "black"}
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharex=True)
for ax, (t, rows) in zip(axs, dev.items()):
    dot_panel(ax, rows, (0.35, 0.95), ref=0.775, title=t, colors=col); ax.set_xlabel("Pooled out-of-fold AUC (95% CI)")
fig.suptitle("Development cohort GSE31210: dotted line = EGFR expression alone", fontsize=9)
fig.tight_layout(); save(fig, "Fig2_development_performance")

# ---------------- Figure 3: external validation
ext = {
 "GSE13213 (n=117; 45 mutant)": {"z-score": [("EGFR alone", .683, .589, .775), ("Elastic net, primary", .821, .737, .895), ("Elastic net, expr. floor", .828, .746, .898), ("L2, primary", .849, .773, .916), ("L2, expr. floor", .817, .731, .890)],
                                  "rank": [("EGFR alone", .686, .592, .780), ("Elastic net, primary", .743, .645, .832), ("Elastic net, expr. floor", .839, .755, .907), ("L2, primary", .825, .740, .898), ("L2, expr. floor", .825, .735, .898)]},
 "GSE72094 (n=442; 47 mutant)": {"z-score": [("EGFR alone", .772, .708, .834), ("Elastic net, primary", .868, .815, .916), ("Elastic net, expr. floor", .903, .866, .938), ("L2, primary", .895, .848, .937), ("L2, expr. floor", .911, .871, .948)],
                                  "rank": [("EGFR alone", .767, .701, .830), ("Elastic net, primary", .839, .787, .888), ("Elastic net, expr. floor", .909, .872, .942), ("L2, primary", .904, .863, .941), ("L2, expr. floor", .918, .883, .950)]}}
fig, axs = plt.subplots(2, 2, figsize=(10, 6.4), sharex=True)
for i, (cn, d) in enumerate(ext.items()):
    for j, (h, rows) in enumerate(d.items()):
        dot_panel(axs[i, j], rows, (0.5, 1.0), ref=rows[0][1], title=f"{cn}: {h} harmonisation" + (" (primary)" if h == "z-score" else " (sensitivity)"), colors={"EGFR alone": "tab:gray"})
        if i == 1: axs[i, j].set_xlabel("AUC (95% CI)")
fig.suptitle("External validation of frozen models (dotted line = EGFR expression alone)", fontsize=9)
fig.tight_layout(); save(fig, "Fig3_external_validation")

# ---------------- Figure 5: sources of the gain
fig, axs = plt.subplots(1, 2, figsize=(10, 4), gridspec_kw={"width_ratios": [3, 4]})
dv = [("vs ALK-positive\n(n=11)", .948, .628), ("vs KRAS-mutant\n(n=20)", .925, .846), ("vs triple-negative\n(n=68)", .823, .778)]
ex = [("GSE13213\nvs KRAS-mut (n=15)", .933, .685), ("GSE13213\nvs KRAS-wt (n=57)", .792, .682), ("GSE72094\nvs KRAS-mut (n=154)", .920, .773), ("GSE72094\nvs KRAS-wt (n=241)", .835, .772)]
for ax, data, t in ((axs[0], dv, "Development (out-of-fold)"), (axs[1], ex, "External (frozen, z-score)")):
    x = range(len(data)); w = 0.38
    ax.bar([i - w / 2 for i in x], [d[1] for d in data], w, label="Elastic net (primary)", color="tab:blue")
    ax.bar([i + w / 2 for i in x], [d[2] for d in data], w, label="EGFR expression alone", color="tab:gray")
    ax.set_xticks(list(x)); ax.set_xticklabels([d[0] for d in data], fontsize=7); ax.set_ylim(0.5, 1.0); ax.set_ylabel("AUC, EGFR-mutant vs group"); ax.set_title(t, fontsize=9)
    ax.axhline(0.5, color="k", lw=0.5)
axs[0].legend(fontsize=7, loc="lower left")
fig.tight_layout(); save(fig, "Fig5_sources_of_gain")

# ---------------- composites of pipeline images
def composite(name, layout, figsize, ratios=None, labels=True):
    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(len(layout), max(len(r) for r in layout), height_ratios=ratios)
    k = 0
    for i, row in enumerate(layout):
        for j, f in enumerate(row):
            if f is None:
                continue
            span = 2 if (len(row) == 1 and max(len(r) for r in layout) == 2) else 1
            ax = fig.add_subplot(gs[i, j:j + span]); ax.imshow(mpimg.imread(find(f))); ax.axis("off")
            if labels:
                ax.text(0.0, 1.0, "ABCDEFGH"[k], transform=ax.transAxes, fontsize=14, fontweight="bold", va="bottom")
            k += 1
    fig.tight_layout(); save(fig, name)

composite("Fig4_calibration", [["calibration_GSE13213.png", "calibration_GSE72094.png"]], (9, 4.3))
composite("Fig6_interpretation", [["coef_enet_primary_zscore.png", "coef_enet_exprfilt_zscore.png"],
                                   ["group_contrib_enet_primary_zscore.png", "group_contrib_enet_exprfilt_zscore.png"]], (11, 12), ratios=[2.6, 1])
composite("Fig7_pathways", [["pathways_all.png", "pathways_stage_all.png"]], (9, 8.6))
composite("FigS1_pca_overview", [["pca_overview.png"]], (11, 6.2), labels=False)
composite("FigS2_batch_order", [["order_batch_proxy.png"]], (10, 3.8), labels=False)
composite("FigS3_pc_associations", [["pc_associations.png"]], (8, 3.2), labels=False)
composite("FigS4_distribution_and_sanity", [["expression_distribution.png"], ["tissue_sanity_pca.png"]], (9, 8), ratios=[1, 1.4], labels=True)
