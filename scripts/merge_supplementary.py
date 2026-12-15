#!/usr/bin/env python3
"""Merge supplementary figures into three multi-panel figures (S1–S3):

Fig S1 (3 panels): S1A random null + S1B pan replication + S1C 42-epitope non-canonical recovery
Fig S2 (2 panels): S2A matched 4-predictor non-canonical gap + S2B 25,601 mono-allelic MS ligands
Fig S3 (2 panels): S3A NetMHCpan/MHCflurry rank-rank offset + S3B exploratory TCGA heatmap
"""
import csv, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica"],
    "font.size": 8,
    "font.monospace": ["Consolas", "Courier New"],  # GPB wants Arial/Helvetica; matplotlib default mono is DejaVu
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 700,  # imshow/colorbar rasters resample here -> GPB 600 dpi line art
})
BLUE, ORANGE, GREY, GREEN = "#2166AC", "#F1A340", "#999999", "#1B7837"
OUT = "06_Bioinformatics_Submission/figures"

def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight")
    fig.savefig(f"{OUT}/{name}.png", bbox_inches="tight", dpi=300)
    fig.savefig(f"{OUT}/{name}.svg", bbox_inches="tight")
    print("saved", name)

# ================= S1B: pan replication scatter (clean leak-free models) =================
def plot_s1_pan(ax):
    pan = json.load(open("06_Logs/pan_adjudication_clean.json", encoding="utf-8"))
    ALL = ["HLA-A*02:01","HLA-A*01:01","HLA-A*03:01","HLA-B*07:02","HLA-B*44:03"]
    SHORT = ["A*02:01","A*01:01","A*03:01","B*07:02","B*44:03"]
    per = [pan[a]["noncanonical_per_allele"]["sens"] for a in ALL]
    down = [pan[a]["noncanonical_pan_downsampled"]["sens"] for a in ALL]
    rebal = [pan[a]["noncanonical_pan_weighted_5seed"]["sens_mean"] for a in ALL]
    ax.plot([0.05, 1.05], [0.05, 1.05], ls="--", lw=0.8, color=GREY, zorder=1, label="y = x")
    ax.scatter(per, down, s=40, facecolors="none", edgecolors=ORANGE, linewidth=1.2, label="Downsampled pan", zorder=3)
    ax.scatter(per, rebal, s=40, facecolors=BLUE, edgecolors="none", alpha=0.85, label="Weighted pan (5-seed)", zorder=3, marker="^")
    OFFS = {"A*02:01": (-48, 0), "A*01:01": (-46, 18), "A*03:01": (-18, -22), "B*07:02": (-46, 12), "B*44:03": (12, 12)}
    for i, s in enumerate(SHORT):
        dx, dy = OFFS[s]
        ax.annotate(s, xy=(per[i], rebal[i]), xytext=(dx, dy), textcoords="offset points",
                    arrowprops=dict(arrowstyle="-", linestyle="--", color=GREY, lw=0.6),
                    fontsize=6.5, ha="left", va="center", zorder=6)
    ax.set_xlim(0.05, 1.08); ax.set_ylim(0.05, 1.08)
    ax.set_xlabel("Per-allele sensitivity (@0.95)"); ax.set_ylabel("Pan sensitivity (@0.95)")
    ax.legend(loc="lower right", fontsize=6.5, frameon=True, facecolor="white", edgecolor="none", framealpha=0.85)
    ax.set_aspect("equal", adjustable="box")

# ================= S1A: random null =================
def plot_s1_null(ax):
    rand = json.load(open("02_Data/cleaned/random_label_results.json", encoding="utf-8"))
    real = json.load(open("02_Data/cleaned/multiseed_results.json", encoding="utf-8"))
    order = ["Deep FFN","LSTM","CNN","FFN (Nielsen)","ResNet","Random Forest"]
    labels = ["Deep FFN","LSTM","CNN","FFN","ResNet","RF"]
    rk = {"CNN":"CNN","Deep FFN":"Deep FFN","FFN (Nielsen)":"FFN (Nielsen)","LSTM":"LSTM","ResNet":"ResNet","Random Forest":"Random Forest"}
    rand_acc = [rand[rk[m]]["mean"]*100 for m in order]
    rand_sd = [rand[rk[m]]["sd"]*100 for m in order]
    real_acc = [real[m]["mean"]*100 for m in order]
    real_sd = [real[m]["sd"]*100 for m in order]
    x = np.arange(len(order)); w = 0.36
    ax.bar(x-w/2, real_acc, w, yerr=real_sd, capsize=2, error_kw=dict(lw=0.5), color=BLUE, label="Real labels")
    ax.bar(x+w/2, rand_acc, w, yerr=rand_sd, capsize=2, error_kw=dict(lw=0.5), color=GREY, label="Random labels")
    ax.axhline(33.3, color="#BBBBBB", ls="--", lw=0.7, label="Chance (33.3%)")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7, rotation=45, ha="right")
    ax.set_ylabel("Test accuracy (%)"); ax.set_ylim(0, 118)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.legend(loc="upper center", bbox_to_anchor=(0.50, 1.03), ncol=3, fontsize=6.8,
              columnspacing=0.9, handlelength=1.2, handletextpad=0.4)

# ================= S1C: non-canonical recovery (unified P(SB)+P(WB) score) =================
def plot_s1_recovery(ax):
    P2 = set("LMIV"); P9 = set("VL")
    ver = {r["peptide"]: r["status"] for r in csv.DictReader(open("02_Data/cleaned/iedb_epitope_verification.csv", encoding="utf-8-sig"))}
    bench = {r["peptide"]: r for r in csv.DictReader(open("02_Data/cleaned/iedb_benchmark_results_v2.csv", encoding="utf-8-sig"))}
    pos = [r for r in bench.values() if r["true_label"]=="POS" and ver[r["peptide"]]=="A2-POS"]
    noncan = [r for r in pos if r["p2"] not in P2 or r["p9"] not in P9]
    for r in noncan:
        r["_pbind"] = float(r["prob_SB"]) + float(r["prob_WB"])
    noncan.sort(key=lambda r: r["_pbind"])
    peps = [r["peptide"] for r in noncan]; scores = [r["_pbind"] for r in noncan]
    recover = [s >= 0.5 for s in scores]
    p2p9 = [f"p2={r['p2']} p9={r['p9']}" for r in noncan]
    y = np.arange(len(peps))
    colors = [BLUE if rc else ORANGE for rc in recover]
    ax.barh(y, scores, color=colors, alpha=0.85, height=0.6)
    ax.axvline(0.5, color=GREY, ls="--", lw=0.8)
    ax.text(0.51, len(peps) - 0.3, "threshold 0.5", fontsize=7, color="#555555", va="top", ha="left")
    ax.set_yticks(y); ax.set_yticklabels([f"{p} ({m})" for p, m in zip(peps, p2p9)], fontsize=7, family="monospace")
    ax.set_xlabel("Deep FFN binder probability  (P(SB) + P(WB))"); ax.set_xlim(0, 1.05)
    ax.set_ylim(-0.6, len(peps) + 0.3)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BLUE, label="Recovered (8/9)"), Patch(color=ORANGE, label="Missed (1/9)")],
              loc="upper right", bbox_to_anchor=(1.0, 1.13), ncol=2, fontsize=7.0)

# ================= S2A: non-canonical gap (matched unified-motif intersection: 4,027 canon / 2,197 NC) =================
def plot_s2(ax):
    s2 = json.load(open("02_Data/cleaned/s2a_matched_alignment.json", encoding="utf-8"))
    predictors = ["Deep FFN", "MHCflurry 2.2.1", "BigMHC", "MUNIS"]
    short = ["Deep\nFFN", "MHCflurry\n2.2.1", "BigMHC", "MUNIS"]
    canon = [s2["predictors"][p]["canonical_sens_achieved"] for p in predictors]
    noncan = [s2["predictors"][p]["anchor_violating_sens"] for p in predictors]
    nc_err = np.array([[max(0.0, s2["predictors"][p]["anchor_violating_sens"] - s2["predictors"][p]["anchor_violating_ci95"][0]),
                        max(0.0, s2["predictors"][p]["anchor_violating_ci95"][1] - s2["predictors"][p]["anchor_violating_sens"])] for p in predictors]).T
    x = np.arange(len(predictors)); w = 0.34; g = 0.025
    ax.bar(x - w/2 - g, canon, w, facecolor=BLUE, alpha=0.38, edgecolor=BLUE, hatch="///", lw=0.7,
           label="Canonical (fixed 0.95, A)")
    ax.bar(x + w/2 + g, noncan, w, yerr=nc_err, capsize=2.2, error_kw=dict(lw=0.65, zorder=10),
           color=ORANGE, label="Non-canonical")
    ax.axhline(0.95, color="#999999", ls="--", lw=0.75)
    ax.text(3.55, 0.975, "fixed at 0.95 (aligned)", fontsize=7.2, color="#555555", ha="right", va="bottom")
    ax.set_xticks(x); ax.set_xticklabels(short, fontsize=7.4)
    ax.set_ylabel("Sensitivity (6,224 IEDB pos)", fontsize=7.8); ax.set_ylim(0, 1.14)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.tick_params(axis="y", labelsize=7.4)
    for i in range(4):
        ax.annotate(f"{noncan[i]:.2f}", (x[i] + w/2 + g + 0.03, noncan[i] + nc_err[1, i]),
                    textcoords="offset points", xytext=(0, 3), ha="center", fontsize=7.2)

# ================= S2B: 25,601 verified mono-allelic MS ligands across 5 alleles =================
def plot_ms_eluted(ax):
    rows = list(csv.DictReader(open("02_Data/cleaned/ms_eluted_monoallelic_recognition.csv", encoding="utf-8")))
    labels = [r["allele"].replace("HLA-", "") for r in rows]
    canon = [100.0 * round(float(r["rec_canon_pct"]) / 100.0 * int(r["n_canon"])) / int(r["n_canon"]) for r in rows]
    noncanon = [100.0 * round(float(r["rec_noncanon_pct"]) / 100.0 * int(r["n_noncanon"])) / int(r["n_noncanon"]) for r in rows]
    c_err = np.array([[max(0.0, float(r["rec_canon_pct"]) - float(r["canon_ci95_lo"])),
                       max(0.0, float(r["canon_ci95_hi"]) - float(r["rec_canon_pct"]))] for r in rows]).T
    nc_err = np.array([[max(0.0, float(r["rec_noncanon_pct"]) - float(r["noncanon_ci95_lo"])),
                        max(0.0, float(r["noncanon_ci95_hi"]) - float(r["rec_noncanon_pct"]))] for r in rows]).T
    ns = [int(r["n"]) for r in rows]
    n_nc = [int(r["n_noncanon"]) for r in rows]
    x = np.arange(len(labels)); w = 0.34; g = 0.025
    ax.bar(x - w/2 - g, canon, w, yerr=c_err, capsize=2.2, error_kw=dict(lw=0.65, zorder=10), color=BLUE, label="Canonical")
    ax.bar(x + w/2 + g, noncanon, w, yerr=nc_err, capsize=2.2, error_kw=dict(lw=0.65, zorder=10), color=ORANGE, label="Non-canonical")
    ax.axhline(90, color="#BBBBBB", ls="--", lw=0.75)
    ax.set_xlim(-0.55, 4.72)
    ax.text(4.06, 88.2, "90% ref", fontsize=7.2, color="#555555", ha="left", va="top")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lb}\nn={n:,}\n(nc={nc:,})" for lb, n, nc in zip(labels, ns, n_nc)], fontsize=7.2)
    ax.set_ylim(0, 114); ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.tick_params(axis="y", labelsize=7.4)
    ax.set_ylabel("Mono-allelic MS ligands\nrecognized (%)", fontsize=7.8)
    for i in range(len(labels)):
        ax.text(x[i] - w/2 - g, canon[i] + c_err[1, i] + 2.0, f"{canon[i]:.1f}", ha="center", fontsize=7.2)
        ax.text(x[i] + w/2 + g + 0.03, noncanon[i] + nc_err[1, i] + 2.0, f"{noncanon[i]:.1f}", ha="center", fontsize=7.2)

# ================= S3A: rank-rank offset =================
def plot_s4(ax):
    real = {}
    for r in csv.DictReader(open("02_Data/raw/real_peptides.csv", encoding="utf-8-sig")):
        if r["data_type"] != "train": real[r["peptide"].strip()] = float(r["pct_rank"])
    net = {}
    for r in csv.DictReader(open("02_Data/cleaned/netmhcpan_results.csv", encoding="utf-8-sig")):
        net[r["peptide"].strip()] = float(r["netmhcpan_rank"])
    peps = sorted(set(real) & set(net))
    mr = np.maximum(np.array([real[p] for p in peps]), 0.01)
    nr = np.maximum(np.array([net[p] for p in peps]), 0.01)
    bins = [0.01,0.05,0.1,0.2,0.5,1,2,5,10,20,50,100]
    xc, yc = [], []
    for i in range(len(bins)-1):
        lo, hi = bins[i], bins[i+1]
        m = (mr>=lo)&(mr<hi)
        if m.sum() < 3: continue
        xc.append(np.sqrt(lo*hi)); yc.append(np.median(nr[m]))
    xs = np.logspace(-2,2,50)
    ax.plot(xs, xs, color=GREY, ls="--", lw=0.8, label="y = x")
    ax.plot(xc, yc, "-o", color=BLUE, lw=1.4, ms=4, label="Median NetMHCpan rank")
    ax.axvline(2, color=ORANGE, ls=":", lw=1.0); ax.axhline(8, color=ORANGE, ls=":", lw=1.0)
    ax.annotate("MHCflurry 2% →\nNetMHCpan ~8%", xy=(2,8), fontsize=7.2, color="#B2182B",
                xytext=(5.5, 0.03), ha="left", arrowprops=dict(arrowstyle="->", color="#B2182B", lw=0.7))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.005,110); ax.set_ylim(0.005,110)
    ax.set_xticks([0.01,0.1,1,10,100]); ax.set_xticklabels(["0.01","0.1","1","10","100"], fontsize=7.4)
    ax.set_yticks([0.01,0.1,1,10,100]); ax.set_yticklabels(["0.01","0.1","1","10","100"], fontsize=7.4)
    ax.set_xlabel("MHCflurry percentile rank (%)", fontsize=7.8)
    ax.set_ylabel("NetMHCpan percentile rank (%)", fontsize=7.8)
    ax.legend(loc="upper left", fontsize=7.2)

# ================= S3B: ROC 6524 (verified single-allele, per-allele, MHCflurry 2.2.1) =================
def plot_s6(ax):
    from sklearn.metrics import roc_curve, auc
    rows = list(csv.DictReader(open("06_Logs/roc_6524_scores.csv", encoding="utf-8")))
    true = np.array([int(r["true"]) for r in rows])
    deep_s = np.array([float(r["deepffn_single"]) for r in rows])
    deep_p = np.array([float(r["deepffn"]) for r in rows])
    aff = np.array([float(r["mhcflurry_affinity_nM"]) for r in rows])
    fpr1, tpr1, _ = roc_curve(true, deep_s); a1 = auc(fpr1, tpr1)
    fpr2, tpr2, _ = roc_curve(true, deep_p); a2 = auc(fpr2, tpr2)
    fpr3, tpr3, _ = roc_curve(true, -aff); a3 = auc(fpr3, tpr3)
    ax.plot(fpr1, tpr1, color=BLUE, lw=1.4, label=f"Deep FFN single (AUC {a1:.3f})")
    ax.plot(fpr2, tpr2, color=GREEN, lw=1.4, ls="-.", label=f"Deep FFN per-allele (AUC {a2:.3f})")
    ax.plot(fpr3, tpr3, color=ORANGE, lw=1.4, label=f"MHCflurry 2.2.1 (AUC {a3:.3f})")
    ax.plot([0,1],[0,1], color=GREY, ls="--", lw=0.8, label="Chance (AUC = 0.5)")
    ax.set_xlabel("False positive rate", fontsize=7.8); ax.set_ylabel("True positive rate", fontsize=7.8)
    ax.set_xlim(0,1); ax.set_ylim(0,1.02)
    ax.tick_params(labelsize=7.4)
    ax.legend(loc="lower right", fontsize=7.2)

# ================= S3C: TCGA log2FC heatmap (rebuilt) =================
def plot_s7(ax):
    rows = list(csv.DictReader(open("02_Data/cleaned/tcga_immune_test_results.csv", encoding="utf-8")))
    genes = sorted(set(r["gene"] for r in rows))
    groups = sorted(set(r["mutation_group"] for r in rows))
    cancers = sorted(set(r["cancer_type"] for r in rows))
    col = [(g, c) for g in groups for c in cancers]
    present = {j for r in rows if r["log2FC"] not in ("NA", "")
               for j in [col.index((r["mutation_group"], r["cancer_type"]))]}
    col = [c for j, c in enumerate(col) if j in present]
    M = np.full((len(genes), len(col)), np.nan)
    for r in rows:
        if r["log2FC"] in ("NA", ""): continue
        i = genes.index(r["gene"]); j = col.index((r["mutation_group"], r["cancer_type"]))
        M[i, j] = float(r["log2FC"])
    _cmap = plt.cm.RdBu_r.copy()
    _cmap.set_bad("#B0B0B0")
    im = ax.imshow(M, cmap=_cmap, vmin=-0.6, vmax=0.6, aspect="auto")
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=7.4)
    ax.set_xticks(range(len(col)))
    ax.set_xticklabels([f"{c.split(' (')[0]}\n{g.split('.')[-1]}" for g, c in col],
                       fontsize=7.2, ha="center")
    ax.set_xlabel("Exploratory TCGA cohort (mutation group; all BH p = 0.985)", fontsize=7.6)
    cb = plt.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cb.set_label("log2FC (mut vs WT); grey = NA", fontsize=7.4)
    cb.ax.tick_params(labelsize=7.2)

# ================= combine =================
# Fig S1: 3 panels — independent top/bottom left margins so Panel A sits flush-left
# aligned with Panel C's long peptide labels, giving Panel A & its legend generous room
fig1 = plt.figure(figsize=(152/25.4, 144/25.4))
gs_top = fig1.add_gridspec(1, 2, left=0.11, right=0.98, top=0.92, bottom=0.55,
                           width_ratios=[1.22, 1.0], wspace=0.30)
gs_bot = fig1.add_gridspec(1, 1, left=0.30, right=0.98, top=0.42, bottom=0.09)
ax_s1 = fig1.add_subplot(gs_top[0, 0]); plot_s1_null(ax_s1)
ax_s3 = fig1.add_subplot(gs_top[0, 1]); plot_s1_pan(ax_s3)
ax_s5 = fig1.add_subplot(gs_bot[0, 0]); plot_s1_recovery(ax_s5)
fig1.text(0.015, 0.945, "A", fontweight="bold", fontsize=13, va="bottom", ha="left")
fig1.text(0.545, 0.945, "B", fontweight="bold", fontsize=13, va="bottom", ha="left")
fig1.text(0.015, 0.445, "C", fontweight="bold", fontsize=13, va="bottom", ha="left")
save(fig1, "FigureS1_benchmark_controls")

# Fig S2: Non-canonical deficit across predictors (A) and 25,601 mono-allelic MS ligands (B)
fig2, (ax2a, ax2b) = plt.subplots(
    1, 2, figsize=(172/25.4, 86/25.4),
    gridspec_kw={"width_ratios": [1.08, 1.48], "wspace": 0.34},
)
plot_s2(ax2a)
plot_ms_eluted(ax2b)
from matplotlib.patches import Patch
fig2.legend(
    handles=[
        Patch(facecolor=BLUE, alpha=0.38, edgecolor=BLUE, hatch="///", lw=0.7, label="Canonical (fixed 0.95, A)"),
        Patch(color=BLUE, label="Canonical (empirical, B)"),
        Patch(color=ORANGE, label="Non-canonical"),
    ],
    loc="upper center", bbox_to_anchor=(0.52, 1.05), ncol=3, fontsize=7.5, frameon=False,
    columnspacing=1.1, handlelength=1.4,
)
ax2a.text(-0.20, 1.05, "A", transform=ax2a.transAxes, fontweight="bold", fontsize=12, va="bottom")
ax2b.text(-0.14, 1.05, "B", transform=ax2b.transAxes, fontweight="bold", fontsize=12, va="bottom")
save(fig2, "FigureS2_noncanonical_ms_gaps")

# Fig S3: A*02:01 rank-rank calibration offset (A) and exploratory TCGA immune-gene context (B)
fig3, (ax3a, ax3b) = plt.subplots(
    1, 2, figsize=(168/25.4, 84/25.4),
    gridspec_kw={"width_ratios": [1.0, 1.18], "wspace": 0.36},
)
plot_s4(ax3a)
plot_s7(ax3b)
ax3a.text(-0.20, 1.06, "A", transform=ax3a.transAxes, fontweight="bold", fontsize=12, va="bottom")
ax3b.text(-0.18, 1.06, "B", transform=ax3b.transAxes, fontweight="bold", fontsize=12, va="bottom")
save(fig3, "FigureS3_calibration_tcga")

print("done")
