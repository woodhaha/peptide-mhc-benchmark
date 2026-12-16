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
    "savefig.dpi": 800,  # imshow/colorbar rasters resample here -> GPB 600 dpi line art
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
              loc="upper right", bbox_to_anchor=(1.0, 1.13), ncol=2, fontsize=7.4)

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
    ax.text(3.55, 0.975, "fixed at 0.95 (aligned)", fontsize=7.4, color="#555555", ha="right", va="bottom")
    ax.set_xticks(x); ax.set_xticklabels(short, fontsize=7.4)
    ax.set_ylabel("Sensitivity (6,224 IEDB pos)", fontsize=7.8); ax.set_ylim(0, 1.14)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.tick_params(axis="y", labelsize=7.4)
    for i in range(4):
        ax.annotate(f"{noncan[i]:.2f}", (x[i] + w/2 + g + 0.03, noncan[i] + nc_err[1, i]),
                    textcoords="offset points", xytext=(0, 3), ha="center", fontsize=7.4)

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
    ax.text(4.06, 88.2, "90% ref", fontsize=7.4, color="#555555", ha="left", va="top")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{lb}\nn={n:,}\n(nc={nc:,})" for lb, n, nc in zip(labels, ns, n_nc)], fontsize=7.4)
    ax.set_ylim(0, 114); ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.tick_params(axis="y", labelsize=7.4)
    ax.set_ylabel("Mono-allelic MS ligands\nrecognized (%)", fontsize=7.8)
    for i in range(len(labels)):
        ax.text(x[i] - w/2 - g, canon[i] + c_err[1, i] + 2.0, f"{canon[i]:.1f}", ha="center", fontsize=7.4)
        ax.text(x[i] + w/2 + g + 0.03, noncanon[i] + nc_err[1, i] + 2.0, f"{noncanon[i]:.1f}", ha="center", fontsize=7.4)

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
    ax.annotate("MHCflurry 2% →\nNetMHCpan ~8%", xy=(2,8), fontsize=7.4, color="#B2182B",
                xytext=(5.5, 0.03), ha="left", arrowprops=dict(arrowstyle="->", color="#B2182B", lw=0.7))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.005,110); ax.set_ylim(0.005,110)
    ax.set_xticks([0.01,0.1,1,10,100]); ax.set_xticklabels(["0.01","0.1","1","10","100"], fontsize=7.4)
    ax.set_yticks([0.01,0.1,1,10,100]); ax.set_yticklabels(["0.01","0.1","1","10","100"], fontsize=7.4)
    ax.set_xlabel("MHCflurry percentile rank (%)", fontsize=7.8)
    ax.set_ylabel("NetMHCpan percentile rank (%)", fontsize=7.8)
    ax.legend(loc="upper left", fontsize=7.4)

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
    ax.legend(loc="upper center", ncol=2, fontsize=7.2, frameon=False)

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

# ================= S2C: 6-predictor x 5-allele non-canonical MS heatmap (25,601 ligands) =================
def plot_s2c_heatmap(ax):
    rows_ffn = {r["allele"]: float(r["rec_noncanon_pct"]) for r in csv.DictReader(open("02_Data/cleaned/ms_eluted_monoallelic_recognition.csv", encoding="utf-8"))}
    nmp = json.load(open("02_Data/cleaned/ms_monoallelic_netmhcpan41_42.json", encoding="utf-8"))["alleles"]
    mf221 = json.load(open("02_Data/cleaned/ms_monoallelic_mhcflurry_221.json", encoding="utf-8"))["alleles"]
    mf2537 = json.load(open("02_Data/cleaned/ms_monoallelic_mhcflurry_2537.json", encoding="utf-8"))["alleles"]
    bigmhc = json.load(open("02_Data/cleaned/ms_monoallelic_bigmhc.json", encoding="utf-8"))["alleles"]
    munis = json.load(open("02_Data/cleaned/ms_monoallelic_munis.json", encoding="utf-8"))["alleles"]

    alleles = ["HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]
    short_a = ["A*02:01\n(2,421)", "A*01:01\n(719)", "A*03:01\n(324)", "B*07:02\n(2,641)", "B*44:03\n(18)"]
    row_labels = [
        "Deep FFN (\u22650.5)",
        "NMP 4.2f BA (<2%)",
        "NMP 4.2f EL (<2%)",
        "MF 2.2.1 (<2%)",
        "MF 2.5.37 (<2%)",
        "BigMHC_EL (\u22650.5)",
        "BigMHC_EL (@C95)",
        "MUNIS (\u22650.5)",
        "MUNIS (@C95)",
    ]
    mat = np.array([
        [rows_ffn[a] for a in alleles],
        [nmp[a]["4.2f"]["ba_lt2_pct"] for a in alleles],
        [nmp[a]["4.2f"]["el_lt2_pct"] for a in alleles],
        [mf221[a]["aff_pct_lt2_noncanon"] for a in alleles],
        [mf2537[a]["aff_pct_lt2_noncanon"] for a in alleles],
        [bigmhc[a]["nc_ge05_pct"] for a in alleles],
        [bigmhc[a]["nc_at_canon95_pct"] for a in alleles],
        [munis[a]["nc_ge05_pct"] for a in alleles],
        [munis[a]["nc_at_canon95_pct"] for a in alleles],
    ], dtype=float)

    im = ax.imshow(mat, cmap="YlGnBu", vmin=0, vmax=100, aspect="auto")
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=7.4)
    ax.set_xticks(range(len(short_a)))
    ax.set_xticklabels(short_a, fontsize=7.4)
    ax.set_xlabel("Non-canonical mono-allelic MS ligands (n)", fontsize=7.4)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            txt_col = "white" if v >= 58 else "#1A1A1A"
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7.4, color=txt_col)
    # Thin horizontal dividers grouping predictor families
    for ydiv in (0.5, 2.5, 4.5, 6.5):
        ax.axhline(ydiv, color="white", lw=1.0)
    return im


# ================= S2D: Endogenous cell-line contaminant positive-call rate (%) =================
def plot_s2d_contaminants(ax):
    aud = json.load(open("02_Data/cleaned/ms_monoallelic_contaminant_audit.json", encoding="utf-8"))["alleles"]
    bigmhc = json.load(open("02_Data/cleaned/ms_monoallelic_bigmhc.json", encoding="utf-8"))["alleles"]
    munis = json.load(open("02_Data/cleaned/ms_monoallelic_munis.json", encoding="utf-8"))["alleles"]

    a2_c = aud["HLA-A*02:01"]["contaminant_subset"]
    b7_c = aud["HLA-B*07:02"]["contaminant_subset"]
    bm_a2 = bigmhc["HLA-A*02:01"]["contaminant_P2_P"]
    bm_b7 = bigmhc["HLA-B*07:02"]["contaminant_P2_FY"]
    mu_a2 = munis["HLA-A*02:01"]["contaminant_P2_P"]
    mu_b7 = munis["HLA-B*07:02"]["contaminant_P2_FY"]

    methods = [
        "Deep FFN\n(\u22650.5)",
        "NMP 4.2f\nEL (<2%)",
        "NMP 4.1b\nEL (<2%)",
        "BigMHC_EL\n(\u22650.5)",
        "MUNIS\n(@C95)",
        "MUNIS\n(\u22650.5)",
    ]
    p2p = [a2_c["deepffn_pct"], a2_c["nmp42_el_pct"], a2_c["nmp41_el_pct"], bm_a2["ge05_pct"], mu_a2["at_canon95_pct"], mu_a2["ge05_pct"]]
    fy = [b7_c["deepffn_pct"], b7_c["nmp42_el_pct"], b7_c["nmp41_el_pct"], bm_b7["ge05_pct"], mu_b7["at_canon95_pct"], mu_b7["ge05_pct"]]

    y = np.arange(len(methods))
    h = 0.36
    c_p2p, c_fy = "#5E3C99", "#D95F02"
    ax.barh(y + h/2, p2p, h, color=c_p2p, alpha=0.88, label="A*02:01 P2=P (n=651)")
    ax.barh(y - h/2, fy, h, color=c_fy, alpha=0.88, label="B*07:02 C1R P2 in {F,Y} (n=864)")
    for i in range(len(methods)):
        ax.text(p2p[i] + 1.5, y[i] + h/2, f"{p2p[i]+1e-9:.1f}%", va="center", ha="left", fontsize=7.4, color="#222222")
        ax.text(fy[i] + 1.5, y[i] - h/2, f"{fy[i]+1e-9:.1f}%", va="center", ha="left", fontsize=7.4, color="#222222")
    ax.set_yticks(y)
    ax.set_yticklabels(methods, fontsize=7.4)
    ax.set_xlim(0, 118)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.tick_params(axis="x", labelsize=7.4)
    ax.set_xlabel("Endogenous background called positive (%)", fontsize=7.3)


# Fig S2: 2x2 non-canonical deficit across predictors (A), 25,601 mono-allelic MS (B),
# full 6-predictor x 5-allele symmetric heatmap (C), and endogenous cell-line contaminant audit (D)
fig2 = plt.figure(figsize=(172/25.4, 160/25.4))
gs_top2 = fig2.add_gridspec(1, 2, left=0.08, right=0.985, top=0.885, bottom=0.565,
                            width_ratios=[1.05, 1.48], wspace=0.28)
# Independent axes boxes for C, its colorbar, and D so colorbar label & D y-ticks never collide
ax2a = fig2.add_subplot(gs_top2[0, 0]); plot_s2(ax2a)
ax2b = fig2.add_subplot(gs_top2[0, 1]); plot_ms_eluted(ax2b)
ax2c = fig2.add_axes([0.148, 0.075, 0.375, 0.365])
im2c = plot_s2c_heatmap(ax2c)
cax2c = fig2.add_axes([0.533, 0.075, 0.015, 0.365])
cb2c = fig2.colorbar(im2c, cax=cax2c)
cb2c.set_label("NC recall (%)", fontsize=7.4, labelpad=3)
cb2c.ax.tick_params(labelsize=7.4)
ax2d = fig2.add_axes([0.705, 0.075, 0.280, 0.365])
plot_s2d_contaminants(ax2d)
from matplotlib.patches import Patch
fig2.legend(
    handles=[
        Patch(facecolor=BLUE, alpha=0.38, edgecolor=BLUE, hatch="///", lw=0.7, label="Canonical (fixed 0.95, A)"),
        Patch(color=BLUE, label="Canonical (empirical, B)"),
        Patch(color=ORANGE, label="Non-canonical (A, B)"),
        Patch(color="#5E3C99", label="A*02:01 P2=P (n=651)"),
        Patch(color="#D95F02", label="B*07:02 C1R P2 in {F,Y} (n=864)"),
    ],
    loc="upper center", bbox_to_anchor=(0.53, 0.985), ncol=3, fontsize=7.4, frameon=False,
    columnspacing=1.1, handlelength=1.4,
)
fig2.text(0.012, 0.905, "A", fontweight="bold", fontsize=12, va="bottom", ha="left")
fig2.text(0.435, 0.905, "B", fontweight="bold", fontsize=12, va="bottom", ha="left")
fig2.text(0.012, 0.455, "C", fontweight="bold", fontsize=12, va="bottom", ha="left")
fig2.text(0.620, 0.455, "D", fontweight="bold", fontsize=12, va="bottom", ha="left")
save(fig2, "FigureS2_noncanonical_ms_gaps")

# ================= S3B: rank correlation vs hard-label agreement =================
def plot_s3b(ax):
    cmp = json.load(open("02_Data/cleaned/netmhcpan42_comparison.json", encoding="utf-8"))["519"]
    conds = [("4.1b\nBA", cmp["nmp41"]["BA_Rank"]), ("4.1b\nEL", cmp["nmp41"]["EL_Rank"]),
             ("4.2f\nBA", cmp["nmp42"]["BA_Rank"]), ("4.2f\nEL", cmp["nmp42"]["EL_Rank"])]
    labels = [c[0] for c in conds]
    rho = [c[1]["spearman_vs_mhcflurry221"] * 100 for c in conds]
    agree = [c[1]["3class_agreement_pct"] for c in conds]
    x = np.arange(len(conds)); w = 0.36
    ax.bar(x - w/2, rho, w, color=BLUE, label="Spearman \u03c1 (rank)")
    ax.bar(x + w/2, agree, w, color=ORANGE, label="3-class agreement")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7.4)
    ax.set_ylim(0, 122); ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("vs MHCflurry 2.2.1 (%)", fontsize=7.8)
    ax.tick_params(axis="y", labelsize=7.4)
    ax.legend(loc="upper center", ncol=2, fontsize=7.2, frameon=False)
    for i in range(len(conds)):
        ax.text(x[i]-w/2, rho[i]+1.5, f"{rho[i]:.1f}", ha="center", fontsize=7.4)
        ax.text(x[i]+w/2, agree[i]+1.5, f"{agree[i]:.1f}", ha="center", fontsize=7.4)

# ================= S3C: cutpoint alignment restores agreement =================
def plot_s3c(ax):
    cmp = json.load(open("02_Data/cleaned/netmhcpan42_comparison.json", encoding="utf-8"))["519"]
    conds = [("4.1b\nBA", cmp["nmp41"]["BA_Rank"]), ("4.1b\nEL", cmp["nmp41"]["EL_Rank"]),
             ("4.2f\nBA", cmp["nmp42"]["BA_Rank"]), ("4.2f\nEL", cmp["nmp42"]["EL_Rank"])]
    labels = [c[0] for c in conds]
    default = [c[1]["3class_agreement_pct"] for c in conds]
    aligned = [c[1]["best_aligned_agreement_pct"] for c in conds]
    thr = [c[1]["best_aligned_threshold_pct"] for c in conds]
    x = np.arange(len(conds)); w = 0.36
    ax.bar(x - w/2, default, w, color=GREY, label="Default (fixed <2%)")
    ax.bar(x + w/2, aligned, w, color="#1B7837", label="Cutpoint-aligned")
    ax.set_xticks(x); ax.set_xticklabels([f"{l}\n@{t:.1f}%" for l, t in zip(labels, thr)], fontsize=7.2)
    ax.set_ylim(0, 122); ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("3-class agreement (%)", fontsize=7.8)
    ax.tick_params(axis="y", labelsize=7.4)
    ax.legend(loc="upper center", ncol=2, fontsize=7.2, frameon=False)
    for i in range(len(conds)):
        ax.text(x[i]-w/2, default[i]+1.5, f"{default[i]:.0f}", ha="center", fontsize=7.4)
        ax.text(x[i]+w/2, aligned[i]+1.5, f"{aligned[i]:.0f}", ha="center", fontsize=7.4)

# ================= S3D: BA vs EL objective divergence (6,524 affinities) =================
def plot_s3d(ax):
    cmp = json.load(open("02_Data/cleaned/netmhcpan42_comparison.json", encoding="utf-8"))["6524"]
    x = np.arange(2); w = 0.36
    ba = [cmp["nmp41"]["AUC_BA"], cmp["nmp42"]["AUC_BA"]]
    el = [cmp["nmp41"]["AUC_EL"], cmp["nmp42"]["AUC_EL"]]
    ax.bar(x - w/2, ba, w, color=BLUE, label="BA_Rank")
    ax.bar(x + w/2, el, w, color=ORANGE, label="EL_Rank")
    ax.set_xticks(x); ax.set_xticklabels(["NetMHCpan\n4.1b", "NetMHCpan\n4.2f"], fontsize=7.4)
    ax.set_ylim(0.85, 1.05); ax.set_yticks([0.86, 0.90, 0.94, 0.98, 1.02])
    ax.set_ylabel("ROC AUC (6,524 affinities)", fontsize=7.8)
    ax.tick_params(axis="y", labelsize=7.4)
    ax.legend(loc="upper center", ncol=2, fontsize=7.2, frameon=False)
    for i in range(2):
        ax.text(x[i]-w/2, ba[i]+0.004, f"{ba[i]:.3f}", ha="center", fontsize=7.4)
        ax.text(x[i]+w/2, el[i]+0.004, f"{el[i]:.3f}", ha="center", fontsize=7.4)

# Fig S3: 2x2 cutpoint sensitivity, objective divergence, and calibration provenance
fig3 = plt.figure(figsize=(172/25.4, 150/25.4))
gs3 = fig3.add_gridspec(2, 2, left=0.09, right=0.98, top=0.90, bottom=0.09, hspace=0.42, wspace=0.32)
ax3a = fig3.add_subplot(gs3[0, 0]); plot_s4(ax3a)
ax3b = fig3.add_subplot(gs3[0, 1]); plot_s3b(ax3b)
ax3c = fig3.add_subplot(gs3[1, 0]); plot_s3c(ax3c)
ax3d = fig3.add_subplot(gs3[1, 1]); plot_s3d(ax3d)
fig3.text(0.02, 0.945, "A", fontweight="bold", fontsize=12, va="bottom", ha="left")
fig3.text(0.52, 0.945, "B", fontweight="bold", fontsize=12, va="bottom", ha="left")
fig3.text(0.02, 0.475, "C", fontweight="bold", fontsize=12, va="bottom", ha="left")
fig3.text(0.52, 0.475, "D", fontweight="bold", fontsize=12, va="bottom", ha="left")
save(fig3, "FigureS3_calibration")

print("done")
