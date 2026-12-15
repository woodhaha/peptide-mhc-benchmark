#!/usr/bin/env python3
"""Generate merged 2x2 Figure 4 (Cutpoint calibration, cross-objective correlation, & penultimate t-SNE)
on the 519-peptide HLA-A*02:01 test set using the unified ColorBrewer/Okabe-Ito publication palette:
  A: Binary binder agreement vs shared percentile-rank threshold (dips to 73.4% at standard 2%).
  B: Agreement with MHCflurry 2% binder call vs NetMHCpan threshold (~4-fold calibration offset; 96.1% at 8%).
  C: 4-predictor |Spearman rho| matrix (MHCflurry, NetMHCpan, MUNIS, BigMHC).
  D: Deep FFN 45-dim penultimate-layer t-SNE colored by Non-Binder, Weak Binder, Strong Binder.
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr
from sklearn.manifold import TSNE

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica"],
    "font.size": 8.0,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 700,
})

BLUE, ORANGE, GREEN, RED, GREY = "#2166AC", "#F1A340", "#1B7837", "#B2182B", "#777777"

# --- Load 519-peptide predictor scores ---
mhc = {r["peptide"]: float(r["pct_rank"])
       for r in csv.DictReader(open("02_Data/raw/real_peptides.csv", encoding="utf-8-sig"))
       if r["data_type"] == "test"}
nmc = {r["peptide"]: float(r["netmhcpan_rank"])
       for r in csv.DictReader(open("02_Data/cleaned/netmhcpan_results.csv", encoding="utf-8-sig"))}
munis = {r["pep"]: float(r["score"])
         for r in csv.DictReader(open(".munis_dl/predictions/pep519_munis_predictions.csv", encoding="utf-8"))}
bigmhc = {}
for line in open("bigmhc_519.prd", encoding="utf-8"):
    p = line.strip().split(",")
    if len(p) >= 5 and p[0] != "mhc":
        bigmhc[p[1]] = float(p[4])

common2 = [p for p in mhc if p in nmc]
a_vals = [mhc[p] for p in common2]
b_vals = [nmc[p] for p in common2]
n2 = len(common2)

shared_ts = [0.5, 1.0, 2.0, 5.0, 10.0, 20.0]
shared_agree = [sum((x < t) == (y < t) for x, y in zip(a_vals, b_vals)) / n2 for t in shared_ts]
offset_ts = [0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0]
offset_agree = [sum((mhc[p] < 2.0) == (nmc[p] < t) for p in common2) / n2 for t in offset_ts]

common4 = [p for p in mhc if p in nmc and p in munis and p in bigmhc]
names = ["MHCflurry", "NetMHCpan", "MUNIS", "BigMHC"]
src_map = {"MHCflurry": mhc, "NetMHCpan": nmc, "MUNIS": munis, "BigMHC": bigmhc}
data4 = {nm: np.array([src_map[nm][p] for p in common4]) for nm in names}
mat = np.zeros((4, 4))
for i in range(4):
    for j in range(4):
        mat[i, j] = abs(spearmanr(data4[names[i]], data4[names[j]])[0])

# --- Load t-SNE features ---
d = np.load("06_Logs/tsne_features.npz")
feats, y_test = d["feats"], d["y_test"]
tsne = TSNE(n_components=2, perplexity=30, max_iter=1000, random_state=42, verbose=0)
coords = tsne.fit_transform(feats)

fig = plt.figure(figsize=(172 / 25.4, 148 / 25.4))
gs_outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.08], hspace=0.40)
gs_top = gs_outer[0].subgridspec(1, 2, width_ratios=[1.0, 1.05], wspace=0.38)
gs_bot = gs_outer[1].subgridspec(1, 2, width_ratios=[1.0, 1.12], wspace=0.56)

# ================= Panel A: Agreement vs shared threshold =================
axA = fig.add_subplot(gs_top[0])
axA.plot(shared_ts, shared_agree, marker="o", ms=4.5, lw=1.6, color=BLUE)
axA.axvline(2.0, ls="--", lw=0.85, color=GREY)
axA.scatter([2.0], [shared_agree[2]], s=36, color=RED, zorder=5)
axA.annotate(f"standard 2%\n({shared_agree[2]*100:.1f}%)", xy=(2.0, shared_agree[2]),
             xytext=(3.2, 0.745), fontsize=7.4, color=RED, ha="left", va="center",
             arrowprops=dict(arrowstyle="->", color=RED, lw=0.7))
axA.set_xlabel("Shared binder threshold (% rank, log)", fontsize=7.8)
axA.set_ylabel("Binary binder agreement", fontsize=7.8)
axA.set_ylim(0.70, 0.96)
axA.set_xscale("log")
axA.set_xticks(shared_ts); axA.set_xticklabels(["0.5", "1", "2", "5", "10", "20"], fontsize=7.4)
axA.tick_params(axis="y", labelsize=7.4)
axA.text(-0.20, 1.06, "A", transform=axA.transAxes, fontweight="bold", fontsize=12, va="bottom")

# ================= Panel B: Calibration offset =================
axB = fig.add_subplot(gs_top[1])
axB.plot(offset_ts, offset_agree, marker="s", ms=4.5, lw=1.6, color=ORANGE)
axB.axhline(0.961, ls="--", lw=0.8, color=GREY)
axB.axvline(8.0, ls=":", lw=0.9, color=RED)
axB.scatter([8.0], [offset_agree[5]], s=38, color=RED, zorder=5)
axB.annotate("MHCflurry 2% ≈\nNetMHCpan 8%\n(96.1%)", xy=(8.0, offset_agree[5]),
             xytext=(2.3, 0.62), fontsize=7.3, color=RED, ha="left", va="center",
             arrowprops=dict(arrowstyle="->", color=RED, lw=0.75))
axB.set_xlabel("NetMHCpan threshold (% rank, log)", fontsize=7.8)
axB.set_ylabel("Agreement with MHCflurry 2%", fontsize=7.8)
axB.set_ylim(0.50, 1.02)
axB.set_xscale("log")
axB.set_xticks([0.5, 1, 2, 3, 5, 8, 12]); axB.set_xticklabels(["0.5", "1", "2", "3", "5", "8", "12"], fontsize=7.4)
axB.tick_params(axis="y", labelsize=7.4)
axB.text(-0.18, 1.06, "B", transform=axB.transAxes, fontweight="bold", fontsize=12, va="bottom")

# ================= Panel C: Cross-predictor |Spearman rho| =================
axC = fig.add_subplot(gs_bot[0])
im = axC.imshow(mat, cmap="viridis", vmin=0.70, vmax=1.0, origin="lower")
axC.set_xticks(range(4)); axC.set_xticklabels(names, rotation=32, ha="right", fontsize=7.4)
axC.set_yticks(range(4)); axC.set_yticklabels(names, fontsize=7.4)
for i in range(4):
    for j in range(4):
        axC.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center",
                 color="white" if mat[i, j] < 0.85 else "black", fontsize=7.6, fontweight="bold")
for rect in [(0.5, 0.5), (2.5, 2.5)]:
    axC.add_patch(plt.Rectangle((rect[0] - 1, rect[1] - 1), 2, 2,
                                fill=False, edgecolor="white", lw=1.6))
axC.spines[:].set_visible(False)
cb = fig.colorbar(im, ax=axC, fraction=0.046, pad=0.04)
cb.set_label("|Spearman ρ|", fontsize=7.4)
cb.ax.tick_params(labelsize=7.2)
axC.text(-0.24, 1.06, "C", transform=axC.transAxes, fontweight="bold", fontsize=12, va="bottom")

# ================= Panel D: Deep FFN penultimate-layer t-SNE =================
axD = fig.add_subplot(gs_bot[1])
cls_colors = [BLUE, ORANGE, GREEN]
cls_labels = ["Non-Binder", "Weak Binder", "Strong Binder"]
for cls in range(3):
    mask = y_test == cls
    axD.scatter(coords[mask, 0], coords[mask, 1],
                c=cls_colors[cls], label=cls_labels[cls],
                s=11, alpha=0.75, edgecolors="none")
axD.set_xlabel("t-SNE dimension 1", fontsize=7.8)
axD.set_ylabel("t-SNE dimension 2", fontsize=7.8)
axD.tick_params(labelsize=7.4)
axD.legend(loc="upper center", bbox_to_anchor=(0.50, 1.02), fontsize=7.2,
           markerscale=1.6, frameon=True, facecolor="white", framealpha=0.90, edgecolor="none", ncol=1)
axD.text(-0.18, 1.06, "D", transform=axD.transAxes, fontweight="bold", fontsize=12, va="bottom")

for out in ["06_Bioinformatics_Submission/figures/Figure4_cutpoint_representation.pdf",
            "06_Bioinformatics_Submission/figures/Figure4_cutpoint_representation.svg"]:
    fig.savefig(out, bbox_inches="tight", pad_inches=0.04)
fig.savefig("06_Bioinformatics_Submission/figures/Figure4_cutpoint_representation.png",
            bbox_inches="tight", pad_inches=0.04, dpi=300)
print("saved Figure4_cutpoint_representation (.pdf/.svg/.png)")
