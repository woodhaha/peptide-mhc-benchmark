#!/usr/bin/env python3
"""Rank-rank offset plot for the cutpoint ("free knob") finding.

Reconstructs the joined data (real_peptides.csv test set + netmhcpan_results.csv,
519 peptides, Spearman rho = 0.956) and plots MHCflurry pct_rank vs NetMHCpan rank
(binned mean, log-log). The curve lying above y=x quantifies the calibration offset
(MHCflurry's 2% cutpoint ~ NetMHCpan's 8%).

Runtime: pythoncore-3.14-64.
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica"],
    "font.size": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.6,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})
BLUE, ORANGE, GREY = "#2166AC", "#F1A340", "#999999"

real = {}
for r in csv.DictReader(open("02_Data/raw/real_peptides.csv", encoding="utf-8-sig")):
    if r["data_type"] != "train":
        real[r["peptide"].strip()] = float(r["pct_rank"])
net = {}
for r in csv.DictReader(open("02_Data/cleaned/netmhcpan_results.csv", encoding="utf-8-sig")):
    net[r["peptide"].strip()] = float(r["netmhcpan_rank"])

peps = sorted(set(real) & set(net))
mr = np.array([real[p] for p in peps])
nr = np.array([net[p] for p in peps])
mr = np.maximum(mr, 0.01); nr = np.maximum(nr, 0.01)

bins = [0.01, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100]
xc, yc = [], []
for i in range(len(bins) - 1):
    lo, hi = bins[i], bins[i + 1]
    m = (mr >= lo) & (mr < hi)
    if m.sum() < 3:
        continue
    xc.append(np.sqrt(lo * hi))          # geometric mid
    yc.append(np.median(nr[m]))          # median NetMHCpan rank per MHCflurry bin

fig, ax = plt.subplots(figsize=(4.2, 3.6))
# y=x reference
xs = np.logspace(-2, 2, 50)
ax.plot(xs, xs, color=GREY, ls="--", lw=0.8, label="y = x (no offset)")
# the offset curve (scatter is the binned median)
ax.plot(xc, yc, "-o", color=BLUE, lw=1.4, ms=4, label="Median NetMHCpan rank")
# cutpoints
ax.axvline(2, color=ORANGE, ls=":", lw=1.0)
ax.axhline(8, color=ORANGE, ls=":", lw=1.0)
ax.annotate("MHCflurry 2% → NetMHCpan ~8%", xy=(2, 8), fontsize=6.5, color="#B2182B",
            xytext=(0.05, 20), arrowprops=dict(arrowstyle="->", color="#B2182B", lw=0.6))
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(0.005, 110); ax.set_ylim(0.005, 110)
ax.set_xticks([0.01, 0.1, 1, 10, 100]); ax.set_xticklabels(["0.01", "0.1", "1", "10", "100"])
ax.set_yticks([0.01, 0.1, 1, 10, 100]); ax.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
ax.set_xlabel("MHCflurry percentile rank (%)")
ax.set_ylabel("NetMHCpan percentile rank (%)")
ax.legend(loc="upper left", fontsize=7)
ax.set_title("Rank-rank calibration offset", fontsize=9, fontweight="bold")

fig.tight_layout()
out = "06_Bioinformatics_Submission/figures/FigureS4_reliability_diagram"
fig.savefig(f"{out}.pdf", bbox_inches="tight")
fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{out}.svg", bbox_inches="tight")
print(f"saved {out}.pdf/.png/.svg")
print("median NetMHCpan rank at MHCflurry bin ~1%:", round(yc[len(xc)//2], 2) if xc else None)
