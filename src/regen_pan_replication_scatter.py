#!/usr/bin/env python3
"""Replication scatter: per-allele vs pan non-canonical sensitivity (5 alleles).

Shows the third benchmark-composition artifact: the naive one-hot pan model
collapses below the y=x line, while the rebalanced pan model recovers parity.
Reads 06_Logs/pan_adjudication_results.json (no hardcoded numbers).

Runtime: pythoncore-3.14-64.
"""
import json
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

ALLELES = ["HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]
SHORT = ["A*02:01", "A*01:01", "A*03:01", "B*07:02", "B*44:03"]

pan = json.load(open("06_Logs/pan_adjudication_results.json", encoding="utf-8"))

def sens(a, name):
    return pan["alleles"][a]["results"][name]["0.95"]["sens"]

def pan_mean(a):
    seeds = ["pan_seed0", "pan_seed1", "pan_seed123", "pan_seed2024", "pan_seed42"]
    return float(np.mean([sens(a, s) for s in seeds]))

per = [sens(a, "per_allele") for a in ALLELES]
naive = [sens(a, "pan_StepB") for a in ALLELES]
rebal = [pan_mean(a) for a in ALLELES]

fig, ax = plt.subplots(figsize=(3.6, 3.6))
ax.plot([0.4, 1.05], [0.4, 1.05], ls="--", lw=0.8, color=GREY, zorder=1)

# naive one-hot pan (collapse) — hollow orange
ax.scatter(per, naive, s=52, facecolors="none", edgecolors=ORANGE, linewidth=1.3,
           label="Naive pan (one-hot)", zorder=3)
# rebalanced pan (parity) — filled blue
ax.scatter(per, rebal, s=52, facecolors=BLUE, edgecolors="none", alpha=0.85,
           label="Rebalanced pan (5-seed)", zorder=3)

# distinct annotation offsets with dashed leader lines (spread the top-right cluster)
ANNOT_OFFSET = {
    "A*02:01": (28, 8),     # right
    "A*01:01": (14, -12),   # right-down (isolated)
    "A*03:01": (22, 24),    # up-right
    "B*07:02": (28, -18),   # right-down
    "B*44:03": (-24, 20),   # left-up
}
for i, s in enumerate(SHORT):
    dx, dy = ANNOT_OFFSET[s]
    ax.annotate(s, xy=(per[i], rebal[i]), xytext=(dx, dy), textcoords="offset points",
                arrowprops=dict(arrowstyle="-", linestyle="--", color=GREY, lw=0.6),
                fontsize=7, ha="left", va="center")

ax.set_xlim(0.4, 1.05); ax.set_ylim(0.4, 1.05)
ax.set_xlabel("Per-allele model\nnon-canonical sensitivity (@0.95)")
ax.set_ylabel("Pan model\nnon-canonical sensitivity (@0.95)")
ax.legend(loc="upper left", fontsize=7, frameon=False)
ax.set_aspect("equal", adjustable="box")
fig.tight_layout()

out = "06_Bioinformatics_Submission/figures/FigureS1_pan_replication_scatter"
fig.savefig(f"{out}.pdf", bbox_inches="tight")
fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{out}.svg", bbox_inches="tight")
print(f"saved {out}.pdf/.png/.svg")
print("per-allele:", per)
print("naive pan :", naive)
print("rebalanced:", rebal)
