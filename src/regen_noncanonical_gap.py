#!/usr/bin/env python3
"""Non-canonical gap figure: canonical vs Type-B sensitivity for 4 predictors.

Data from 02_Data/cleaned/threshold_sensitivity_results.txt (the controlled
re-analysis: thresholds aligned to equal canonical sensitivity = 0.95). Shows the
paper's core claim — canonical binding is solved (~0.95) while non-canonical
(Type B) sensitivity plateaus well below (0.45–0.65).

Runtime: pythoncore-3.14-64.
"""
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
BLUE, ORANGE = "#2166AC", "#F1A340"

predictors = ["Deep FFN", "MHCflurry 2.2", "MUNIS", "BigMHC"]
canon = [0.95, 0.95, 0.95, 0.95]          # aligned canonical sensitivity
typeb = [0.454, 0.497, 0.647, 0.653]      # Type-B (non-canonical) at aligned threshold

x = np.arange(len(predictors)); w = 0.34
fig, ax = plt.subplots(figsize=(4.4, 3.2))
ax.bar(x - w/2, canon, w, color=BLUE, label="Canonical (aligned)")
ax.bar(x + w/2, typeb, w, color=ORANGE, label="Non-canonical (Type B)")
ax.axhline(0.95, color="#BBBBBB", ls="--", lw=0.7)
ax.set_xticks(x); ax.set_xticklabels(predictors)
ax.set_ylabel("Sensitivity")
ax.set_ylim(0, 1.05)
ax.legend(loc="lower right", fontsize=7, ncol=1)
ax.set_title("Non-canonical gap across predictors", fontsize=9, fontweight="bold")

# annotate the gap for the best predictor
for i in range(len(predictors)):
    ax.annotate(f"{typeb[i]:.2f}", (x[i] + w/2, typeb[i]), textcoords="offset points",
                xytext=(0, 3), ha="center", fontsize=6.5)

fig.tight_layout()
out = "06_Bioinformatics_Submission/figures/FigureS2_noncanonical_gap"
fig.savefig(f"{out}.pdf", bbox_inches="tight")
fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{out}.svg", bbox_inches="tight")
print(f"saved {out}.pdf/.png/.svg")
