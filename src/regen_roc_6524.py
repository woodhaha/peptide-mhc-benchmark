#!/usr/bin/env python3
"""Multi-predictor ROC on the 6,524 experimental binding affinities.

Deep FFN (AUC 0.942) and MHCflurry 2.3.0 (AUC 0.952) curves are drawn from the
re-run scores (06_Logs/roc_6524_scores.csv); NetMHCpan-4.1b (0.937 EL / 0.960 BA)
is annotated as text because its standalone was not re-run.

Runtime: pythoncore-3.14-64.
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import roc_curve, auc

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

rows = list(csv.DictReader(open("06_Logs/roc_6524_scores.csv", encoding="utf-8")))
true = np.array([int(r["true"]) for r in rows])
deep = np.array([float(r["deepffn"]) for r in rows])
aff = np.array([float(r["mhcflurry_affinity_nM"]) for r in rows])

fig, ax = plt.subplots(figsize=(3.8, 3.8))
# Deep FFN
fpr1, tpr1, _ = roc_curve(true, deep); a1 = auc(fpr1, tpr1)
ax.plot(fpr1, tpr1, color=BLUE, lw=1.5, label=f"Deep FFN (AUC {a1:.3f})")
# MHCflurry
fpr2, tpr2, _ = roc_curve(true, -aff); a2 = auc(fpr2, tpr2)
ax.plot(fpr2, tpr2, color=ORANGE, lw=1.5, label=f"MHCflurry 2.x (AUC {a2:.3f})")
# diagonal
ax.plot([0, 1], [0, 1], color=GREY, ls="--", lw=0.8)
# NetMHCpan annotation (not re-run) — placed bottom-left to avoid the ROC curves
ax.text(0.03, 0.10, "NetMHCpan-4.1b (not re-run):\nAUC 0.937 EL-rank / 0.960 BA-rank",
        transform=ax.transAxes, fontsize=6.5, color="#666666", va="bottom", ha="left")
ax.set_xlabel("False positive rate")
ax.set_ylabel("True positive rate")
ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
ax.legend(loc="lower right", fontsize=7)
ax.set_title("6,524 experimental affinities", fontsize=9, fontweight="bold")

fig.tight_layout()
out = "06_Bioinformatics_Submission/figures/FigureS6_roc_6524"
fig.savefig(f"{out}.pdf", bbox_inches="tight")
fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{out}.svg", bbox_inches="tight")
print(f"saved {out}.pdf/.png/.svg")
print(f"Deep FFN AUC={a1:.3f}, MHCflurry AUC={a2:.3f}")
