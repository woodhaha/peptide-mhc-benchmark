#!/usr/bin/env python3
"""Regenerate Figure 3 (IEDB benchmark) — 3 panels: ROC, confusion, per-epitope.

AUC 0.970 on 42 A*02:01-verified positives + 20 homopolymer negatives.
Layout: top row (A) ROC + (B) confusion matrix; bottom (C) per-epitope dot plot.
Panel letters uppercase per GPB ("Each panel should be labelled as a letter (A, B, C, D)").
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import roc_curve, auc, confusion_matrix

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica"],
    "font.size": 8,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    # GPB wants Arial/Helvetica; matplotlib's default monospace fallback is DejaVu Sans Mono,
    # which shows up in pdffonts as a non-Helvetica family. Courier New keeps residue alignment.
    "font.monospace": ["Consolas", "Courier New"],
    # embedded rasters (imshow) are resampled to savefig.dpi in vector backends -> GPB 600 dpi line art
    "savefig.dpi": 700,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})

BLUE, RED, GREEN, ORANGE, GREY = "#2166AC", "#B2182B", "#1B7837", "#F1A340", "#999999"

ver = {r["peptide"]: r["status"] for r in csv.DictReader(open("02_Data/cleaned/iedb_epitope_verification.csv", encoding="utf-8"))}
bench = {r["peptide"]: r for r in csv.DictReader(open("02_Data/cleaned/iedb_benchmark_results_v2.csv", encoding="utf-8"))}
pos = [p for p in bench if bench[p]["true_label"] == "POS" and ver[p] == "A2-POS"]
neg = [p for p in bench if bench[p]["true_label"] == "NEG"]

scores, y = [], []
for p in pos:
    scores.append(float(bench[p]["binding_score"])); y.append(1)
for p in neg:
    scores.append(float(bench[p]["binding_score"])); y.append(0)
fpr, tpr, _ = roc_curve(y, scores)
a = auc(fpr, tpr)
pred = [1 if bench[p]["pred_binary"] == "1" else 0 for p in (pos + neg)]
cm = confusion_matrix(y, pred)  # [[TN,FP],[FN,TP]]

# per-epitope outcomes (42 positives only; homopolymer negatives are in the confusion matrix)
rows = []
for p in pos:
    is_tp = bench[p]["pred_binary"] == "1"
    rows.append((float(bench[p]["binding_score"]), p, "TP" if is_tp else "FN"))
rows.sort(key=lambda r: r[0], reverse=True)
s_vals = [r[0] for r in rows]
names = [r[1] for r in rows]
outcomes = [r[2] for r in rows]
outcome_color = {"TP": BLUE, "FN": ORANGE}  # blue/orange colorblind-safe (was green/red)

fig = plt.figure(figsize=(7.2, 7.5))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.6], hspace=0.35, wspace=0.30)

# (a) ROC curve
ax = fig.add_subplot(gs[0, 0])
ax.plot(fpr, tpr, color=BLUE, lw=1.6, label=f"AUC = {a:.3f}")
ax.plot([0, 1], [0, 1], ls="--", lw=0.8, color=GREY)
ax.set_xlabel("False positive rate")
ax.set_ylabel("True positive rate")
ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
ax.legend(loc="lower right", fontsize=7)
ax.set_title("A", loc="left", fontweight="bold")

# (b) confusion matrix
ax = fig.add_subplot(gs[0, 1])
im = ax.imshow(cm, cmap="Blues", vmin=0, vmax=cm.max(), origin="lower")
labels = [["TN\n%d" % cm[0, 0], "FP\n%d" % cm[0, 1]],
          ["FN\n%d" % cm[1, 0], "TP\n%d" % cm[1, 1]]]
ax.set_xticks([0, 1]); ax.set_yticks([0, 1])
ax.set_xticklabels(["Predicted −", "Predicted +"])
ax.set_yticklabels(["Actual −", "Actual +"])
for i in range(2):
    for j in range(2):
        ax.text(j, i, labels[i][j], ha="center", va="center",
                color="white" if cm[i, j] > cm.max() / 2 else "black", fontsize=8)
ax.set_title("B", loc="left", fontweight="bold")

# (c) per-epitope dot plot — horizontal layout (42 epitopes on x-axis, rotated labels)
ax = fig.add_subplot(gs[1, :])
xs = np.arange(len(s_vals))
for i, (s, o) in enumerate(zip(s_vals, outcomes)):
    ax.plot([xs[i] - 0.35, xs[i] + 0.35], [s, s], color=outcome_color[o], lw=0.8, alpha=0.5, zorder=2)
ax.scatter(xs, s_vals, c=[outcome_color[o] for o in outcomes], s=10, alpha=0.8, zorder=3, edgecolors="none")
ax.axhline(0.5, color=GREY, ls="--", lw=0.8)
ax.text(0.5, 0.53, "threshold 0.5", fontsize=6.5, color="#555555", ha="left", va="bottom")
ax.set_xticks(xs); ax.set_xticklabels(names, rotation=90, ha="center", fontsize=6.5, family="monospace")
ax.set_ylabel("Binding score  (P(SB) + P(WB))")
ax.set_ylim(-0.05, 1.05)
ax.set_xlim(-0.8, len(s_vals) - 0.2)
ax.set_title("C", loc="left", fontweight="bold")
from matplotlib.lines import Line2D
handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor=c, markersize=6, label=l)
           for l, c in outcome_color.items()]
ax.legend(handles=handles, loc="lower right", fontsize=7, ncol=2, bbox_to_anchor=(1.0, 0.02))

for out in ["06_Bioinformatics_Submission/figures/Figure3_iedb_benchmark.pdf",
            "06_Bioinformatics_Submission/latex_template/figures/Figure3_iedb_benchmark.pdf"]:
    fig.savefig(out, bbox_inches="tight")
fig.savefig("06_Bioinformatics_Submission/figures/Figure3_iedb_benchmark.png", bbox_inches="tight", dpi=300)
print("saved Figure3_iedb_benchmark.pdf/.png")
