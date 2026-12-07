#!/usr/bin/env python3
"""Figure S4 — recognition of MS-eluted ligands by the affinity-trained Deep FFN, per allele,
split canonical vs non-canonical anchors. Quantifies the binding-vs-presentation gap at scale.
"""
import csv, pathlib, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[0]))
from pub_style import COLUMN, gpb_rc, save_pub

matplotlib.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica"],
    "font.size": 7, "axes.linewidth": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False,
})
gpb_rc()
BLUE, ORANGE = "#2166AC", "#F1A340"

rows = list(csv.DictReader(open("02_Data/cleaned/ms_eluted_recognition.csv", encoding="utf-8")))
labels = [r["allele"].replace("HLA-", "") for r in rows]
canon = [float(r["rec_canon_pct"]) for r in rows]
noncanon = [float(r["rec_noncanon_pct"]) for r in rows]
ns = [int(r["n"]) for r in rows]

x = np.arange(len(labels)); w = 0.36
fig, ax = plt.subplots(figsize=(COLUMN, 2.7))
ax.bar(x - w / 2, canon, w, color=BLUE, label="Canonical anchor")
ax.bar(x + w / 2, noncanon, w, color=ORANGE, label="Non-canonical anchor")
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7)
ax.set_ylim(0, 112); ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_ylabel("MS-eluted ligands\nrecognised (%)", fontsize=7)
ax.axhline(90, color="#BBBBBB", ls="--", lw=0.7, label="90% reference")
for i in range(len(labels)):
    ax.text(x[i] - w / 2, canon[i] + 2, f"{canon[i]:.0f}", ha="center", fontsize=6.5)
    ax.text(x[i] + w / 2, noncanon[i] + 2, f"{noncanon[i]:.0f}", ha="center", fontsize=6.5)
    ax.text(x[i], -16, f"n={ns[i]:,}", ha="center", fontsize=6.5)
ax.legend(loc="upper right", fontsize=6.5, ncol=3, bbox_to_anchor=(1.0, 1.12))
ax.set_title("A", loc="left", fontsize=9, fontweight="bold")
out = "06_Bioinformatics_Submission/figures/FigureS4_ms_eluted_recognition"
save_pub(fig, out, formats=("pdf", "svg", "png"))
print("saved", out)
