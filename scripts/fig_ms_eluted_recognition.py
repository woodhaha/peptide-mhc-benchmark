#!/usr/bin/env python3
"""Figure S4 — recognition of MS-eluted ligands by the affinity-trained Deep FFN, per allele,
split canonical vs non-canonical anchors. Quantifies the binding-vs-presentation gap at scale.
"""
import csv, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

COLUMN = 146.6 / 25.4
matplotlib.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica"],
    "font.size": 7, "axes.linewidth": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
    "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none",
})
BLUE, ORANGE = "#2166AC", "#F1A340"

rows = list(csv.DictReader(open("02_Data/cleaned/ms_eluted_monoallelic_recognition.csv", encoding="utf-8")))
labels = [r["allele"].replace("HLA-", "") for r in rows]
# Recover exact unrounded percentages from integer hit counts to avoid double-rounding (e.g. 1625/1639 = 99.146% -> 99.1%)
canon = [100.0 * round(float(r["rec_canon_pct"]) / 100.0 * int(r["n_canon"])) / int(r["n_canon"]) for r in rows]
noncanon = [100.0 * round(float(r["rec_noncanon_pct"]) / 100.0 * int(r["n_noncanon"])) / int(r["n_noncanon"]) for r in rows]
c_err = np.array([[max(0.0, float(r["rec_canon_pct"]) - float(r["canon_ci95_lo"])),
                   max(0.0, float(r["canon_ci95_hi"]) - float(r["rec_canon_pct"]))] for r in rows]).T
nc_err = np.array([[max(0.0, float(r["rec_noncanon_pct"]) - float(r["noncanon_ci95_lo"])),
                    max(0.0, float(r["noncanon_ci95_hi"]) - float(r["rec_noncanon_pct"]))] for r in rows]).T
ns = [int(r["n"]) for r in rows]
n_nc = [int(r["n_noncanon"]) for r in rows]

x = np.arange(len(labels)); w = 0.36
fig, ax = plt.subplots(figsize=(COLUMN, 2.8))
ax.bar(x - w / 2, canon, w, yerr=c_err, capsize=2, error_kw=dict(lw=0.6), color=BLUE, label="Canonical anchor")
ax.bar(x + w / 2, noncanon, w, yerr=nc_err, capsize=2, error_kw=dict(lw=0.6), color=ORANGE, label="Non-canonical anchor")
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7)
ax.set_ylim(0, 114); ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_ylabel("Mono-allelic MS ligands\nrecognized (%)", fontsize=7)
ax.axhline(90, color="#BBBBBB", ls="--", lw=0.7, label="90% reference")
for i in range(len(labels)):
    ax.text(x[i] - w / 2, canon[i] + c_err[1, i] + 2, f"{canon[i]:.1f}", ha="center", fontsize=6.5)
    ax.text(x[i] + w / 2, noncanon[i] + nc_err[1, i] + 2, f"{noncanon[i]:.1f}", ha="center", fontsize=6.5)
    ax.text(x[i], -17, f"n={ns[i]:,}\n(nc={n_nc[i]:,})", ha="center", va="top", fontsize=6.0)
ax.legend(loc="upper right", fontsize=6.5, ncol=3, bbox_to_anchor=(1.0, 1.13))
out = "06_Bioinformatics_Submission/figures/FigureS4_ms_eluted_recognition"
fig.savefig(f"{out}.pdf", bbox_inches="tight")
fig.savefig(f"{out}.svg", bbox_inches="tight")
fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
print("saved", out)
