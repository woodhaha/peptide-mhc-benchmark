#!/usr/bin/env python3
"""Non-canonical recovery figure (the paper's headline).

Shows the 9 A*02:01-verified binders whose p2/p9 violate the canonical motif
(p2 in {L,M,I,V}, p9 in {V,L}). A zero-parameter anchor rule misses all nine,
whereas the trained Deep FFN recovers eight — the single residual miss (TLGIVCPIC,
p9=C) defines the hard non-canonical tail.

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

P2 = set("LMIV"); P9 = set("VL")
ver = {r["peptide"]: r["status"] for r in csv.DictReader(open("02_Data/cleaned/iedb_epitope_verification.csv", encoding="utf-8-sig"))}
bench = {r["peptide"]: r for r in csv.DictReader(open("02_Data/cleaned/iedb_benchmark_results_v2.csv", encoding="utf-8-sig"))}
pos = [r for r in bench.values() if r["true_label"] == "POS" and ver[r["peptide"]] == "A2-POS"]
noncan = [r for r in pos if r["p2"] not in P2 or r["p9"] not in P9]
noncan.sort(key=lambda r: float(r["binding_score"]))

peps = [r["peptide"] for r in noncan]
scores = [float(r["binding_score"]) for r in noncan]
recover = [r["pred_binary"] == "1" for r in noncan]
p2p9 = [f"p2={r['p2']} p9={r['p9']}" for r in noncan]

fig, ax = plt.subplots(figsize=(4.6, 3.0))
y = np.arange(len(peps))
colors = [BLUE if rc else ORANGE for rc in recover]
ax.barh(y, scores, color=colors, alpha=0.85, height=0.6)
ax.axvline(0.5, color=GREY, ls="--", lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels([f"{p}  ({m})" for p, m in zip(peps, p2p9)], fontsize=6.5, family="monospace")
ax.set_xlabel("Deep FFN binding score")
ax.set_xlim(0, 1.05)
ax.set_title("Non-canonical binders: anchor rule misses all 9,\nmodel recovers 8 (TLGIVCPIC = hard tail)",
             fontsize=8.5, fontweight="bold")

# legend
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=BLUE, label="Recovered (8/9)"),
                   Patch(color=ORANGE, label="Missed (1/9)")],
          loc="lower right", fontsize=6.5)

fig.tight_layout()
out = "06_Bioinformatics_Submission/figures/FigureS5_noncannonical_recovery"
fig.savefig(f"{out}.pdf", bbox_inches="tight")
fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{out}.svg", bbox_inches="tight")
print(f"saved {out}.pdf/.png/.svg")
print(f"recovered: {sum(recover)}/{len(recover)}")
