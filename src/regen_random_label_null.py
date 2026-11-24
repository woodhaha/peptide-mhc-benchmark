#!/usr/bin/env python3
"""Random-label null across all six architectures.

Shows every architecture collapses to ~33% (chance) on i.i.d. random labels while
reaching 80-91% on real labels — the complete benchmark-hygiene null (Box 1 item 1).
Reads random_label_results.json + multiseed_results.json (5-seed means).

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
BLUE, GREY = "#2166AC", "#999999"

rand = json.load(open("02_Data/cleaned/random_label_results.json", encoding="utf-8"))
real = json.load(open("02_Data/cleaned/multiseed_results.json", encoding="utf-8"))

order = ["CNN", "Deep FFN", "FFN (Nielsen)", "LSTM", "ResNet", "Random Forest"]
labels = ["CNN", "Deep FFN", "FFN", "LSTM", "ResNet", "RF"]
# random-label key names differ ("FFN (Jessen)")
rand_key = {"CNN": "CNN", "Deep FFN": "Deep FFN", "FFN (Nielsen)": "FFN (Jessen)",
            "LSTM": "LSTM", "ResNet": "ResNet", "Random Forest": "Random Forest"}

rand_acc = [rand[rand_key[m]]["mean"] * 100 for m in order]
rand_sd = [rand[rand_key[m]]["sd"] * 100 for m in order]
real_acc = [real[m]["mean"] * 100 for m in order]

x = np.arange(len(order)); w = 0.36
fig, ax = plt.subplots(figsize=(4.6, 3.2))
ax.bar(x - w/2, real_acc, w, color=BLUE, label="Real labels")
ax.bar(x + w/2, rand_acc, w, yerr=rand_sd, capsize=2, error_kw=dict(lw=0.5),
       color=GREY, label="Random labels (i.i.d.)")
ax.axhline(33.3, color="#BBBBBB", ls="--", lw=0.7)
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_ylabel("Test accuracy (%)")
ax.set_ylim(0, 100)
ax.legend(loc="lower right", fontsize=7, ncol=1)
ax.set_title("Random-label null across architectures", fontsize=9, fontweight="bold")

fig.tight_layout()
out = "06_Bioinformatics_Submission/figures/FigureS3_random_label_null"
fig.savefig(f"{out}.pdf", bbox_inches="tight")
fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{out}.svg", bbox_inches="tight")
print(f"saved {out}.pdf/.png/.svg")
