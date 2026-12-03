#!/usr/bin/env python3
"""Merge Fig5 (cross-predictor correlation) + Fig7 (t-SNE) into a 2-panel figure.

Panel A: |Spearman rho| matrix across 4 predictors (MHCflurry/NetMHCpan/MUNIS/BigMHC).
Panel B: t-SNE of the Deep FFN penultimate layer, coloured by true class.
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
    "font.size": 8.5,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    # imshow/colorbar rasters resample to this in vector backends -> GPB 600 dpi line art floor
    # after the ~0.86 placement shrink into the GPB measure.
    "savefig.dpi": 700,
})

# ---- Panel A: cross-predictor correlation (from regenerate_figure9.py) ----
mhc = {r['peptide']: float(r['pct_rank']) for r in csv.DictReader(open('02_Data/raw/real_peptides.csv')) if r['data_type'] == 'test'}
nmc = {r['peptide']: float(r['netmhcpan_rank']) for r in csv.DictReader(open('02_Data/cleaned/netmhcpan_results.csv'))}
munis = {r['pep']: float(r['score']) for r in csv.DictReader(open('.munis_dl/predictions/pep519_munis_predictions.csv'))}
bigmhc = {}
for line in open('bigmhc_519.prd'):
    p = line.strip().split(',')
    if len(p) < 5 or p[0] == 'mhc':
        continue
    bigmhc[p[1]] = float(p[4])

common = [p for p in mhc if p in nmc and p in munis and p in bigmhc]
names = ["MHCflurry", "NetMHCpan", "MUNIS", "BigMHC"]
data = {n: np.array([{"MHCflurry": mhc, "NetMHCpan": nmc, "MUNIS": munis, "BigMHC": bigmhc}[n][p] for p in common]) for n in names}
n = len(names)
mat = np.zeros((n, n))
for i in range(n):
    for j in range(n):
        mat[i, j] = abs(spearmanr(data[names[i]], data[names[j]])[0])

# ---- Panel B: t-SNE (from regenerate_figure6_tsne.py plot mode) ----
d = np.load("06_Logs/tsne_features.npz")
feats, y_test = d["feats"], d["y_test"]
tsne = TSNE(n_components=2, perplexity=30, max_iter=1000, random_state=42, verbose=0)
coords = tsne.fit_transform(feats)
CLASS_COLORS = ["#0072B2", "#E69F00", "#009E73"]  # NB, WB, SB (Okabe-Ito, colorblind-safe)
CLASS_LABELS = ["Non-Binder", "Weak Binder", "Strong Binder"]

# ---- Combine ----
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.8),
                               gridspec_kw={'width_ratios': [1, 1.35], 'wspace': 0.55})

# A: correlation matrix
im = ax1.imshow(mat, cmap="viridis", vmin=0.70, vmax=1.0, origin="lower")
ax1.set_xticks(range(n)); ax1.set_xticklabels(names, rotation=45, ha="right", fontsize=7.5)
ax1.set_yticks(range(n)); ax1.set_yticklabels(names, fontsize=7.5)
for i in range(n):
    for j in range(n):
        ax1.text(j, i, f"{mat[i,j]:.2f}", ha="center", va="center",
                 color="white" if mat[i, j] < 0.85 else "black", fontsize=7.5)
for rect in [(0.5, 0.5), (2.5, 2.5)]:
    ax1.add_patch(plt.Rectangle((rect[0]-1, rect[1]-1), 2, 2,
                 fill=False, edgecolor="white", lw=1.5))
ax1.spines[:].set_visible(False)
cb = fig.colorbar(im, ax=ax1, fraction=0.04, pad=0.03)
cb.set_label("|Spearman ρ|", fontsize=7)

# B: t-SNE
for cls in range(3):
    mask = y_test == cls
    ax2.scatter(coords[mask, 0], coords[mask, 1],
                c=CLASS_COLORS[cls], label=CLASS_LABELS[cls],
                s=10, alpha=0.7, edgecolors="none")
ax2.set_xlabel("t-SNE dimension 1", fontsize=8.5)
ax2.set_ylabel("t-SNE dimension 2", fontsize=8.5)
ax2.legend(loc="upper right", fontsize=7, markerscale=1.8, frameon=True, framealpha=0.85, edgecolor="none", ncol=1)

# aligned panel labels (same absolute y via figure coordinates)
xa = ax1.get_position().x0
xb = ax2.get_position().x0
ytop = ax1.get_position().y1
fig.text(xa, ytop + 0.02, "A", fontweight="bold", fontsize=12, va="bottom", ha="left")
fig.text(xb - 0.03, ytop + 0.02, "B", fontweight="bold", fontsize=12, va="bottom", ha="left")

fig.savefig("06_Bioinformatics_Submission/figures/Figure5_model_interpretation.pdf", bbox_inches="tight")
fig.savefig("06_Bioinformatics_Submission/figures/Figure5_model_interpretation.png", bbox_inches="tight", dpi=300)
print("saved Figure5_model_interpretation.pdf/.png")
