#!/usr/bin/env python3
"""Figure 10 — Multi-allele generalization and temporal holdout (PLOS Comput Biol).

Reads the adjudicated JSONs so numbers stay consistent with Tables 6/7.
Runtime: pythoncore-3.14-64 (mpl 3.11).
Usage: python src/regenerate_multi_allele_figures.py
"""
import json, os
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

# ---- Typography baseline ----
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": 7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.6,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    "errorbar.capsize": 2,
})
# ---- Color palette baseline ----
CATEGORICAL = ["#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666"]
DIVERGING = ["#2166AC", "#F7F7F7", "#B2182B"]
BLUE, GREY, ORANGE = "#2166AC", "#999999", "#F1A340"
# ---- Export baseline ----
mpl.rcParams.update({"pdf.fonttype": 42, "svg.fonttype": "none"})

ALLELES = ["HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]
LABELS = [a.replace("HLA-", "").replace("*", "") for a in ALLELES]

pan = json.load(open("06_Logs/pan_adjudication_clean.json", encoding="utf-8"))
tem = json.load(open("06_Logs/temporal_holdout_clean_results.json", encoding="utf-8"))

# Canonical (fixed threshold 0.95 — no test-set F1 threshold tuning; exact Wilson 95% CIs)
c_sens = [pan[a]["canonical"]["sens"] for a in ALLELES]
c_spec = [pan[a]["canonical"]["spec"] for a in ALLELES]
c_sens_err = np.array([
    [max(0.0, pan[a]["canonical"]["sens"] - pan[a]["canonical"]["sens_ci95"][0]),
     max(0.0, pan[a]["canonical"]["sens_ci95"][1] - pan[a]["canonical"]["sens"])]
    for a in ALLELES
]).T
c_spec_err = np.array([
    [max(0.0, pan[a]["canonical"]["spec"] - pan[a]["canonical"]["spec_ci95"][0]),
     max(0.0, pan[a]["canonical"]["spec_ci95"][1] - pan[a]["canonical"]["spec"])]
    for a in ALLELES
]).T

# Non-canonical: per-allele + leak-free 5-seed weighted pan (fixed threshold 0.95)
pa, pa_err = [], []
pn, pn_err = [], []
for a in ALLELES:
    p_nc = pan[a]["noncanonical_per_allele"]
    pa.append(p_nc["sens"])
    pa_err.append([max(0.0, p_nc["sens"] - p_nc["sens_ci95"][0]), max(0.0, p_nc["sens_ci95"][1] - p_nc["sens"])])
    w5 = pan[a]["noncanonical_pan_weighted_5seed"]
    pn.append(w5["sens_mean"])
    pn_err.append(w5["sens_sd"])
pa_err = np.array(pa_err).T

# Temporal: pre2021 vs zero-contamination post2022_unseen (@0.95, exact Wilson 95% CI)
pre, pre_err, post, post_err, post_n = [], [], [], [], []
for a in ALLELES:
    r = tem[a]["0.95"]
    pre.append(r["pre_sens"])
    pre_err.append([max(0.0, r["pre_sens"] - r["pre_ci95"][0]), max(0.0, r["pre_ci95"][1] - r["pre_sens"])])
    post.append(r["post_sens"])
    post_err.append([max(0.0, r["post_sens"] - r["post_ci95"][0]), max(0.0, r["post_ci95"][1] - r["post_sens"])])
    post_n.append(r["post_n"])
pre_err = np.array(pre_err).T
post_err = np.array(post_err).T

x = np.arange(len(ALLELES)); w = 0.36
fig, axes = plt.subplots(1, 3, figsize=(146.6 / 25.4, 3.4), gridspec_kw={'wspace': 0.5})

# Panel A: canonical
ax = axes[0]
ax.bar(x - w / 2, c_sens, w, yerr=c_sens_err, error_kw=dict(lw=0.7, ecolor="black", zorder=10), color=BLUE, zorder=2, label="Sensitivity")
ax.bar(x + w / 2, c_spec, w, yerr=c_spec_err, error_kw=dict(lw=0.7, ecolor="black", zorder=10), color=GREY, zorder=2, label="Specificity")
ax.axhline(0.90, color="#BBBBBB", ls="--", lw=0.7, zorder=1)
ax.set_ylim(0, 1.06); ax.set_ylabel("Canonical (@0.95)\nsensitivity / specificity")
ax.set_xticks(x); ax.set_xticklabels(LABELS, rotation=45, ha="right", fontsize=6.5)
ax.legend(bbox_to_anchor=(0.5, -0.16), loc="upper center", ncol=2, fontsize=6.5)
ax.text(-0.18, 1.02, "A", transform=ax.transAxes, fontsize=9, fontweight="bold")

# Panel B: non-canonical per-allele vs weighted pan (5-seed mean +/- SD)
ax = axes[1]
ax.bar(x - w / 2, pa, w, yerr=pa_err, error_kw=dict(lw=0.7, ecolor="black", zorder=10), color=BLUE, zorder=2, label="Per-allele")
ax.bar(x + w / 2, pn, w, yerr=pn_err, error_kw=dict(lw=0.7, ecolor="black", zorder=10), color=ORANGE, zorder=2, label="Weighted pan")
ax.axhline(0.90, color="#BBBBBB", ls="--", lw=0.7, zorder=1)
ax.set_ylim(0, 1.06); ax.set_ylabel("Non-canonical sensitivity\n(@0.95)")
ax.set_xticks(x); ax.set_xticklabels(LABELS, rotation=45, ha="right", fontsize=6.5)
ax.legend(bbox_to_anchor=(0.5, -0.16), loc="upper center", ncol=2, fontsize=6.5)
ax.text(-0.18, 1.02, "B", transform=ax.transAxes, fontsize=9, fontweight="bold")

# Panel C: zero-contamination temporal holdout (n<30 hatched + annotated)
ax = axes[2]
ax.bar(x - w / 2, pre, w, yerr=pre_err, error_kw=dict(lw=0.7, ecolor="black", zorder=10), color=GREY, zorder=2, label="Pre-2021")
small_n = [n < 30 for n in post_n]
for i in range(len(ALLELES)):
    if small_n[i]:
        ax.bar(x[i] + w / 2, post[i], w, yerr=[[post_err[0, i]], [post_err[1, i]]], error_kw=dict(lw=0.7, ecolor="black", zorder=10),
               color=BLUE, hatch="///", edgecolor="white", linewidth=0.0, zorder=2)
        ax.text(x[i] + w / 2, post[i] + post_err[1, i] + 0.03, f"n={post_n[i]}",
                ha="center", va="bottom", fontsize=6, fontweight="bold", zorder=11)
    else:
        ax.bar(x[i] + w / 2, post[i], w, yerr=[[post_err[0, i]], [post_err[1, i]]], error_kw=dict(lw=0.7, ecolor="black", zorder=10),
               color=BLUE, zorder=2, label="Post-2022" if i == 0 else None)
handles, labels = ax.get_legend_handles_labels()
if "Post-2022" not in labels:
    ax.bar([], [], color=BLUE, label="Post-2022")
ax.axhline(0.90, color="#BBBBBB", ls="--", lw=0.7)
ax.set_ylim(0, 1.06); ax.set_ylabel("Sensitivity (@0.95)")
ax.set_xticks(x); ax.set_xticklabels(LABELS, rotation=45, ha="right", fontsize=6.5)
ax.legend(bbox_to_anchor=(0.5, -0.16), loc="upper center", ncol=2, fontsize=6.5)
ax.text(-0.18, 1.02, "C", transform=ax.transAxes, fontsize=9, fontweight="bold")

out = "06_Bioinformatics_Submission/figures/Figure2_multi_allele"
fig.savefig(f"{out}.pdf", bbox_inches="tight")
fig.savefig(f"{out}.svg", bbox_inches="tight")
fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{out}.tiff", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})

print("weighted pan 5-seed mean:", {a: round(pn[i], 3) for i, a in enumerate(ALLELES)})
print("per-allele non-canonical:", {a: round(pa[i], 3) for i, a in enumerate(ALLELES)})
print("temporal pre/post:", {a: (round(pre[i], 3), round(post[i], 3), post_n[i]) for i, a in enumerate(ALLELES)})
print(f"saved {out}.pdf/.svg/.png/.tiff")
