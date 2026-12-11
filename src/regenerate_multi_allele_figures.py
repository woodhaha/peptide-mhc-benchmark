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

# canonical (evaluate_allele.py re-run, sens/spec at best grid threshold)
CANON = {
    "HLA-A*02:01": (1.0, 0.97), "HLA-A*01:01": (1.0, 0.99), "HLA-A*03:01": (1.0, 0.97),
    "HLA-B*07:02": (1.0, 0.97), "HLA-B*44:03": (1.0, 0.99),
}

pan = json.load(open("06_Logs/pan_adjudication_results.json", encoding="utf-8"))
tem = json.load(open("06_Logs/temporal_holdout_results.json", encoding="utf-8"))


def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return h  # half-width


def pan_5seed_mean(a):
    seeds = ["pan_seed0", "pan_seed1", "pan_seed123", "pan_seed2024", "pan_seed42"]
    return float(np.mean([pan["alleles"][a]["results"][s]["0.95"]["sens"] for s in seeds]))


# non-canonical: per-allele + rebalanced pan (tp/fn from JSON for Wilson CI)
pa, pa_err = [], []
pn, pn_err = [], []
for a in ALLELES:
    r = pan["alleles"][a]["results"]
    pa_val = r["per_allele"]["0.95"]
    pa.append(pa_val["sens"]); pa_err.append(wilson(pa_val["tp"], pa_val["tp"] + pa_val["fn"]))
    # 5-seed mean sens + mean CI half-width across seeds
    sv = [r[s]["0.95"] for s in ["pan_seed0", "pan_seed1", "pan_seed123", "pan_seed2024", "pan_seed42"]]
    pn.append(float(np.mean([x["sens"] for x in sv])))
    pn_err.append(float(np.mean([wilson(x["tp"], x["tp"] + x["fn"]) for x in sv])))

# temporal: pre vs post sens@0.95 (n for Wilson CI)
pre, pre_err, post, post_err = [], [], [], []
for a in ALLELES:
    s = tem[a]
    pre.append(s["pre2021"]["sens@0.95"]); pre_err.append(wilson(round(s["pre2021"]["sens@0.95"] * s["pre2021"]["n"]), s["pre2021"]["n"]))
    if s["post2022"]["n"] > 10:
        post.append(s["post2022"]["sens@0.95"]); post_err.append(wilson(round(s["post2022"]["sens@0.95"] * s["post2022"]["n"]), s["post2022"]["n"]))
    else:
        post.append(s["post2022"]["sens@0.95"]); post_err.append(0.0)

x = np.arange(len(ALLELES)); w = 0.36
fig, axes = plt.subplots(1, 3, figsize=(146.6 / 25.4, 3.4), gridspec_kw={'wspace': 0.5})

# Panel A: canonical
ax = axes[0]
ax.bar(x - w / 2, [CANON[a][0] for a in ALLELES], w, color=BLUE, label="Sensitivity")
ax.bar(x + w / 2, [CANON[a][1] for a in ALLELES], w, color=GREY, label="Specificity")
ax.axhline(0.90, color="#BBBBBB", ls="--", lw=0.7)
ax.set_ylim(0, 1.06); ax.set_ylabel("Canonical\nsensitivity / specificity")
ax.set_xticks(x); ax.set_xticklabels(LABELS, rotation=45, ha="right", fontsize=6.5)
ax.legend(bbox_to_anchor=(0.5, -0.16), loc="upper center", ncol=2, fontsize=6.5)
ax.text(-0.18, 1.02, "A", transform=ax.transAxes, fontsize=9, fontweight="bold")

# Panel B: non-canonical per-allele vs rebalanced pan
ax = axes[1]
ax.bar(x - w / 2, pa, w, yerr=pa_err, error_kw=dict(lw=0.6), color=BLUE, label="Per-allele")
ax.bar(x + w / 2, pn, w, yerr=pn_err, error_kw=dict(lw=0.6), color=ORANGE, label="Rebalanced")
ax.axhline(0.90, color="#BBBBBB", ls="--", lw=0.7)
ax.set_ylim(0, 1.06); ax.set_ylabel("Non-canonical sensitivity\n(@0.95)")
ax.set_xticks(x); ax.set_xticklabels(LABELS, rotation=45, ha="right", fontsize=6.5)
ax.legend(bbox_to_anchor=(0.5, -0.16), loc="upper center", ncol=2, fontsize=6.5)
ax.text(-0.18, 1.02, "B", transform=ax.transAxes, fontsize=9, fontweight="bold")

# Panel C: temporal holdout (small-n post bars hatched, labelled, no interval)
ax = axes[2]
ax.bar(x - w / 2, pre, w, yerr=pre_err, error_kw=dict(lw=0.6), color=GREY, label="Pre-2021")
small_n = [tem[a]["post2022"]["n"] <= 10 for a in ALLELES]
for i in range(len(ALLELES)):
    if small_n[i]:
        ax.bar(x[i] + w / 2, post[i], w, color=BLUE, hatch="///",
               edgecolor="white", linewidth=0.0)
        ax.text(x[i] + w / 2, post[i] + 0.03, f"n={tem[ALLELES[i]]['post2022']['n']}",
                ha="center", va="bottom", fontsize=6, fontweight="bold")
    else:
        ax.bar(x[i] + w / 2, post[i], w, yerr=post_err[i], error_kw=dict(lw=0.6),
               color=BLUE, label="Post-2022" if i == 0 else None)
# ensure a plain Post-2022 legend entry exists even if allele 0 were small-n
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

print("rebalanced pan 5-seed mean:", {a: round(pan_5seed_mean(a), 3) for a in ALLELES})
print("per-allele non-canonical:", {a: pan['alleles'][a]['results']['per_allele']['0.95']['sens'] for a in ALLELES})
print("temporal pre/post:", {a: (pre[i], post[i]) for i, a in enumerate(ALLELES)})
print(f"saved {out}.pdf/.svg/.png/.tiff")
