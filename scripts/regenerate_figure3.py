#!/usr/bin/env python3
"""Regenerate Figure 3 (External HLA-A*02:01 Validation) — Scheme 3A, 3 rich panels:
  A: 6,524-peptide quantitative experimental affinity ROC (Deep FFN single 0.942, per-allele 0.945, MHCflurry 2.2.1 0.950).
  B: 5-method head-to-head grouped bars with Wilson 95% CIs (42 IEDB pos sens, 20 real IEDB neg spec, 20 homopolymer spec).
  C: 3-cohort score distribution horizontal strip plot (42 IEDB pos vs 20 real IEDB neg vs 20 homopolymers) annotating
     the sole FN (TLGIVCPIC, p9=C), the 3 real-negative FPs, and the 5 hydrophobic homopolymer FPs (poly-L/M/V/I/F).
"""
import csv, json, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import roc_curve, auc

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica"],
    "font.monospace": ["Consolas", "Courier New"],
    "font.size": 8.0,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 700,
})

BLUE, GREEN, ORANGE, RED, GREY = "#2166AC", "#1B7837", "#F1A340", "#B2182B", "#888888"


def wilson_ci(k, n, z=1.959963984540054):
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return p * 100.0, max(0.0, (p - max(0.0, center - half)) * 100.0), max(0.0, (min(1.0, center + half) - p) * 100.0)


# --- Load Panel A: 6,524 quantitative experimental affinities ---
roc_rows = list(csv.DictReader(open("06_Logs/roc_6524_scores.csv", encoding="utf-8")))
y6524 = np.array([int(r["true"]) for r in roc_rows])
s_single = np.array([float(r["deepffn_single"]) for r in roc_rows])
s_per = np.array([float(r["deepffn"]) for r in roc_rows])
s_aff = np.array([float(r["mhcflurry_affinity_nM"]) for r in roc_rows])

fpr1, tpr1, _ = roc_curve(y6524, s_single); a1 = auc(fpr1, tpr1)
fpr2, tpr2, _ = roc_curve(y6524, s_per);    a2 = auc(fpr2, tpr2)
fpr3, tpr3, _ = roc_curve(y6524, -s_aff);   a3 = auc(fpr3, tpr3)

# --- Load Panel B & C: 42 pos + 20 real IEDB neg + 20 homopolymers ---
ver = {r["peptide"]: r["status"] for r in csv.DictReader(open("02_Data/cleaned/iedb_epitope_verification.csv", encoding="utf-8-sig"))}
bench = {r["peptide"]: r for r in csv.DictReader(open("02_Data/cleaned/iedb_benchmark_results_v2.csv", encoding="utf-8-sig"))}
pos_scores = [(p, float(bench[p]["prob_SB"]) + float(bench[p]["prob_WB"]))
              for p in bench if bench[p]["true_label"] == "POS" and ver[p] == "A2-POS"]
homo_scores = [(p, float(bench[p]["prob_SB"]) + float(bench[p]["prob_WB"]))
               for p in bench if bench[p]["true_label"] == "NEG"]
real_neg_rows = list(csv.DictReader(open("02_Data/cleaned/a0201_real_negatives_scores.csv", encoding="utf-8")))
real_neg_scores = [(r["peptide"], float(r["pbind"])) for r in real_neg_rows]

# Verified exact counts for Panel B (all checked from raw checkpoints / NetMHCpan-4.1b / Anchor rule)
methods = [
    ("Deep FFN\nsingle",    41, 42, 17, 20, 15, 20),
    ("Deep FFN\nper-allele",41, 42, 18, 20, 16, 20),
    ("NMP-4.1b\nBA <2%",    36, 42, 20, 20, 18, 20),
    ("NMP-4.1b\nEL <2%",    38, 42, 20, 20, 19, 20),
    ("Anchor\nrule",        33, 42, 16, 20, 18, 20),
]

fig = plt.figure(figsize=(170 / 25.4, 148 / 25.4))
gs = fig.add_gridspec(2, 1, height_ratios=[1.12, 0.90], hspace=0.40)
gs_top = gs[0].subgridspec(1, 2, width_ratios=[1.0, 1.38], wspace=0.30)

# ================= Panel A: 6,524 ROC =================
axA = fig.add_subplot(gs_top[0])
axA.plot(fpr1, tpr1, color=BLUE, lw=1.5, label=f"Deep FFN single (AUC {a1:.3f})")
axA.plot(fpr2, tpr2, color=GREEN, lw=1.5, ls="-.", label=f"Deep FFN per-allele (AUC {a2:.3f})")
axA.plot(fpr3, tpr3, color=ORANGE, lw=1.5, label=f"MHCflurry 2.2.1 (AUC {a3:.3f})")
axA.plot([0, 1], [0, 1], color=GREY, ls="--", lw=0.8, label="Chance (AUC 0.500)")
axA.set_xlabel("False positive rate", fontsize=8.0)
axA.set_ylabel("True positive rate", fontsize=8.0)
axA.set_title("6,524 quantitative IEDB affinities", fontsize=8.0, loc="left", pad=4)
axA.set_xlim(0, 1.0); axA.set_ylim(0, 1.02)
axA.tick_params(labelsize=7.5)
axA.legend(loc="lower right", fontsize=7.2)
axA.text(-0.18, 1.08, "A", transform=axA.transAxes, fontweight="bold", fontsize=12, va="bottom")

# ================= Panel B: 5-method head-to-head grouped bars =================
axB = fig.add_subplot(gs_top[1])
x = np.arange(len(methods))
w = 0.26
s_vals, s_lo, s_hi = zip(*(wilson_ci(m[1], m[2]) for m in methods))
r_vals, r_lo, r_hi = zip(*(wilson_ci(m[3], m[4]) for m in methods))
h_vals, h_lo, h_hi = zip(*(wilson_ci(m[5], m[6]) for m in methods))

axB.bar(x - w, s_vals, w, yerr=[s_lo, s_hi], capsize=1.8, error_kw=dict(lw=0.6, zorder=10),
        color=BLUE, label="42 pos sens.")
axB.bar(x,     r_vals, w, yerr=[r_lo, r_hi], capsize=1.8, error_kw=dict(lw=0.6, zorder=10),
        color=GREEN, label="20 real-neg spec.")
axB.bar(x + w, h_vals, w, yerr=[h_lo, h_hi], capsize=1.8, error_kw=dict(lw=0.6, zorder=10),
        color=ORANGE, label="20 homo. spec.")
axB.set_xticks(x)
axB.set_xticklabels([m[0] for m in methods], fontsize=7.4)
axB.set_ylabel("Sensitivity / Specificity (%)", fontsize=8.0)
axB.set_ylim(0, 122); axB.set_yticks([0, 20, 40, 60, 80, 100])
axB.tick_params(axis="y", labelsize=7.5)
axB.legend(loc="upper center", bbox_to_anchor=(0.50, 1.01), ncol=3, fontsize=7.1,
           columnspacing=0.8, handlelength=1.0, handletextpad=0.35)
axB.set_title("Curated HLA-A*02:01 external panel (Wilson 95% CI)", fontsize=8.0, loc="left", pad=4)
axB.text(-0.14, 1.08, "B", transform=axB.transAxes, fontweight="bold", fontsize=12, va="bottom")

# ================= Panel C: 3-cohort score distribution horizontal strip plot =================
axC = fig.add_subplot(gs[1])
rng = np.random.default_rng(7)
tracks = [
    (2, "42 IEDB positives\n(41/42 TP, 97.6%)",       pos_scores,      BLUE),
    (1, "20 real IEDB negs\n(17/20 TN, 85.0%)",       real_neg_scores, GREEN),
    (0, "20 homopolymers\n(15/20 TN, 75.0%)",         homo_scores,     ORANGE),
]

axC.axvline(0.5, color=GREY, ls="--", lw=0.9, zorder=1)
axC.text(0.515, 2.38, "threshold = 0.50", ha="left", va="center", fontsize=7.2, color="#555555")

for y0, _, items, col in tracks:
    axC.axhspan(y0 - 0.34, y0 + 0.34, color="#F6F8FA", zorder=0)
    vals = np.array([v for _, v in items])
    jit = rng.uniform(-0.16, 0.16, size=len(vals))
    for idx, (pep, v) in enumerate(items):
        if pep == "TLGIVCPIC":
            jit[idx] = 0.0
    is_err = (vals < 0.5) if y0 == 2 else (vals >= 0.5)
    axC.scatter(vals[~is_err], y0 + jit[~is_err], s=22, color=col, alpha=0.82,
                edgecolors="white", linewidths=0.4, zorder=4)
    axC.scatter(vals[is_err], y0 + jit[is_err], s=30, color=RED, alpha=0.95,
                marker="D", edgecolors="white", linewidths=0.45, zorder=6)

# Clean annotations explaining the exact failure modes in §2.6
axC.annotate("Sole FN: TLGIVCPIC\n(p9=C, 0.095)",
             xy=(0.10, 2.0), xytext=(0.18, 2.05),
             fontsize=7.3, color=RED, fontweight="bold", ha="left", va="center",
             arrowprops=dict(arrowstyle="->", color=RED, lw=0.75))

axC.annotate("3 FPs: FIFLLFLTL, GASPAVSSL, QLAAGGKHL",
             xy=(0.90, 1.0), xytext=(0.53, 1.24),
             fontsize=7.2, color=RED, ha="left", va="center",
             arrowprops=dict(arrowstyle="->", color=RED, lw=0.7))

axC.annotate("5 hydrophobic FPs: poly-L/M/V/I/F",
             xy=(0.94, 0.0), xytext=(0.53, 0.25),
             fontsize=7.2, color=RED, ha="left", va="center",
             arrowprops=dict(arrowstyle="->", color=RED, lw=0.7))

axC.text(0.06, 0.22, "15 hydrophilic/charged TNs", fontsize=7.2, color="#444444", ha="left", va="center")

axC.set_yticks([t[0] for t in tracks])
axC.set_yticklabels([t[1] for t in tracks], fontsize=7.6)
axC.set_xlabel("Single-allele Deep FFN binder probability  P(SB) + P(WB)", fontsize=8.0)
axC.set_xlim(-0.03, 1.04)
axC.set_ylim(-0.46, 2.55)
axC.tick_params(axis="x", labelsize=7.5)
axC.set_title("Per-peptide score distributions across cohorts (red diamonds = errors)",
              fontsize=7.9, loc="left", pad=7)
axC.text(-0.14, 1.06, "C", transform=axC.transAxes, fontweight="bold", fontsize=12, va="bottom")

for out in ["06_Bioinformatics_Submission/figures/Figure3_iedb_benchmark.pdf",
            "06_Bioinformatics_Submission/figures/Figure3_iedb_benchmark.svg"]:
    fig.savefig(out, bbox_inches="tight", pad_inches=0.04)
fig.savefig("06_Bioinformatics_Submission/figures/Figure3_iedb_benchmark.png", bbox_inches="tight", pad_inches=0.04, dpi=300)
print("saved Figure3_iedb_benchmark (.pdf/.svg/.png)")
