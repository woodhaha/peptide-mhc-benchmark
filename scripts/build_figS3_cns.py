#!/usr/bin/env python3
"""
Build CNS-style Figure S3 (Cutpoint sensitivity, objective divergence, and calibration
provenance on the 519-peptide HLA-A*02:01 test set and 6,524 quantitative affinities)
using cns-figure-skill Mode 2 exact-mm Matplotlib vector geometry and the locked
project palette (figures_final/palette.json: sapphire_amber).

Reads strictly from verified workspace files:
  - 02_Data/raw/real_peptides.csv                (MHCflurry 2.2.1 percentile ranks)
  - 02_Data/cleaned/netmhcpan_results.csv        (DTU web NetMHCpan-4.1 ranks)
  - 02_Data/cleaned/netmhcpan42_comparison.json  (standalone 4.1b & 4.2f BA/EL metrics)

Outputs canonical bundle in figures_final/Fig4/Extended_Data/ (paired with Fig4)
and figures_final/FigS3/Main.{pdf,svg,png} + Source_Data/ + FIGURE_LEGENDS.md + README.md.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

SKILL_SCRIPTS = Path(r"C:\Users\woodh\.claude\skills\cns-figure-skill\scripts")
if str(SKILL_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKILL_SCRIPTS))

import cns_fig1_kit as fig1_kit  # noqa: E402
import cns_figure_kit as cns  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FINAL_DIR = ROOT / "figures_final"


def load_verified_data() -> dict:
    real = {}
    with (ROOT / "02_Data/raw/real_peptides.csv").open(encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            if r["data_type"] != "train":
                real[r["peptide"].strip()] = float(r["pct_rank"])
    net = {}
    with (ROOT / "02_Data/cleaned/netmhcpan_results.csv").open(encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            net[r["peptide"].strip()] = float(r["netmhcpan_rank"])
    peps = sorted(set(real) & set(net))
    mr = np.maximum(np.array([real[p] for p in peps], dtype=float), 0.01)
    nr = np.maximum(np.array([net[p] for p in peps], dtype=float), 0.01)
    rho_ab = float(spearmanr(mr, nr)[0])

    bins = [0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0]
    xc, yc, yq25, yq75, counts = [], [], [], [], []
    for i in range(len(bins) - 1):
        lo, hi = bins[i], bins[i + 1]
        m = (mr >= lo) & (mr < hi)
        if int(m.sum()) < 3:
            continue
        xc.append(float(np.sqrt(lo * hi)))
        yc.append(float(np.median(nr[m])))
        yq25.append(float(np.percentile(nr[m], 25)))
        yq75.append(float(np.percentile(nr[m], 75)))
        counts.append(int(m.sum()))

    cmp_all = json.loads((ROOT / "02_Data/cleaned/netmhcpan42_comparison.json").read_text(encoding="utf-8"))
    return {
        "n_519": len(peps),
        "mr": mr,
        "nr": nr,
        "rho_ab": rho_ab,
        "xc": np.array(xc),
        "yc": np.array(yc),
        "yq25": np.array(yq25),
        "yq75": np.array(yq75),
        "counts": counts,
        "cmp519": cmp_all["519"],
        "cmp6524": cmp_all["6524"],
    }


def write_source_data(fig_dir: Path, data: dict) -> None:
    sdir = fig_dir / "Source_Data"
    sdir.mkdir(parents=True, exist_ok=True)

    with (sdir / "figs3_a_rank_bins.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["mhcflurry_bin_geom_center", "netmhcpan_median", "netmhcpan_q25", "netmhcpan_q75", "n_peptides"])
        for x, y, q1, q3, n in zip(data["xc"], data["yc"], data["yq25"], data["yq75"], data["counts"]):
            w.writerow([round(float(x), 4), round(float(y), 4), round(float(q1), 4), round(float(q3), 4), int(n)])

    cmp519 = data["cmp519"]
    conds = [
        ("4.1b BA", cmp519["nmp41"]["BA_Rank"]),
        ("4.1b EL", cmp519["nmp41"]["EL_Rank"]),
        ("4.2f BA", cmp519["nmp42"]["BA_Rank"]),
        ("4.2f EL", cmp519["nmp42"]["EL_Rank"]),
    ]
    with (sdir / "figs3_bc_standalone_519.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["condition", "spearman_rho", "default_3class_agree_pct", "aligned_3class_agree_pct", "aligned_threshold_pct"])
        for lbl, d in conds:
            w.writerow([lbl, d["spearman_vs_mhcflurry221"], d["3class_agreement_pct"], d["best_aligned_agreement_pct"], d["best_aligned_threshold_pct"]])

    cmp6524 = data["cmp6524"]
    with (sdir / "figs3_d_auc_6524.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["version", "auc_ba", "auc_el", "delta_ba_minus_el", "n_peptides"])
        for ver, key in (("NetMHCpan 4.1b", "nmp41"), ("NetMHCpan 4.2f", "nmp42")):
            d = cmp6524[key]
            w.writerow([ver, d["AUC_BA"], d["AUC_EL"], round(d["AUC_BA"] - d["AUC_EL"], 4), d["n"]])

    cns.write_source_data_index(
        fig_dir,
        [
            {
                "panel": "A",
                "file": "figs3_a_rank_bins.csv",
                "description": "Log-binned NetMHCpan vs MHCflurry percentile-rank median and IQR across n=519 HLA-A*02:01 test peptides.",
                "columns": "mhcflurry_bin_geom_center,netmhcpan_median,netmhcpan_q25,netmhcpan_q75,n_peptides",
            },
            {
                "panel": "B-C",
                "file": "figs3_bc_standalone_519.csv",
                "description": "Standalone NetMHCpan-4.1b/4.2f BA_Rank and EL_Rank Spearman rho, default (<2%) and cutpoint-aligned 3-class agreement vs MHCflurry 2.2.1 (n=519).",
                "columns": "condition,spearman_rho,default_3class_agree_pct,aligned_3class_agree_pct,aligned_threshold_pct",
            },
            {
                "panel": "D",
                "file": "figs3_d_auc_6524.csv",
                "description": "BA_Rank vs EL_Rank ROC AUC on 6,524 quantitative HLA-A*02:01 IEDB affinities for NetMHCpan-4.1b and 4.2f.",
                "columns": "version,auc_ba,auc_el,delta_ba_minus_el,n_peptides",
            },
        ],
    )
    cns.verify_source_data_index(fig_dir)


def build_figure(data: dict, pal: dict) -> plt.Figure:
    # Exact Cell double-column width (174 mm), uppercase A-D (Cell/Science & GPB).
    # Every text span >= 7.2 pt -> >= 6.07 pt printed at conservative 146.6 mm GPB width.
    W_MM, H_MM = 174.0, 140.0
    fig = cns.make_mm_figure(width_mm=W_MM, height_mm=H_MM, journal="cell")

    SAPPHIRE = pal["primary"]       # #1F629D
    AMBER = pal["secondary"]        # #D97B1D
    EMERALD = pal["accent"]         # #2E8B57
    PLUM = "#8E4478"                # Decoupled hue for EL_Rank in Panel D
    CRIMSON = pal["negative"]       # #B63A3A
    SLATE = "#94A0AC"
    INK = pal["ink"]                # #1D242B
    GRID = pal["grid"]              # #E8EDF2
    MUTED_TEXT = "#52606D"

    FS_PANEL = 10.5
    FS_TITLE = 8.2
    FS_AXIS = 7.6
    FS_TICK = 7.2
    FS_VAL = 7.2

    LEFT_L, WIDTH_L = 17.0, 66.0    # right = 83.0
    LEFT_R, WIDTH_R = 105.5, 66.0   # right = 171.5
    BOT_TOP, H_TOP = 84.5, 45.5     # top = 130.0
    BOT_LOW, H_LOW = 16.5, 46.5     # top = 63.0

    # =========================================================================
    # PANEL A — Log-log rank-rank calibration curve + underlying 519-peptide cloud
    # =========================================================================
    axA = cns.ax_mm(fig, LEFT_L, BOT_TOP, WIDTH_L, H_TOP, spines=("bottom", "left"))
    cns.panel_label(fig, "A", x_mm=2.0, y_mm=137.5, journal="cell", size=FS_PANEL)
    cns.text_mm(fig, 9.0, 133.3, f"Rank\u2013rank calibration (n = {data['n_519']})", size=FS_TITLE, weight="bold", color=INK)

    axA.grid(True, which="major", color=GRID, linewidth=0.45, zorder=0)
    axA.set_axisbelow(True)

    # Underlying individual test peptides (honest raw distribution layer)
    axA.scatter(
        data["mr"], data["nr"],
        s=7.0, facecolor="#9BB2C9", edgecolor="none", alpha=0.25, zorder=1,
    )
    # Identity diagonal y = x
    xs = np.logspace(-2, 2, 50)
    axA.plot(xs, xs, color="#7B8794", ls=(0, (3, 2)), lw=0.85, label="y = x", zorder=2)

    # Binned IQR ribbon + median curve
    axA.fill_between(data["xc"], data["yq25"], data["yq75"], color=SAPPHIRE, alpha=0.16, edgecolor="none", zorder=2)
    axA.plot(
        data["xc"], data["yc"],
        color=SAPPHIRE, lw=1.6, marker="o", markersize=4.6,
        markerfacecolor=SAPPHIRE, markeredgecolor="#FFFFFF", markeredgewidth=0.55,
        label=f"Median (IQR), \u03c1 = {data['rho_ab']:.3f}", zorder=4,
    )

    # L-shaped ~4x offset guide stopping cleanly at (2%, 8%)
    axA.plot([2.0, 2.0], [0.006, 8.0], color=AMBER, ls=":", lw=1.0, zorder=3)
    axA.plot([0.006, 2.0], [8.0, 8.0], color=AMBER, ls=":", lw=1.0, zorder=3)
    axA.scatter([2.0], [8.0], s=36, facecolor=CRIMSON, edgecolor="#FFFFFF", linewidth=0.7, zorder=5)
    axA.annotate(
        "MHCflurry 2% \u2192\nNetMHCpan ~8% (~4\u00d7)",
        xy=(2.0, 8.0), xytext=(2.55, 0.042),
        fontsize=FS_VAL, fontweight="bold", color=CRIMSON, ha="left", va="center",
        arrowprops=dict(arrowstyle="-|>", color=CRIMSON, lw=0.8, shrinkA=1, shrinkB=4.5),
        bbox=dict(facecolor="#FFFFFF", edgecolor="none", pad=0.5),
        zorder=6,
    )

    axA.set_xscale("log")
    axA.set_yscale("log")
    axA.set_xlim(0.006, 120)
    axA.set_ylim(0.006, 120)
    ticks_log = [0.01, 0.1, 1, 10, 100]
    tick_lbls = ["0.01", "0.1", "1", "10", "100"]
    axA.set_xticks(ticks_log); axA.set_xticklabels(tick_lbls, fontsize=FS_TICK)
    axA.set_yticks(ticks_log); axA.set_yticklabels(tick_lbls, fontsize=FS_TICK)
    axA.minorticks_off()
    axA.set_xlabel("MHCflurry percentile rank (%)", fontsize=FS_AXIS, labelpad=3.0)
    axA.set_ylabel("NetMHCpan percentile rank (%)", fontsize=FS_AXIS, labelpad=3.0)
    axA.legend(loc="upper left", frameon=True, facecolor="#FFFFFF", framealpha=0.88, edgecolor="none", fontsize=FS_TICK, handlelength=1.4, handletextpad=0.4, borderpad=0.2)

    # =========================================================================
    # PANEL B — Spearman rank correlation vs 3-class hard-label agreement (n = 519)
    # =========================================================================
    axB = cns.ax_mm(fig, LEFT_R, BOT_TOP, WIDTH_R, H_TOP, spines=("bottom", "left"))
    cns.panel_label(fig, "B", x_mm=90.5, y_mm=137.5, journal="cell", size=FS_PANEL)
    cns.text_mm(fig, 97.5, 133.3, "Ranking vs. hard-label agreement", size=FS_TITLE, weight="bold", color=INK)

    cmp519 = data["cmp519"]
    conds = [
        ("4.1b\nBA", cmp519["nmp41"]["BA_Rank"]),
        ("4.1b\nEL", cmp519["nmp41"]["EL_Rank"]),
        ("4.2f\nBA", cmp519["nmp42"]["BA_Rank"]),
        ("4.2f\nEL", cmp519["nmp42"]["EL_Rank"]),
    ]
    labels_b = [c[0] for c in conds]
    rho_pct = [c[1]["spearman_vs_mhcflurry221"] * 100.0 for c in conds]
    agree_pct = [c[1]["3class_agreement_pct"] for c in conds]

    axB.yaxis.grid(True, color=GRID, linewidth=0.5, zorder=0)
    axB.set_axisbelow(True)
    x = np.arange(len(conds))
    w = 0.35
    axB.bar(x - w / 2 - 0.02, rho_pct, w, color=SAPPHIRE, alpha=0.92, label="Spearman \u03c1 (\u00d7100)", zorder=2)
    axB.bar(x + w / 2 + 0.02, agree_pct, w, color=AMBER, alpha=0.92, label="3-class agreement (%)", zorder=2)

    val_mask = dict(facecolor="#FFFFFF", edgecolor="none", pad=0.35)
    for i in range(len(conds)):
        axB.text(x[i] - w / 2 - 0.02, rho_pct[i] + 2.0, f"{rho_pct[i]:.1f}", ha="center", va="bottom", fontsize=FS_VAL, fontweight="bold", color=SAPPHIRE, bbox=val_mask, zorder=5)
        axB.text(x[i] + w / 2 + 0.02, agree_pct[i] + 2.0, f"{agree_pct[i]:.1f}", ha="center", va="bottom", fontsize=FS_VAL, fontweight="bold", color="#9E530B", bbox=val_mask, zorder=5)

    axB.set_xticks(x)
    axB.set_xticklabels(labels_b, fontsize=FS_TICK)
    axB.tick_params(axis="x", length=0, pad=3.5)
    axB.set_ylim(0, 122)
    axB.set_yticks([0, 20, 40, 60, 80, 100])
    axB.spines["left"].set_bounds(0, 100)
    axB.tick_params(axis="y", labelsize=FS_TICK)
    axB.set_ylabel("vs. MHCflurry 2.2.1 (%)", fontsize=FS_AXIS, labelpad=3.0)
    axB.yaxis.set_label_coords(-0.145, 50.0 / 122.0)
    axB.legend(loc="upper center", bbox_to_anchor=(0.50, 1.03), ncol=2, frameon=False, fontsize=FS_TICK, handlelength=1.0, handletextpad=0.35, columnspacing=0.8)

    # =========================================================================
    # PANEL C — Binary cutpoint alignment recovery (n = 519)
    # =========================================================================
    axC = cns.ax_mm(fig, LEFT_L, BOT_LOW, WIDTH_L, H_LOW, spines=("bottom", "left"))
    cns.panel_label(fig, "C", x_mm=2.0, y_mm=70.5, journal="cell", size=FS_PANEL)
    cns.text_mm(fig, 9.0, 66.3, "Binary cutpoint alignment (n = 519)", size=FS_TITLE, weight="bold", color=INK)

    default_pct = [c[1]["binary_agreement_vs_mhcflurry2pct_pct"] for c in conds]
    aligned_pct = [c[1]["best_aligned_agreement_pct"] for c in conds]
    thr_pct = [c[1]["best_aligned_threshold_pct"] for c in conds]

    axC.yaxis.grid(True, color=GRID, linewidth=0.5, zorder=0)
    axC.set_axisbelow(True)
    axC.bar(x - w / 2 - 0.02, default_pct, w, color=SLATE, alpha=0.90, label="Default (fixed <2%)", zorder=2)
    axC.bar(x + w / 2 + 0.02, aligned_pct, w, color=EMERALD, alpha=0.92, label="Cutpoint-aligned", zorder=2)

    for i in range(len(conds)):
        axC.text(x[i] - w / 2 - 0.02, default_pct[i] + 2.0, f"{default_pct[i]:.1f}", ha="center", va="bottom", fontsize=FS_VAL, color=MUTED_TEXT, bbox=val_mask, zorder=5)
        axC.text(x[i] + w / 2 + 0.02, aligned_pct[i] + 2.0, f"{aligned_pct[i]:.1f}", ha="center", va="bottom", fontsize=FS_VAL, fontweight="bold", color="#1E6B42", bbox=val_mask, zorder=5)

    axC.set_xticks(x)
    axC.set_xticklabels([f"{lb}\n@{t:.1f}%" for lb, t in zip(labels_b, thr_pct)], fontsize=FS_TICK)
    axC.tick_params(axis="x", length=0, pad=3.5)
    axC.set_ylim(0, 122)
    axC.set_yticks([0, 20, 40, 60, 80, 100])
    axC.spines["left"].set_bounds(0, 100)
    axC.tick_params(axis="y", labelsize=FS_TICK)
    axC.set_ylabel("Binary binder agreement (%)", fontsize=FS_AXIS, labelpad=3.0)
    axC.yaxis.set_label_coords(-0.155, 50.0 / 122.0)
    axC.legend(loc="upper center", bbox_to_anchor=(0.50, 1.03), ncol=2, frameon=False, fontsize=FS_TICK, handlelength=1.0, handletextpad=0.35, columnspacing=0.9)

    # =========================================================================
    # PANEL D — BA_Rank vs EL_Rank ROC AUC on 6,524 quantitative affinities
    # Explicit zoomed axis break (0.0 // 0.88-1.00) with Δ callouts & 1.00 cap
    # =========================================================================
    axD = cns.ax_mm(fig, LEFT_R, BOT_LOW, WIDTH_R, H_LOW, spines=("bottom", "left"))
    cns.panel_label(fig, "D", x_mm=90.5, y_mm=70.5, journal="cell", size=FS_PANEL)
    cns.text_mm(fig, 97.5, 66.3, "BA vs. EL affinity AUC (n = 6,524)", size=FS_TITLE, weight="bold", color=INK)

    cmp6524 = data["cmp6524"]
    ba_auc = [cmp6524["nmp41"]["AUC_BA"], cmp6524["nmp42"]["AUC_BA"]]
    el_auc = [cmp6524["nmp41"]["AUC_EL"], cmp6524["nmp42"]["AUC_EL"]]
    xd = np.arange(2)
    wd = 0.30

    axD.yaxis.grid(True, color=GRID, linewidth=0.5, zorder=0)
    axD.set_axisbelow(True)
    cns.add_reference_line(axD, 1.00, orientation="horizontal", color="#B8C2CC", lw=0.6, ls=(0, (3, 2)), zorder=1)

    axD.bar(xd - wd / 2 - 0.02, ba_auc, wd, color=SAPPHIRE, alpha=0.92, label="BA_Rank", zorder=2)
    axD.bar(xd + wd / 2 + 0.02, el_auc, wd, color=PLUM, alpha=0.90, label="EL_Rank", zorder=2)

    for i in range(2):
        axD.text(xd[i] - wd / 2 - 0.02, ba_auc[i] + 0.0035, f"{ba_auc[i]:.3f}", ha="center", va="bottom", fontsize=FS_VAL, fontweight="bold", color=SAPPHIRE)
        axD.text(xd[i] + wd / 2 + 0.02, el_auc[i] + 0.0035, f"{el_auc[i]:.3f}", ha="center", va="bottom", fontsize=FS_VAL, fontweight="bold", color=PLUM)
        # Compact delta bracket highlighting BA advantage
        d_auc = ba_auc[i] - el_auc[i]
        yb = 0.985
        axD.plot([xd[i] - wd / 2 - 0.02, xd[i] - wd / 2 - 0.02, xd[i] + wd / 2 + 0.02, xd[i] + wd / 2 + 0.02],
                 [yb - 0.004, yb, yb, yb - 0.004], color=INK, lw=0.65)
        axD.text(xd[i], yb + 0.0025, f"\u0394 = +{d_auc:.3f}", ha="center", va="bottom", fontsize=FS_VAL, fontweight="bold", color=INK)

    axD.set_xlim(-0.55, 1.55)
    axD.set_xticks(xd)
    axD.set_xticklabels(["NetMHCpan\n4.1b", "NetMHCpan\n4.2f"], fontsize=FS_TICK)
    axD.tick_params(axis="x", length=0, pad=3.5)
    axD.set_ylim(0.862, 1.022)
    axD.set_yticks([0.88, 0.91, 0.94, 0.97, 1.00])
    axD.set_yticklabels(["0.88", "0.91", "0.94", "0.97", "1.00"], fontsize=FS_TICK)
    axD.spines["left"].set_bounds(0.862, 1.00)
    axD.tick_params(axis="y", labelsize=FS_TICK)
    axD.set_ylabel("ROC AUC (zoomed 0.88\u20131.00)", fontsize=FS_AXIS, labelpad=3.0)
    axD.yaxis.set_label_coords(-0.165, (0.94 - 0.862) / (1.022 - 0.862))

    # Clean axis-break gap + diagonal slash ticks strictly below 0.88 on the left spine
    axD.plot([0.0, 0.0], [0.032, 0.072], transform=axD.transAxes, color="#FFFFFF", lw=2.4, clip_on=False, zorder=5)
    d_x, d_y = 0.017, 0.019
    for y_off in (0.035, 0.068):
        axD.plot([-d_x, d_x], [y_off - d_y, y_off + d_y], transform=axD.transAxes, color="#2F3A44", lw=0.75, clip_on=False, zorder=6)

    axD.legend(loc="upper center", bbox_to_anchor=(0.50, 1.03), ncol=2, frameon=False, fontsize=FS_TICK, handlelength=1.0, handletextpad=0.35, columnspacing=1.2)

    return fig


def write_docs(fig_dir: Path, data: dict) -> dict:
    legend_text = (
        "# Figure S3 Legend\n\n"
        "## Figure S3. Cutpoint sensitivity, objective divergence, and calibration provenance\n\n"
        f"**A**, Log\u2013log rank\u2013rank calibration curve between MHCflurry 2.2.1 and DTU web NetMHCpan-4.1 across "
        f"*n* = {data['n_519']} balanced HLA-A*02:01 test peptides (Spearman \u03c1 = {data['rho_ab']:.3f}). Light blue dots "
        "show individual peptides, blue line and shading denote log-binned median and interquartile range (IQR), dashed "
        "diagonal marks *y* = *x*, and dotted amber guides highlight the ~4-fold offset (MHCflurry 2% \u2248 NetMHCpan ~8%). "
        "**B**, Spearman rank correlation (\u03c1 \u00d7 100, blue) versus default three-class hard-label agreement (%, amber) "
        "against MHCflurry 2.2.1 across standalone NetMHCpan-4.1b and 4.2f BA_Rank and EL_Rank (*n* = 519), exposing "
        "high ranking concordance (87.7\u201395.6) despite low default agreement (52.2\u201357.6%). "
        "**C**, Paired binary binder agreement (vs. MHCflurry 2.2.1 <2%) before (default fixed <2%, slate; 65.3\u201371.9%) "
        "and after per-condition cutpoint alignment (green; optimal thresholds annotated beneath each condition), "
        "restoring binary agreement to 94.8\u201397.7%. "
        "**D**, BA_Rank (blue) versus EL_Rank (plum) ROC AUC on 6,524 quantitative HLA-A*02:01 IEDB affinities "
        "(3,438 binders \u2264 500 nM, 3,086 non-binders \u2265 5,000 nM; zoomed 0.88\u20131.00 axis marked with break ticks), "
        "showing BA_Rank consistently outperforms EL_Rank (4.1b: 0.9597 vs. 0.9373, \u0394 = +0.022; 4.2f: 0.9615 vs. 0.9299, \u0394 = +0.032). All panels are descriptive.\n"
    )
    legend_path = fig_dir / "FIGURE_LEGENDS.md"
    legend_path.write_text(legend_text, encoding="utf-8")
    leg_audit = cns.check_legend_completeness(legend_path, descriptive_only=True)

    readme_text = cns.format_fig_readme(
        fig_id="FigS3",
        title="Cutpoint sensitivity, objective divergence, and calibration provenance",
        question_and_claim=(
            "Standalone NetMHCpan-4.1b and 4.2f reproduce the ~4-fold percentile-cutpoint offset against MHCflurry 2.2.1: "
            "high rank correlation (rho = 0.88-0.96) yields only 52.2-57.6% default 3-class agreement, which cutpoint "
            "alignment restores to 94.8-97.7%; on 6,524 quantitative affinities, BA_Rank outperforms EL_Rank by +0.022-0.032 AUC."
        ),
        setup_and_samples=(
            "Panels A-C evaluate n = 519 balanced HLA-A*02:01 test peptides across MHCflurry 2.2.1, DTU web NetMHCpan-4.1, "
            "and standalone NetMHCpan-4.1b/4.2f (BA_Rank and EL_Rank). Panel D evaluates 6,524 quantitative HLA-A*02:01 IEDB "
            "9-mers (3,438 binders <= 500 nM vs 3,086 non-binders >= 5,000 nM)."
        ),
        panel_rows=[
            {"panel": "A", "task": "Rank-rank calibration (n=519)", "values": "Spearman rho = 0.956; MHCflurry 2% -> NetMHCpan ~8%", "takeaway": "Monotonic ~4-fold upward shift above y = x across the entire dynamic range."},
            {"panel": "B", "task": "Rank rho vs 3-class agreement (n=519)", "values": "rho 87.7-95.6 vs default agreement 52.2-57.6%", "takeaway": "Fixed <2% thresholds mask high ranking concordance."},
            {"panel": "C", "task": "Default vs cutpoint-aligned binary (n=519)", "values": "65.3-71.9% -> 94.8-97.7% at 10.2-15.8%", "takeaway": "Per-condition threshold alignment eliminates almost all apparent binary disagreement."},
            {"panel": "D", "task": "BA_Rank vs EL_Rank ROC AUC (n=6,524)", "values": "4.1b: 0.960 vs 0.937 (+0.022); 4.2f: 0.962 vs 0.930 (+0.032)", "takeaway": "Binding-affinity heads consistently outperform eluted-ligand heads on quantitative affinity benchmarks."},
        ],
        claim_guardrails=[
            "Panel D uses an explicitly marked zoomed y-axis (0.88-1.00) with break ticks; report exact Delta AUC (+0.022 / +0.032) rather than visual bar ratios.",
        ],
    )
    (fig_dir / "README.md").write_text(readme_text, encoding="utf-8")
    return leg_audit


def main() -> None:
    data = load_verified_data()
    snap = cns.snapshot_untouched_figures(FINAL_DIR, exclude_figs=["FigS3", "Fig4"])
    pal = cns.ensure_project_palette(ROOT, default_preset="sapphire_amber", discipline="bio-med")
    fig_dir = cns.ensure_fig_bundle(FINAL_DIR, "FigS3")
    write_source_data(fig_dir, data)

    fig = build_figure(data, pal)
    sig = cns.plotted_data_signature(fig)
    audit = cns.export_and_audit(
        fig,
        fig_dir / "Main",
        dpi=300,
        strict=True,
        expected_data_sig=sig,
        max_canvas_chars=48,
    )
    # Also mirror into Fig4/Extended_Data/ED03_calibration per CNS schema
    ed_dir = FINAL_DIR / "Fig4" / "Extended_Data"
    ed_dir.mkdir(parents=True, exist_ok=True)
    for ext in (".pdf", ".svg", ".png"):
        src = (fig_dir / "Main").with_suffix(ext)
        dst = (ed_dir / "ED03_calibration").with_suffix(ext)
        dst.write_bytes(src.read_bytes())
    plt.close(fig)

    pdf_print = fig1_kit.audit_pdf_print(fig_dir / "Main.pdf", expected_width_mm=174.0)
    leg_audit = write_docs(fig_dir, data)
    cns.cleanup_scratch_files(fig_dir)
    cns.verify_untouched_figures(FINAL_DIR, snap)

    print("Locked palette:", pal.get("name"))
    print("Export audit ok:", audit["ok"], "| pymupdf:", audit.get("pymupdf_available"))
    print("Fonts used:", audit.get("fonts_used"))
    print("Fallback fonts:", audit.get("fallback_fonts"))
    print("Outside text:", audit.get("outside_text"))
    print("Overlaps:", audit.get("overlaps"))
    print("Crowded labels:", audit.get("crowded_labels"))
    print("Unicode issues:", audit.get("unicode_issues"))
    print("Dead margins (mm):", audit.get("dead_margins_mm"))
    print("Audit warnings:", audit.get("warnings"))
    print("Print audit:", {k: pdf_print.get(k) for k in ("ok", "type3_fonts", "line_through_text", "warnings")})
    print("Legend audit:", leg_audit)


if __name__ == "__main__":
    main()
