#!/usr/bin/env python3
"""Generate publication-grade GPB Figure 5 and Supplementary Figure S4 at exact print dimensions.

Designed directly at ~180 mm width so printed font sizes at COLUMN_MM = 146.6 mm remain >= 6.0 pt
(passing scripts/audit_gpb_figures.py with 0 FAIL / 0 warn):
  - Figure5_sequence_motif_rules.{pdf,svg,png}: 2x2 HLA-A*02:01 Pos/Neg/Pred SeqLogo, 20x9 log2(OR)+DMS
    heatmap, (P2, P9) experimental-vs-model matrix, and 7 concrete Pos/Neg/FP/FN/Mutant attribution strips.
  - FigureS4_five_allele_seqlogos.{pdf,svg,png}: 5-allele x 3-stratum SeqLogo atlas
    (A: Canonical MS Pos, B: Model-Recovered Non-Canon, C: Model-Missed Non-Canon).
"""
import csv, json, sys
from collections import Counter
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.textpath import TextPath
from matplotlib.patches import PathPatch, Rectangle, Patch
from matplotlib.transforms import Affine2D
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from pmhcbenchmark.numpy_model import load_numpy_models

OUT_FIGS = ROOT / "06_Bioinformatics_Submission/figures"
OUT_EXTRA = ROOT / "04_Manuscript/figures_extra"
OUT_EXTRA.mkdir(parents=True, exist_ok=True)

# Print-safe styling: authored width ~180 mm -> scale ~0.81 at 146.6 mm column, so >=7.6 pt prints >=6.15 pt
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
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 700,
})

AA_GROUPS = [
    ("Hydrophobic", "LMIVA", "#2166AC"),
    ("Aromatic",    "FYW",   "#1B7837"),
    ("Polar",       "STNQC", "#E66101"),
    ("Positive",    "KRH",   "#762A83"),
    ("Negative",    "DE",    "#B2182B"),
    ("Special",     "GP",    "#555555"),
]
AA_ORDERED = "".join(aas for _, aas, _ in AA_GROUPS)
AA_COLOR = {aa: col for _, aas, col in AA_GROUPS for aa in aas}
AA_STD = list("ARNDCQEGHILKMFPSTWYV")

ALLELES = [
    ("HLA-A*02:01", "HLA-A_0201"),
    ("HLA-A*01:01", "HLA-A_0101"),
    ("HLA-A*03:01", "HLA-A_0301"),
    ("HLA-B*07:02", "HLA-B_0702"),
    ("HLA-B*44:03", "HLA-B_4403"),
]


def is_canon(allele: str, pep: str) -> bool:
    p2, p3, p9 = pep[1], pep[2], pep[8]
    if allele == "HLA-A*02:01": return (p2 in "LMIVAT") and (p9 in "LVIM")
    if allele == "HLA-A*01:01": return ((p2 in "TS") or (p3 in "DE")) and (p9 in "YF")
    if allele == "HLA-A*03:01": return (p2 in "LVIMTAS") and (p9 in "KRYH")
    if allele == "HLA-B*07:02": return (p2 == "P") and (p9 in "LIMFV")
    if allele == "HLA-B*44:03": return (p2 in "ED") and (p9 in "FWYLIMV")
    raise ValueError(allele)


def compute_ic_matrix(peptides):
    n = len(peptides)
    if n == 0:
        return np.zeros((9, 20))
    counts = np.zeros((9, 20), dtype=float)
    aa2i = {a: i for i, a in enumerate(AA_STD)}
    for p in peptides:
        if len(p) == 9:
            for pos, ch in enumerate(p):
                if ch in aa2i:
                    counts[pos, aa2i[ch]] += 1
    probs = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        H = -np.nansum(np.where(probs > 0, probs * np.log2(probs), 0.0), axis=1)
    en = 19.0 / (2.0 * np.log(2.0) * max(n, 1))
    R = np.maximum(0.0, np.log2(20.0) - H - en)
    return probs * R[:, None]


def draw_seqlogo(ax, peptides, ymax=None, title="", ylabel="Bits", tick_fs=7.6, title_fs=7.8,
                 show_xticks=True, highlight_pos=(), yticks=None, min_glyph=0.015,
                 glyph_lw=0.35, glyph_gap=0.0, grid=False, callout=None, callout_fs=7.3):
    n = len(peptides)
    use_freq = 0 < n < 15
    if use_freq:
        counts = np.zeros((9, 20), dtype=float)
        aa2i = {a: i for i, a in enumerate(AA_STD)}
        for p in peptides:
            if len(p) == 9:
                for pos, ch in enumerate(p):
                    if ch in aa2i:
                        counts[pos, aa2i[ch]] += 1
        ic = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1.0)
    else:
        ic = compute_ic_matrix(peptides)
    for hp in highlight_pos:
        ax.axvspan(hp - 0.48, hp + 0.48, color="#EEF2F8", zorder=0)
    if grid:
        ax.grid(axis="y", ls=":", lw=0.45, color="#CCCCCC", alpha=0.8, zorder=0)
        ax.set_axisbelow(True)
    fp = FontProperties(family="Arial", weight="bold")
    fp_i = FontProperties(family="DejaVu Serif", weight="bold")  # serif I so stretched glyph never looks like a solid bar
    for pos in range(9):
        heights = [(ic[pos, i], AA_STD[i]) for i in range(20) if ic[pos, i] > min_glyph]
        heights.sort(key=lambda t: t[0])
        y = 0.0
        for h, ch in heights:
            tp = TextPath((0, 0), ch, size=1.0, prop=(fp_i if ch == "I" else fp))
            bb = tp.get_extents()
            if bb.width <= 0 or bb.height <= 0:
                continue
            draw_h = max(h - glyph_gap, h * 0.88) if glyph_gap > 0 else h
            w_target = 0.62 if ch == "I" else 0.80
            sx = w_target / bb.width
            sy = draw_h / bb.height
            trans = (
                Affine2D()
                .translate(-bb.x0, -bb.y0)
                .scale(sx, sy)
                .translate(pos + 1 - w_target * 0.5, y + (h - draw_h) * 0.5)
                + ax.transData
            )
            ax.add_patch(PathPatch(tp, facecolor=AA_COLOR[ch], edgecolor="white",
                                   linewidth=glyph_lw, zorder=3, transform=trans))
            y += h
    top = 1.12 if use_freq else (ymax if ymax is not None else max(2.2, float(ic.sum(axis=1).max()) * 1.12))
    ax.set_xlim(0.4, 9.6)
    ax.set_ylim(0, top)
    ax.set_xticks(range(1, 10))
    ax.set_xticklabels([f"P{i}" for i in range(1, 10)] if show_xticks else [""] * 9, fontsize=tick_fs)
    if yticks is not None and not use_freq:
        ax.set_yticks(yticks)
    ax.tick_params(axis="y", labelsize=tick_fs)
    if ylabel:
        ax.set_ylabel("Freq" if use_freq else ylabel, fontsize=tick_fs)
    if title:
        ax.set_title(f"{title} [freq]" if use_freq else title, fontsize=title_fs, loc="left", pad=2.5)
    if callout:
        ax.text(5.5, top * 0.93, callout, ha="center", va="top", fontsize=callout_fs,
                family="monospace", color="#222222", zorder=5,
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#D0D7DE", lw=0.5, alpha=0.94))


def leave_one_pos_attribution(model, peptide):
    base = float(model.score([peptide])[0])
    contribs = []
    for pos in range(9):
        muts = [peptide[:pos] + a + peptide[pos + 1:] for a in AA_STD]
        contribs.append(base - float(model.score(muts).mean()))
    return base, contribs


def save_all(fig, stem):
    for d in (OUT_FIGS, OUT_EXTRA):
        fig.savefig(d / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.04)
        fig.savefig(d / f"{stem}.svg", bbox_inches="tight", pad_inches=0.04)
        fig.savefig(d / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.04)
    print(f"Saved {stem} (.pdf/.svg/.png)")


def main():
    models = load_numpy_models()
    m_a2 = models["HLA-A*02:01"]

    rows = list(csv.DictReader((ROOT / "06_Logs/roc_6524_scores.csv").open(encoding="utf-8")))
    pos_peps = [r["peptide"] for r in rows if int(r["true"]) == 1]
    neg_peps = [r["peptide"] for r in rows if int(r["true"]) == 0]
    pred_pos_peps = [r["peptide"] for r in rows if float(r["deepffn"]) >= 0.5]
    fp_rows = sorted([r for r in rows if int(r["true"]) == 0 and float(r["deepffn"]) >= 0.5],
                     key=lambda r: float(r["deepffn"]), reverse=True)

    # 20x9 Experimental log2(OR) & Deep FFN DMS
    n_pos, n_neg = len(pos_peps), len(neg_peps)
    log2_or = np.zeros((20, 9))
    for pos in range(9):
        pc = Counter(p[pos] for p in pos_peps)
        nc = Counter(p[pos] for p in neg_peps)
        for ai, a in enumerate(AA_ORDERED):
            a_p, a_n = pc[a] + 0.5, nc[a] + 0.5
            o_p, o_n = (n_pos - pc[a]) + 0.5, (n_neg - nc[a]) + 0.5
            log2_or[ai, pos] = np.log2((a_p / o_p) / (a_n / o_n))

    rng = np.random.default_rng(42)
    bg = ["".join(rng.choice(AA_STD, 9)) for _ in range(300)]
    bg_base = float(m_a2.score(bg).mean())
    dms_mat = np.zeros((20, 9))
    for pos in range(9):
        for ai, a in enumerate(AA_ORDERED):
            dms_mat[ai, pos] = float(m_a2.score([p[:pos] + a + p[pos + 1:] for p in bg]).mean()) - bg_base

    # Top 8x8 (P2, P9) pairwise matrix for crystal-clear >= 7.6 pt print legibility
    p2_top = ["L", "M", "I", "V", "Q", "T", "A", "S"]
    p9_top = ["V", "L", "I", "M", "A", "T", "F", "C"]
    pair_exp = np.full((len(p2_top), len(p9_top)), np.nan)
    pair_pred = np.full((len(p2_top), len(p9_top)), np.nan)
    for i, a2 in enumerate(p2_top):
        for j, a9 in enumerate(p9_top):
            sub = [r for r in rows if r["peptide"][1] == a2 and r["peptide"][8] == a9]
            if len(sub) >= 5:
                pair_exp[i, j] = np.mean([int(r["true"]) for r in sub]) * 100.0
                pair_pred[i, j] = np.mean([float(r["deepffn"]) >= 0.5 for r in sub]) * 100.0

    # 7 concrete cases
    fp_case = fp_rows[0]["peptide"]
    real_negs = [r["peptide"] for r in csv.DictReader((ROOT / "06_Bioinformatics_Submission/data_package/data/a0201_real_negatives.csv").open(encoding="utf-8"))]
    tn_case = real_negs[int(np.argmin(m_a2.score(real_negs)))]
    cases = [
        ("TP canon\n(S=1.00)", "GILGFVFTL"),
        ("TP NC\n(S=0.76)",    "SLLMWITQC"),
        ("FN miss\n(S=0.00)",  "TLGIVCPIC"),
        ("TN neg\n(S=0.00)",   tn_case),
        ("FP trap\n(S=1.00)",  fp_case),
        ("KRAS G12V\n(S=1.00)","LVVVGAVGV"),
        ("KRAS WT\n(S=0.45)",  "LVVVGAGGV"),
    ]
    case_records = []
    for label, pep in cases:
        sc, attrs = leave_one_pos_attribution(m_a2, pep)
        case_records.append((label, pep, sc, attrs))

    handles = [Patch(color=col, label=f"{nm} ({aas})") for nm, aas, col in AA_GROUPS]

    # =========================================================================
    # FIGURE S5: 2x2 Print-Sized (~180 mm wide -> scale ~0.81, min_pt >= 6.1 pt)
    # =========================================================================
    def anchor_callout(peps):
        n_p = len(peps)
        p2_top3 = " ".join(f"{a}{c/n_p*100:.0f}%" for a, c in Counter(p[1] for p in peps).most_common(3))
        p9_top3 = " ".join(f"{a}{c/n_p*100:.0f}%" for a, c in Counter(p[8] for p in peps).most_common(3))
        return f"P2: {p2_top3}\nP9: {p9_top3}"

    fig = plt.figure(figsize=(7.25, 8.9))
    gs_outer = fig.add_gridspec(2, 1, height_ratios=[1.26, 1.0], hspace=0.28)
    gs_top = gs_outer[0].subgridspec(1, 2, width_ratios=[1.22, 1.0], wspace=0.36)
    gs_bot = gs_outer[1].subgridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.60)

    # Panel A: 3 stacked SeqLogos with crisp white glyph separation, anchor shading, & zoomed Exp Neg
    gsA = gs_top[0].subgridspec(3, 1, hspace=0.34)
    axA1 = fig.add_subplot(gsA[0, 0])
    axA2 = fig.add_subplot(gsA[1, 0])
    axA3 = fig.add_subplot(gsA[2, 0])
    draw_seqlogo(axA1, pos_peps, ymax=2.35, yticks=[0, 1, 2],
                 title=f"Exp Pos (n={n_pos:,})", tick_fs=7.6, title_fs=7.8,
                 show_xticks=False, highlight_pos=(2, 9), min_glyph=0.025,
                 glyph_lw=0.25, glyph_gap=0.030, grid=True,
                 callout=anchor_callout(pos_peps), callout_fs=7.3)
    draw_seqlogo(axA2, pred_pos_peps, ymax=2.35, yticks=[0, 1, 2],
                 title=f"Pred Pos (n={len(pred_pos_peps):,})", tick_fs=7.6, title_fs=7.8,
                 show_xticks=False, highlight_pos=(2, 9), min_glyph=0.025,
                 glyph_lw=0.25, glyph_gap=0.030, grid=True,
                 callout=anchor_callout(pred_pos_peps), callout_fs=7.3)
    draw_seqlogo(axA3, neg_peps, ymax=0.85, yticks=[0, 0.4, 0.8],
                 title=f"Exp Neg (n={n_neg:,}; zoomed 0–0.85 bits)", tick_fs=7.6, title_fs=7.8,
                 show_xticks=True, highlight_pos=(2, 9), min_glyph=0.015,
                 glyph_lw=0.20, glyph_gap=0.010, grid=True,
                 callout=anchor_callout(neg_peps), callout_fs=7.3)
    axA1.text(-0.17, 1.20, "A", transform=axA1.transAxes, fontsize=11, fontweight="bold")

    # Panel B: 20x9 log2(OR) + DMS +/- markers
    axB = fig.add_subplot(gs_top[1])
    imB = axB.imshow(log2_or, cmap="RdBu_r", vmin=-3.0, vmax=3.0, aspect="auto")
    axB.set_xticks(range(9))
    axB.set_xticklabels([f"P{i}" for i in range(1, 10)], fontsize=7.6)
    axB.set_yticks(range(20))
    axB.set_yticklabels(list(AA_ORDERED), fontsize=7.6, family="monospace")
    y_sep = 0
    for _, aas, _ in AA_GROUPS[:-1]:
        y_sep += len(aas)
        axB.axhline(y_sep - 0.5, color="#333333", lw=0.5, ls="--", alpha=0.6)
    for ai in range(20):
        for pos in range(9):
            v = dms_mat[ai, pos]
            if v >= 0.03:
                axB.text(pos, ai, "+", ha="center", va="center", fontsize=7.8, fontweight="bold", color="black")
            elif v <= -0.03:
                axB.text(pos, ai, "−", ha="center", va="center", fontsize=7.8, fontweight="bold", color="black")
    cbB = fig.colorbar(imB, ax=axB, fraction=0.055, pad=0.03)
    cbB.set_label("Exp log2(OR)", fontsize=7.6)
    cbB.ax.tick_params(labelsize=7.6)
    axB.set_title("Residue log2(OR) & DMS (+/−)", fontsize=7.8, loc="left", pad=4)
    axB.text(-0.18, 1.05, "B", transform=axB.transAxes, fontsize=11, fontweight="bold")

    # Panel C: Top 8x8 (P2, P9) Exp Pos %
    axC = fig.add_subplot(gs_bot[0])
    cmapC = plt.cm.YlOrRd.copy()
    cmapC.set_bad("#EEEEEE")
    imC = axC.imshow(pair_exp, cmap=cmapC, vmin=0, vmax=100, aspect="auto")
    axC.set_xticks(range(len(p9_top)))
    axC.set_xticklabels(p9_top, fontsize=7.8, family="monospace")
    axC.set_yticks(range(len(p2_top)))
    axC.set_yticklabels(p2_top, fontsize=7.8, family="monospace")
    axC.set_xlabel("P9 (F-pocket)", fontsize=7.8)
    axC.set_ylabel("P2 (B-pocket)", fontsize=7.8)
    for i in range(len(p2_top)):
        for j in range(len(p9_top)):
            if not np.isnan(pair_exp[i, j]):
                er = pair_exp[i, j]
                tc = "white" if er >= 65 else "#111111"
                axC.text(j, i, f"{er:.0f}", ha="center", va="center", fontsize=7.6, color=tc, fontweight="bold")
            else:
                axC.text(j, i, "·", ha="center", va="center", fontsize=7.8, color="#AAAAAA")
    axC.add_patch(Rectangle((-0.48, -0.48), 4.0, 4.0, fill=False, edgecolor="#2166AC", lw=1.4, ls="--", zorder=10))
    cbC = fig.colorbar(imC, ax=axC, fraction=0.055, pad=0.03)
    cbC.set_label("Exp Pos (%)", fontsize=7.6)
    cbC.ax.tick_params(labelsize=7.6)
    axC.set_title("(P2, P9) Exp Pos % (box=canon)", fontsize=7.8, loc="left", pad=4)
    axC.text(-0.20, 1.06, "C", transform=axC.transAxes, fontsize=11, fontweight="bold")

    # Panel D: 7 Concrete Pos/Neg/Trap/Mutant Attribution Strips (amino acid letters printed in cells; color = Δscore)
    axD = fig.add_subplot(gs_bot[1])
    attr_mat = np.array([c[3] for c in case_records])
    vlim = max(0.35, float(np.abs(attr_mat).max()))
    imD = axD.imshow(attr_mat, cmap="RdBu_r", vmin=-vlim, vmax=vlim, aspect="auto")
    axD.set_xticks(range(9))
    axD.set_xticklabels([f"P{i}" for i in range(1, 10)], fontsize=7.6)
    axD.set_yticks(range(len(case_records)))
    axD.set_yticklabels([c[0] for c in case_records], fontsize=7.6)
    for r_i, (_, pep, _, attrs) in enumerate(case_records):
        for pos, ch in enumerate(pep):
            val = attrs[pos]
            tc = "white" if abs(val) > vlim * 0.55 else "#111111"
            axD.text(pos, r_i, ch, ha="center", va="center", fontsize=7.8, fontweight="bold", family="monospace", color=tc)
    cbD = fig.colorbar(imD, ax=axD, fraction=0.055, pad=0.03)
    cbD.set_label("Pos Δscore", fontsize=7.6)
    cbD.ax.tick_params(labelsize=7.6)
    axD.set_title("Case Attribution (Pos/Neg/Mut)", fontsize=7.8, loc="left", pad=4)
    axD.text(-0.18, 1.06, "D", transform=axD.transAxes, fontsize=11, fontweight="bold")

    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.025),
               ncol=3, fontsize=7.6, frameon=False, handlelength=1.1, columnspacing=1.0)
    save_all(fig, "Figure5_sequence_motif_rules")
    plt.close(fig)

    # =========================================================================
    # FIGURE S6: 5-Allele x 3-Stratum SeqLogo Atlas (~180 mm wide -> min_pt >= 6.1 pt)
    # =========================================================================
    fig2, axes = plt.subplots(5, 3, figsize=(7.15, 8.2), gridspec_kw={"wspace": 0.24, "hspace": 0.50})
    col_letters = ["A", "B", "C"]
    for row_i, (allele, safe) in enumerate(ALLELES):
        peps_a = [r["peptide"] for r in csv.DictReader((ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe}.csv").open(encoding="utf-8"))]
        sc_a = models[allele].score(peps_a)
        can = [p for p in peps_a if is_canon(allele, p)]
        nc_rec = [p for p, s in zip(peps_a, sc_a) if (not is_canon(allele, p)) and s >= 0.5]
        nc_mis = [p for p, s in zip(peps_a, sc_a) if (not is_canon(allele, p)) and s < 0.5]
        short_a = allele.replace("HLA-", "")
        show_x = (row_i == 4)

        draw_seqlogo(axes[row_i, 0], can, ymax=3.7,
                     title=f"{short_a} Canon ({len(can):,})", ylabel="Bits", tick_fs=7.6, title_fs=7.8, show_xticks=show_x)
        draw_seqlogo(axes[row_i, 1], nc_rec, ymax=2.6,
                     title=f"NC Recov ({len(nc_rec):,})", ylabel="", tick_fs=7.6, title_fs=7.8, show_xticks=show_x)
        draw_seqlogo(axes[row_i, 2], nc_mis, ymax=2.6,
                     title=f"NC Missed ({len(nc_mis):,})", ylabel="", tick_fs=7.6, title_fs=7.8, show_xticks=show_x)

        if row_i == 0:
            for c_i, letter in enumerate(col_letters):
                axes[0, c_i].text(-0.22 if c_i == 0 else -0.14, 1.24, letter,
                                  transform=axes[0, c_i].transAxes, fontsize=11, fontweight="bold")

    fig2.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.02),
                ncol=3, fontsize=7.6, frameon=False, handlelength=1.1, columnspacing=1.0)
    save_all(fig2, "FigureS4_five_allele_seqlogos")
    plt.close(fig2)


if __name__ == "__main__":
    main()
