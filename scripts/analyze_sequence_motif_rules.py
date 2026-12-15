#!/usr/bin/env python3
"""Sequence-level motif, residue-enrichment, pairwise combination, and Pos/Neg/Pred attribution analysis.

Produces:
  1. 02_Data/cleaned/sequence_motif_rules_summary.json — exact quantitative rules across
     known experimental positives (n=3,438), known experimental negatives (n=3,086),
     Deep FFN predictions (TP/FP/FN/TN), cancer hotspot predictions, and 25,601 mono-allelic MS ligands.
  2. 04_Manuscript/figures_extra/Figure_pos_neg_pred_motifs.{pdf,png} — 2x2 publication figure:
       (A) Three-way SeqLogo comparison: Known Exp Pos vs Model-Predicted Pos vs Known Exp Neg
       (B) 20 AA x 9 Pos experimental log2(OR) enrichment heatmap overlaid with Deep FFN DMS top/bottom drivers
       (C) Top (P2, P9) combination matrix comparing experimental PPV vs Deep FFN prediction rate & FP/FN traps
       (D) Paired per-position attribution strips for 6 concrete Pos / Neg / FP / FN / Predicted-Mutant cases
  3. 04_Manuscript/figures_extra/Figure_five_allele_seqlogos.{pdf,png} — 5-allele x 3-stratum SeqLogo atlas
     (Canonical MS Pos vs Model-Recovered Non-Canonical vs Model-Missed Non-Canonical).
"""
import csv, json, sys
from collections import Counter
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.textpath import TextPath
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.transforms import Affine2D
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from pmhcbenchmark.numpy_model import load_numpy_models

OUT_DIR = ROOT / "04_Manuscript/figures_extra"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica"],
    "font.size": 8,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})

# Physicochemical grouping & colorblind-safe palette for SeqLogo letters
AA_GROUPS = [
    ("Hydrophobic", "LMIVA", "#2166AC"),   # deep blue
    ("Aromatic",    "FYW",   "#1B7837"),   # forest green
    ("Polar",       "STNQC", "#E66101"),   # burnt orange
    ("Positive",    "KRH",   "#762A83"),   # purple
    ("Negative",    "DE",    "#B2182B"),   # crimson
    ("Special",     "GP",    "#555555"),   # dark grey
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
    """Return (9, 20) information-content height matrix (bits) for standard 20 AAs."""
    n = len(peptides)
    if n == 0:
        return np.zeros((9, 20))
    counts = np.zeros((9, 20), dtype=float)
    aa2i = {a: i for i, a in enumerate(AA_STD)}
    for p in peptides:
        if len(p) != 9:
            continue
        for pos, ch in enumerate(p):
            if ch in aa2i:
                counts[pos, aa2i[ch]] += 1
    probs = counts / np.maximum(counts.sum(axis=1, keepdims=True), 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        H = -np.nansum(np.where(probs > 0, probs * np.log2(probs), 0.0), axis=1)
    # Small-sample correction e_n = (20-1)/(2*ln(2)*n)
    en = 19.0 / (2.0 * np.log(2.0) * max(n, 1))
    R = np.maximum(0.0, np.log2(20.0) - H - en)
    return probs * R[:, None]


def draw_seqlogo(ax, peptides, ymax=None, title="", ylabel="Bits"):
    """Draw pure-vector matplotlib SeqLogo using Arial Bold glyph paths.
    Falls back to relative frequency (0-1) when n < 15 so small-sample IC correction does not zero out valid residues.
    """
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
    fp = FontProperties(family="Arial", weight="bold")
    for pos in range(9):
        heights = [(ic[pos, i], AA_STD[i]) for i in range(20) if ic[pos, i] > 0.015]
        heights.sort(key=lambda t: t[0])
        y = 0.0
        for h, ch in heights:
            tp = TextPath((0, 0), ch, size=1.0, prop=fp)
            bb = tp.get_extents()
            if bb.width <= 0 or bb.height <= 0:
                continue
            sx = 0.84 / bb.width
            sy = h / bb.height
            trans = (
                Affine2D()
                .translate(-bb.x0, -bb.y0)
                .scale(sx, sy)
                .translate(pos + 1 - 0.42, y)
                + ax.transData
            )
            patch = PathPatch(tp, facecolor=AA_COLOR[ch], edgecolor="none", transform=trans)
            ax.add_patch(patch)
            y += h
    top = (1.12 if use_freq else (ymax if ymax is not None else max(2.2, float(ic.sum(axis=1).max()) * 1.12)))
    ax.set_xlim(0.4, 9.6)
    ax.set_ylim(0, top)
    ax.set_xticks(range(1, 10))
    ax.set_xticklabels([f"P{i}" for i in range(1, 10)], fontsize=7)
    ax.set_ylabel("Freq" if use_freq else ylabel, fontsize=7)
    if title:
        ax.set_title(f"{title} [freq]" if use_freq else title, fontsize=7.5, loc="left", pad=3)


def leave_one_pos_attribution(model, peptide, bg_aa_list=AA_STD):
    """Exact marginal contribution of each residue vs uniform 20-AA substitution at that position."""
    base = float(model.score([peptide])[0])
    contribs = []
    for pos in range(9):
        muts = [peptide[:pos] + a + peptide[pos + 1:] for a in bg_aa_list]
        mean_other = float(model.score(muts).mean())
        contribs.append(base - mean_other)
    return base, contribs


def main():
    models = load_numpy_models()
    m_a2 = models["HLA-A*02:01"]

    # ── Load 6,524 experimental HLA-A*02:01 quantitative dataset ──
    rows = list(csv.DictReader((ROOT / "06_Logs/roc_6524_scores.csv").open(encoding="utf-8")))
    pos_peps = [r["peptide"] for r in rows if int(r["true"]) == 1]
    neg_peps = [r["peptide"] for r in rows if int(r["true"]) == 0]
    pred_pos_peps = [r["peptide"] for r in rows if float(r["deepffn"]) >= 0.5]
    pred_neg_peps = [r["peptide"] for r in rows if float(r["deepffn"]) < 0.5]

    tp_rows = [r for r in rows if int(r["true"]) == 1 and float(r["deepffn"]) >= 0.5]
    fn_rows = [r for r in rows if int(r["true"]) == 1 and float(r["deepffn"]) < 0.5]
    tn_rows = [r for r in rows if int(r["true"]) == 0 and float(r["deepffn"]) < 0.5]
    fp_rows = [r for r in rows if int(r["true"]) == 0 and float(r["deepffn"]) >= 0.5]
    print(f"6,524 A*02:01 exp dataset: TP={len(tp_rows)} FN={len(fn_rows)} TN={len(tn_rows)} FP={len(fp_rows)}")

    # ── 20x9 Experimental log2(Odds Ratio) Pos vs Neg + Deep FFN In-silico DMS ──
    n_pos, n_neg = len(pos_peps), len(neg_peps)
    log2_or = np.zeros((20, 9))
    for pos in range(9):
        pc = Counter(p[pos] for p in pos_peps)
        nc = Counter(p[pos] for p in neg_peps)
        for ai, a in enumerate(AA_ORDERED):
            # Haldane-Anscombe 0.5 pseudocount
            a_p, a_n = pc[a] + 0.5, nc[a] + 0.5
            o_p, o_n = (n_pos - pc[a]) + 0.5, (n_neg - nc[a]) + 0.5
            log2_or[ai, pos] = np.log2((a_p / o_p) / (a_n / o_n))

    rng = np.random.default_rng(42)
    bg = ["".join(rng.choice(AA_STD, 9)) for _ in range(300)]
    bg_base = float(m_a2.score(bg).mean())
    dms_mat = np.zeros((20, 9))
    for pos in range(9):
        for ai, a in enumerate(AA_ORDERED):
            muts = [p[:pos] + a + p[pos + 1:] for p in bg]
            dms_mat[ai, pos] = float(m_a2.score(muts).mean()) - bg_base

    # ── Pairwise (P2, P9) table on 6,524 experimental dataset ──
    p2_top = ["L", "M", "I", "V", "Q", "T", "A", "F", "Y", "S"]
    p9_top = ["V", "L", "I", "M", "A", "T", "F", "K", "Y", "C"]
    pair_exp_rate = np.full((len(p2_top), len(p9_top)), np.nan)
    pair_pred_rate = np.full((len(p2_top), len(p9_top)), np.nan)
    pair_n = np.zeros((len(p2_top), len(p9_top)), dtype=int)
    pair_summary = []
    for i, a2 in enumerate(p2_top):
        for j, a9 in enumerate(p9_top):
            sub = [r for r in rows if r["peptide"][1] == a2 and r["peptide"][8] == a9]
            pair_n[i, j] = len(sub)
            if len(sub) >= 5:
                er = np.mean([int(r["true"]) for r in sub])
                pr = np.mean([float(r["deepffn"]) >= 0.5 for r in sub])
                pair_exp_rate[i, j] = er
                pair_pred_rate[i, j] = pr
                pair_summary.append({
                    "p2": a2, "p9": a9, "n": len(sub),
                    "exp_pos_pct": round(er * 100, 1),
                    "pred_pos_pct": round(pr * 100, 1),
                    "gap_pp": round((pr - er) * 100, 1),
                })

    # ── Select 6 concrete paired cases (Known Pos, NC Recovered, NC Missed, Known Neg TN, FP Trap, Predicted Mutant) ──
    # Pick a clear high-confidence FP from 6,524 (true=0, deepffn >= 0.95) and clear TN from a0201_real_negatives.csv
    fp_sorted = sorted(fp_rows, key=lambda r: float(r["deepffn"]), reverse=True)
    fp_case = fp_sorted[0]["peptide"]
    real_negs = [r["peptide"] for r in csv.DictReader((ROOT / "06_Bioinformatics_Submission/data_package/data/a0201_real_negatives.csv").open(encoding="utf-8"))]
    rn_scores = m_a2.score(real_negs)
    tn_idx = int(np.argmin(rn_scores))
    tn_case = real_negs[tn_idx]

    cases = [
        ("Known Pos (TP, canon)",   "GILGFVFTL", "Exp POS (Flu M1)"),
        ("Known Pos (TP, non-can)", "SLLMWITQC", "Exp POS (NY-ESO-1, P9=C)"),
        ("Known Pos (FN, missed)",  "TLGIVCPIC", "Exp POS (HPV16 E7, P9=C)"),
        ("Known Neg (TN, correct)", tn_case,     "Exp NEG (IEDB A*02:01)"),
        ("Known Neg (FP, trap)",    fp_case,     "Exp NEG (>5000 nM; canon anchor)"),
        ("Pred Mutant (KRAS G12V)", "LVVVGAVGV", "Pred Gain (+0.55 vs WT LVVVGAGGV; P7 G->V)"),
        ("WT Control (KRAS WT)",    "LVVVGAGGV", "WT Borderline Neg (P7=G suboptimal)"),
    ]
    case_records = []
    for role, pep, note in cases:
        sc, attrs = leave_one_pos_attribution(m_a2, pep)
        case_records.append({
            "role": role, "peptide": pep, "note": note,
            "score": round(sc, 3), "pos_contrib": [round(x, 3) for x in attrs],
        })

    # =========================================================================
    # FIGURE 1: 2x2 Comprehensive Pos / Neg / Pred Sequence Rules (HLA-A*02:01)
    # =========================================================================
    fig = plt.figure(figsize=(15.0, 10.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1.0], height_ratios=[1.05, 1.0], wspace=0.48, hspace=0.32)

    # Panel A: 3 stacked SeqLogos (Known Exp Pos, Model-Pred Pos, Known Exp Neg)
    gsA = gs[0, 0].subgridspec(3, 1, hspace=0.38)
    axA1 = fig.add_subplot(gsA[0, 0])
    axA2 = fig.add_subplot(gsA[1, 0])
    axA3 = fig.add_subplot(gsA[2, 0])
    ymax_logo = 2.4
    draw_seqlogo(axA1, pos_peps, ymax=ymax_logo, title=f"Known Experimental Positives (≤500 nM, n={n_pos:,})")
    draw_seqlogo(axA2, pred_pos_peps, ymax=ymax_logo, title=f"Model-Predicted Positives (Deep FFN ≥0.5, n={len(pred_pos_peps):,})")
    draw_seqlogo(axA3, neg_peps, ymax=ymax_logo, title=f"Known Experimental Negatives (≥5,000 nM, n={n_neg:,})")
    axA1.text(-0.11, 1.18, "A", transform=axA1.transAxes, fontsize=12, fontweight="bold")
    # Small physicochemical color key under A3
    from matplotlib.patches import Patch
    handles = [Patch(color=col, label=f"{nm} ({aas})") for nm, aas, col in AA_GROUPS]
    axA3.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.34),
                ncol=3, fontsize=6.5, frameon=False, handlelength=1.0, columnspacing=0.9)

    # Panel B: 20x9 Experimental log2(OR) Heatmap + Deep FFN DMS strong driver markers
    axB = fig.add_subplot(gs[0, 1])
    vmax = 3.0
    imB = axB.imshow(log2_or, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    axB.set_xticks(range(9))
    axB.set_xticklabels([f"P{i}" for i in range(1, 10)], fontsize=7.5)
    axB.set_yticks(range(20))
    axB.set_yticklabels(list(AA_ORDERED), fontsize=7, family="monospace")
    # Group dividers on y-axis
    y_sep = 0
    for nm, aas, _ in AA_GROUPS[:-1]:
        y_sep += len(aas)
        axB.axhline(y_sep - 0.5, color="#333333", lw=0.6, ls="--", alpha=0.6)
    # Mark strong Deep FFN DMS drivers (|DMS| >= 0.03) with crisp symbols
    for ai in range(20):
        for pos in range(9):
            v = dms_mat[ai, pos]
            if v >= 0.03:
                axB.text(pos, ai, "+", ha="center", va="center", fontsize=7.5, fontweight="bold", color="black")
            elif v <= -0.03:
                axB.text(pos, ai, "−", ha="center", va="center", fontsize=7.5, fontweight="bold", color="black")
    cbB = fig.colorbar(imB, ax=axB, fraction=0.04, pad=0.02)
    cbB.set_label("Experimental Pos vs Neg log2(OR)", fontsize=7.5)
    axB.set_title("Residue Enrichment (log2 OR) & Model DMS Drivers (+/−: |Δ|≥0.03)", fontsize=8, loc="left", pad=6)
    axB.text(-0.11, 1.05, "B", transform=axB.transAxes, fontsize=12, fontweight="bold")

    # Panel C: (P2, P9) Pairwise Combination Matrix — Experimental Pos Rate vs Model Recall
    axC = fig.add_subplot(gs[1, 0])
    cmapC = plt.cm.YlOrRd.copy()
    cmapC.set_bad("#EEEEEE")
    imC = axC.imshow(pair_exp_rate * 100.0, cmap=cmapC, vmin=0, vmax=100, aspect="auto")
    axC.set_xticks(range(len(p9_top)))
    axC.set_xticklabels(p9_top, fontsize=7.5, family="monospace")
    axC.set_yticks(range(len(p2_top)))
    axC.set_yticklabels(p2_top, fontsize=7.5, family="monospace")
    axC.set_xlabel("P9 residue (C-terminal F-pocket)", fontsize=8)
    axC.set_ylabel("P2 residue (B-pocket)", fontsize=8)
    for i in range(len(p2_top)):
        for j in range(len(p9_top)):
            if not np.isnan(pair_exp_rate[i, j]):
                er = pair_exp_rate[i, j] * 100
                pr = pair_pred_rate[i, j] * 100
                txt_col = "white" if er >= 65 else "#111111"
                axC.text(j, i, f"{er:.0f}%\n({pr:.0f}%)", ha="center", va="center", fontsize=5.8, color=txt_col)
            else:
                axC.text(j, i, "·", ha="center", va="center", fontsize=7, color="#AAAAAA")
    # Highlight canonical A*02:01 box (P2 in {L,M,I,V} top 4 rows; P9 in {V,L,I,M} left 4 cols)
    axC.add_patch(Rectangle((-0.48, -0.48), 4.0, 4.0, fill=False, edgecolor="#2166AC", lw=1.6, ls="--", zorder=10))
    cbC = fig.colorbar(imC, ax=axC, fraction=0.04, pad=0.02)
    cbC.set_label("Experimental Pos rate (%)", fontsize=7.5)
    axC.set_title("(P2, P9) Pairs: Exp Pos % (top) vs Model Pred % (bottom); blue box = canonical", fontsize=7.5, loc="left", pad=6)
    axC.text(-0.11, 1.05, "C", transform=axC.transAxes, fontsize=12, fontweight="bold")

    # Panel D: Concrete Pos / Neg / FP / FN / Predicted Mutant Per-Position Attribution Strips
    axD = fig.add_subplot(gs[1, 1])
    attr_mat = np.array([c["pos_contrib"] for c in case_records])
    vlim = max(0.35, float(np.abs(attr_mat).max()))
    imD = axD.imshow(attr_mat, cmap="RdBu_r", vmin=-vlim, vmax=vlim, aspect="auto")
    axD.set_xticks(range(9))
    axD.set_xticklabels([f"P{i}" for i in range(1, 10)], fontsize=7.5)
    axD.set_yticks(range(len(case_records)))
    axD.set_yticklabels([f"{c['role']}\n(S={c['score']:.2f})" for c in case_records], fontsize=6.8)
    for r_i, c in enumerate(case_records):
        for pos, ch in enumerate(c["peptide"]):
            val = c["pos_contrib"][pos]
            tc = "white" if abs(val) > vlim * 0.55 else "#111111"
            axD.text(pos, r_i, f"{ch}\n{val:+.2f}", ha="center", va="center", fontsize=6.2, fontweight="bold", color=tc)
    cbD = fig.colorbar(imD, ax=axD, fraction=0.04, pad=0.02)
    cbD.set_label("Position contribution (Δscore)", fontsize=7.5)
    axD.set_title("Case-Level Position Attribution: Known Pos / Neg / Trap / Predicted Mutant", fontsize=7.5, loc="left", pad=6)
    axD.text(-0.11, 1.05, "D", transform=axD.transAxes, fontsize=12, fontweight="bold")

    fig1_base = OUT_DIR / "Figure_pos_neg_pred_motifs"
    fig.savefig(f"{fig1_base}.pdf", bbox_inches="tight")
    fig.savefig(f"{fig1_base}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {fig1_base}.pdf/.png")

    # =========================================================================
    # FIGURE 2: 5-Allele x 3-Stratum SeqLogo Atlas (Mono-Allelic MS, n=25,601)
    # =========================================================================
    fig2, axes = plt.subplots(5, 3, figsize=(13.5, 9.8), gridspec_kw={"wspace": 0.22, "hspace": 0.45})
    allele_rules = {}
    for row_i, (allele, safe) in enumerate(ALLELES):
        peps_a = [r["peptide"] for r in csv.DictReader((ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe}.csv").open(encoding="utf-8"))]
        sc_a = models[allele].score(peps_a)
        can = [p for p in peps_a if is_canon(allele, p)]
        nc_rec = [p for p, s in zip(peps_a, sc_a) if (not is_canon(allele, p)) and s >= 0.5]
        nc_mis = [p for p, s in zip(peps_a, sc_a) if (not is_canon(allele, p)) and s < 0.5]

        # Top DMS drivers per allele
        bg_b = float(models[allele].score(bg).mean())
        top_dms = {}
        for pos in range(9):
            vals = [float(models[allele].score([p[:pos] + a + p[pos + 1:] for p in bg]).mean()) - bg_b for a in AA_STD]
            idx_hi = np.argsort(vals)[::-1][:3]
            idx_lo = np.argsort(vals)[:2]
            top_dms[f"P{pos+1}"] = {
                "favored": [(AA_STD[k], round(vals[k], 3)) for k in idx_hi],
                "penalized": [(AA_STD[k], round(vals[k], 3)) for k in idx_lo],
            }
        allele_rules[allele] = {
            "n_canon": len(can), "n_nc_recovered": len(nc_rec), "n_nc_missed": len(nc_mis),
            "top_nc_recovered_p2p9": [[f"{k[0]}-{k[1]}", v] for k, v in Counter((p[1], p[8]) for p in nc_rec).most_common(5)],
            "top_nc_missed_p2p9": [[f"{k[0]}-{k[1]}", v] for k, v in Counter((p[1], p[8]) for p in nc_mis).most_common(5)],
            "dms_summary": top_dms,
        }

        draw_seqlogo(axes[row_i, 0], can, ymax=3.7,
                     title=f"{allele} Canonical MS (n={len(can):,})", ylabel="Bits")
        draw_seqlogo(axes[row_i, 1], nc_rec, ymax=2.6,
                     title=f"Model-Recovered Non-Canon (n={len(nc_rec):,})", ylabel="")
        draw_seqlogo(axes[row_i, 2], nc_mis, ymax=2.6,
                     title=f"Model-Missed Non-Canon (n={len(nc_mis):,})", ylabel="")

    fig2.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.01),
                ncol=6, fontsize=7.5, frameon=False)
    fig2_base = OUT_DIR / "Figure_five_allele_seqlogos"
    fig2.savefig(f"{fig2_base}.pdf", bbox_inches="tight")
    fig2.savefig(f"{fig2_base}.png", dpi=300, bbox_inches="tight")
    plt.close(fig2)
    print(f"Saved {fig2_base}.pdf/.png")

    # Save structured summary JSON
    summary = {
        "a0201_6524_quadrants": {"TP": len(tp_rows), "FN": len(fn_rows), "TN": len(tn_rows), "FP": len(fp_rows)},
        "a0201_top_fp_traps": [
            {"peptide": r["peptide"], "deepffn": round(float(r["deepffn"]), 3), "mhcflurry_nM": round(float(r["mhcflurry_affinity_nM"]), 1)}
            for r in fp_sorted[:10]
        ],
        "a0201_top_fn_misses": [
            {"peptide": r["peptide"], "deepffn": round(float(r["deepffn"]), 3), "mhcflurry_nM": round(float(r["mhcflurry_affinity_nM"]), 1)}
            for r in sorted(fn_rows, key=lambda r: float(r["deepffn"]))[:10]
        ],
        "a0201_p2p9_matrix": pair_summary,
        "case_attributions": case_records,
        "five_allele_ms_rules": allele_rules,
    }
    out_json = ROOT / "02_Data/cleaned/sequence_motif_rules_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote {out_json}")


if __name__ == "__main__":
    main()
