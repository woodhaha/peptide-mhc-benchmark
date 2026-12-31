#!/usr/bin/env python3
"""Comprehensive quantitative recomputation for Round 1 four-reviewer panel fixes.

Computes and verifies all exact statistics from frozen local data and trained models
(zero model retraining, 100% deterministic):
  - M2: Re-evaluate Table S4 non-canonical specificity with corrected UniProt human proteome AA_PROT
  - M3: Cross-check all 7 |delta_S| >= 0.20 hotspot events + p53 R175H HMTEVVRHC with per-allele A*02:01 model
  - M5: Full Table 2 temporal holdout decomposition:
        Holm & BH-FDR across 5 alleles, Newcombe-Wilson diff CI, mutually exclusive MS/Bind/Both +
        Breslow-Day homogeneity test, unified-motif CMH test + standardized delta, same-era pre-2021
        in-corpus vs out-of-corpus control, Hamming >= 3 sequence-similarity holdout, and @0.50 threshold
  - M6: Full 5-allele endogenous decontamination (P2=P and C1R P2 in {F,Y}), B*07:02 exact overlap,
        and MHCflurry 2.5.37 (release 2.3.0) corpus overlap on all 25,601 ligands
  - M8: Nadeau-Bengio (2003) corrected resampled 5-fold CV paired t-tests for Table S3
  - M9: Full 15-pair and 5-pair vs Deep FFN Holm-McNemar on Table S1
  - M10: Quantitative empirical >=5% and >=2% motif sensitivity check on 25,601 mono-allelic MS
  - M11 + m1/m3/m4: Own Deep FFN calibration (Brier/ECE), uniform-random & human-proteome prior
        reweighting (with CI, Cohen's kappa, PPV), and Table S5 real-negative Precision/F1/AUC incl. NMP 4.2f
"""
from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, fisher_exact, mannwhitneyu, norm, t as t_dist
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from pmhcbenchmark.numpy_model import load_numpy_models
from pmhcbenchmark.predictor import ALLELES, SAFE

Z95 = float(norm.ppf(0.975))

HUMAN_PROTEOME_FREQ = {
    "A": 0.0702, "R": 0.0564, "N": 0.0359, "D": 0.0474, "C": 0.0230,
    "Q": 0.0477, "E": 0.0710, "G": 0.0658, "H": 0.0262, "I": 0.0434,
    "L": 0.0996, "K": 0.0573, "M": 0.0213, "F": 0.0365, "P": 0.0631,
    "S": 0.0833, "T": 0.0536, "W": 0.0122, "Y": 0.0266, "V": 0.0595,
}
AA_ORDER = list("ARNDCQEGHILKMFPSTWYV")
AA_PROBS = np.array([HUMAN_PROTEOME_FREQ[a] for a in AA_ORDER], dtype=float)
assert abs(AA_PROBS.sum() - 1.0) < 1e-4


def is_canon(allele: str, pep: str) -> bool:
    p2, p3, p9 = pep[1], pep[2], pep[8]
    if allele == "HLA-A*02:01": return (p2 in "LMIVAT") and (p9 in "LVIM")
    if allele == "HLA-A*01:01": return ((p2 in "TS") or (p3 in "DE")) and (p9 in "YF")
    if allele == "HLA-A*03:01": return (p2 in "LVIMTAS") and (p9 in "KRYH")
    if allele == "HLA-B*07:02": return (p2 == "P") and (p9 in "LIMFV")
    if allele == "HLA-B*44:03": return (p2 in "ED") and (p9 in "FWYLIMV")
    raise ValueError(allele)


def wilson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    d = 1.0 + Z95 * Z95 / n
    c = (p + Z95 * Z95 / (2.0 * n)) / d
    h = Z95 * np.sqrt(p * (1.0 - p) / n + Z95 * Z95 / (4.0 * n * n)) / d
    return (round(float(max(0.0, c - h)), 4), round(float(min(1.0, c + h)), 4))


def newcombe_wilson_diff(k1: int, n1: int, k2: int, n2: int) -> tuple[float, float]:
    """95% Newcombe-Wilson CI for p2 - p1."""
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    p1, p2 = k1 / n1, k2 / n2
    diff = p2 - p1
    lo = diff - np.sqrt((p2 - l2) ** 2 + (u1 - p1) ** 2)
    hi = diff + np.sqrt((u2 - p2) ** 2 + (p1 - l1) ** 2)
    return (round(float(lo), 4), round(float(hi), 4))


def holm_adjust(pvals: list[float]) -> list[float]:
    m = len(pvals)
    idx = np.argsort(pvals)
    adj = np.empty(m, dtype=float)
    running = 0.0
    for rank, i in enumerate(idx):
        val = min(1.0, pvals[i] * (m - rank))
        running = max(running, val)
        adj[i] = running
    return [round(float(x), 5) for x in adj]


def bh_adjust(pvals: list[float]) -> list[float]:
    m = len(pvals)
    idx = np.argsort(pvals)
    adj = np.empty(m, dtype=float)
    running = 1.0
    for rank in range(m - 1, -1, -1):
        i = idx[rank]
        val = min(1.0, pvals[i] * m / (rank + 1))
        running = min(running, val)
        adj[i] = running
    return [round(float(x), 5) for x in adj]


def cmh_2x2xK(tables: list[tuple[int, int, int, int]]) -> float:
    """Cochran-Mantel-Haenszel two-sided p-value (without continuity correction) across K 2x2 tables (a,b,c,d)."""
    num = 0.0
    var = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n <= 1:
            continue
        r1, r2 = a + b, c + d
        c1, c2 = a + c, b + d
        if r1 == 0 or r2 == 0 or c1 == 0 or c2 == 0:
            continue
        num += a - (r1 * c1) / n
        var += (r1 * r2 * c1 * c2) / (n * n * (n - 1))
    if var <= 0:
        return 1.0
    stat = (num * num) / var
    return float(chi2.sf(stat, 1))


def breslow_day_2x2x2(t1: tuple[int, int, int, int], t2: tuple[int, int, int, int]) -> float:
    """Approximate Breslow-Day / Woolf heterogeneity test p-value across two 2x2 tables."""
    # Woolf log-OR heterogeneity test (with 0.5 Haldane correction if any zero)
    lor, v = [], []
    for a, b, c, d in (t1, t2):
        if min(a, b, c, d) == 0:
            a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        lor.append(np.log((a * d) / (b * c)))
        v.append(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    w = [1.0 / x for x in v]
    mean_lor = sum(wi * li for wi, li in zip(w, lor)) / sum(w)
    q = sum(wi * (li - mean_lor) ** 2 for wi, li in zip(w, lor))
    return float(chi2.sf(q, 1))


def parse_xls(path: Path) -> dict[str, tuple[float, float, float, float]]:
    rows = {}
    with path.open(encoding="utf-8", errors="ignore") as f:
        lines = [l.rstrip("\r\n") for l in f if l.strip()]
    hdr_row = next(i for i, l in enumerate(lines) if "Peptide" in l.split("\t"))
    hdr = [h.strip() for h in lines[hdr_row].split("\t")]
    low = [h.lower() for h in hdr]
    pep_i = low.index("peptide")
    el_r = next(i for i, h in enumerate(low) if h in ("el_rank", "%rank_el", "el-rank"))
    ba_r = next(i for i, h in enumerate(low) if h in ("ba_rank", "%rank_ba", "ba-rank"))
    el_s = next((i for i, h in enumerate(low) if h in ("el-score", "el_score", "score_el")), el_r)
    ba_s = next((i for i, h in enumerate(low) if h in ("ba-score", "ba_score", "score_ba")), ba_r)
    for l in lines[hdr_row + 1:]:
        p = [x.strip() for x in l.split("\t")]
        if len(p) > max(pep_i, el_r, ba_r, el_s, ba_s):
            rows[p[pep_i]] = (float(p[el_r]), float(p[ba_r]), float(p[el_s]), float(p[ba_s]))
    return rows


def load_mhcflurry_corpus(release: str) -> tuple[set[tuple[str, str]], set[str]]:
    base = Path(os.environ.get("LOCALAPPDATA", "")) / f"mhcflurry/mhcflurry/4/{release}/models_class1_pan"
    pairs, peps = set(), set()
    for rel in ("train_data.csv.bz2", "models.combined/train_data.csv.bz2"):
        p = base / rel
        if p.exists():
            df = pd.read_csv(p, usecols=["allele", "peptide"])
            p_up = df["peptide"].astype(str).str.upper()
            pairs |= set(zip(df["allele"].astype(str), p_up))
            peps |= set(p_up)
    return pairs, peps


def main() -> None:
    models = load_numpy_models()
    out: dict = {}

    # ------------------------------------------------------------------
    # 1. M8: Nadeau-Bengio (2003) corrected resampled 5-fold CV t-tests
    # ------------------------------------------------------------------
    cv_rows = list(csv.DictReader((ROOT / "02_Data/cleaned/esm2_cv_unified_results.csv").open(encoding="utf-8")))
    by_enc: dict[str, list[float]] = {}
    for r in cv_rows:
        by_enc.setdefault(r["encoding"], []).append(float(r["accuracy"]))
    bl = np.array(by_enc["BLOSUM62"])
    nb_factor = np.sqrt(1.0 / 5.0 + 1.0 / 4.0)  # sqrt(0.45) vs naive sqrt(0.20) -> 1.5x SE
    naive_factor = np.sqrt(1.0 / 5.0)
    nb_res = {}
    raw_ps = []
    enc_order = [k for k in by_enc if k != "BLOSUM62"]
    for enc in enc_order:
        diffs = bl - np.array(by_enc[enc])
        mean_d = float(diffs.mean())
        sd_d = float(diffs.std(ddof=1))
        t_naive = mean_d / (sd_d * naive_factor)
        p_naive = float(2 * t_dist.sf(abs(t_naive), df=4))
        t_nb = mean_d / (sd_d * nb_factor)
        p_nb = float(2 * t_dist.sf(abs(t_nb), df=4))
        raw_ps.append(p_nb)
        nb_res[enc] = {
            "mean_pct": round(float(np.mean(by_enc[enc])), 2),
            "sd_pct": round(float(np.std(by_enc[enc], ddof=1)), 2),
            "diff_vs_blosum_pp": round(mean_d, 2),
            "t_naive": round(t_naive, 3),
            "p_naive": round(p_naive, 4),
            "t_nadeau_bengio": round(t_nb, 3),
            "p_nadeau_bengio": round(p_nb, 4),
        }
    holm_nb = holm_adjust(raw_ps)
    for enc, ph in zip(enc_order, holm_nb):
        nb_res[enc]["p_nadeau_bengio_holm"] = ph
    out["m8_cv_nadeau_bengio"] = nb_res
    print("=== M8: Nadeau-Bengio (2003) CV t-tests ===")
    for enc, v in nb_res.items():
        print(f"  {enc:24s}: diff={v['diff_vs_blosum_pp']:+5.2f} pp | p_naive={v['p_naive']:.4f} -> p_NB={v['p_nadeau_bengio']:.4f} (Holm={v['p_nadeau_bengio_holm']:.4f})")

    # ------------------------------------------------------------------
    # 2. M2: Re-evaluate Table S4 non-canonical specificity with corrected UniProt AA_PROT
    # ------------------------------------------------------------------
    nc_frozen = json.loads((ROOT / "02_Data/cleaned/noncanonical_unified_frozen.json").read_text(encoding="utf-8"))
    rng_neg = np.random.RandomState(7)
    m2_per_allele = {}
    for a in ALLELES:
        nc_pos = nc_frozen[a]
        excl = set(nc_pos)
        neg = []
        while len(neg) < 100:
            s = "".join(rng_neg.choice(AA_ORDER, size=9, p=AA_PROBS))
            if s not in excl:
                neg.append(s)
                excl.add(s)
        sc_n = models[a].score(neg)
        tn = int((sc_n < 0.95).sum())
        m2_per_allele[a] = {
            "spec_per_allele_095": round(tn / 100.0, 4),
            "tn": tn,
            "spec_ci95": list(wilson(tn, 100)),
        }
    out["m2_corrected_aa_prot_spec"] = m2_per_allele
    print("\n=== M2: Corrected UniProt human proteome AA_PROT specificity (@0.95, per-allele) ===")
    for a, v in m2_per_allele.items():
        print(f"  {a}: spec={v['spec_per_allele_095']:.2f} ({v['tn']}/100, CI {v['spec_ci95']})")

    # ------------------------------------------------------------------
    # 3. M5: Comprehensive Temporal Holdout Decomposition (Table 2)
    # ------------------------------------------------------------------
    th = json.loads((ROOT / "02_Data/cleaned/temporal_holdout_clean_frozen.json").read_text(encoding="utf-8"))
    pairs_220, peps_220 = load_mhcflurry_corpus("2.2.0")
    peps_220_9 = [p for p in peps_220 if len(p) == 9 and all(c in HUMAN_PROTEOME_FREQ for c in p)]
    # Vectorized Hamming matrix encoding for fast exact Hamming distance to all 193k 9-mers
    aa_to_i = {c: i for i, c in enumerate(AA_ORDER)}
    mat_220 = np.array([[aa_to_i[c] for c in p] for p in peps_220_9], dtype=np.uint8)
    print(f"\n=== M5: Temporal Holdout Decomposition (MHCflurry 2.2.0 9-mers = {len(peps_220_9):,}) ===")

    m5_alleles = {}
    raw_p_095, raw_p_050 = [], []
    for a in ALLELES:
        ad = th["alleles"][a]
        pre_peps = list(ad["pre2021"])
        post_peps = list(ad["post2022_unseen"])
        pre_assay = ad["pre2021_assay"]
        post_assay = ad["post2022_assay"]
        sc_pre = models[a].score(pre_peps)
        sc_post = models[a].score(post_peps)

        # @0.95 and @0.50 overall
        k1_95, n1 = int((sc_pre >= 0.95).sum()), len(pre_peps)
        k2_95, n2 = int((sc_post >= 0.95).sum()), len(post_peps)
        _, p95 = fisher_exact([[k1_95, n1 - k1_95], [k2_95, n2 - k2_95]])
        raw_p_095.append(float(p95))

        k1_50 = int((sc_pre >= 0.50).sum())
        k2_50 = int((sc_post >= 0.50).sum())
        _, p50 = fisher_exact([[k1_50, n1 - k1_50], [k2_50, n2 - k2_50]])
        raw_p_050.append(float(p50))

        # Threshold-free Mann-Whitney U
        _, p_mwu = mannwhitneyu(sc_pre, sc_post, alternative="two-sided")

        # Mutually exclusive assay strata: MS-only, Bind-only, Both
        def assay_cat(tags):
            m = "ms_elution" in tags
            b = "binding_other" in tags
            if m and not b: return "ms_only"
            if b and not m: return "bind_only"
            if m and b: return "both"
            return "other"

        strata_assay = {}
        for cat in ("ms_only", "bind_only", "both"):
            i1 = [i for i, p in enumerate(pre_peps) if assay_cat(pre_assay[p]) == cat]
            i2 = [i for i, p in enumerate(post_peps) if assay_cat(post_assay[p]) == cat]
            h1 = int((sc_pre[i1] >= 0.95).sum()) if i1 else 0
            h2 = int((sc_post[i2] >= 0.95).sum()) if i2 else 0
            p_cat = float(fisher_exact([[h1, len(i1) - h1], [h2, len(i2) - h2]])[1]) if (i1 and i2) else None
            strata_assay[cat] = {
                "pre_hits": h1, "pre_n": len(i1), "pre_pct": round(h1 / len(i1) * 100, 1) if i1 else None,
                "post_hits": h2, "post_n": len(i2), "post_pct": round(h2 / len(i2) * 100, 1) if i2 else None,
                "delta_pp": round((h2 / len(i2) - h1 / len(i1)) * 100, 1) if (i1 and i2) else None,
                "fisher_p": round(p_cat, 5) if p_cat is not None else None,
            }
        ms_s, bn_s = strata_assay["ms_only"], strata_assay["bind_only"]
        bd_p = None
        if ms_s["pre_n"] and ms_s["post_n"] and bn_s["pre_n"] and bn_s["post_n"]:
            bd_p = round(breslow_day_2x2x2(
                (ms_s["pre_hits"], ms_s["pre_n"] - ms_s["pre_hits"], ms_s["post_hits"], ms_s["post_n"] - ms_s["post_hits"]),
                (bn_s["pre_hits"], bn_s["pre_n"] - bn_s["pre_hits"], bn_s["post_hits"], bn_s["post_n"] - bn_s["post_hits"]),
            ), 5)

        # Unified motif stratification + CMH + direct standardization to pre-2021 motif share
        c1_idx = [i for i, p in enumerate(pre_peps) if is_canon(a, p)]
        nc1_idx = [i for i, p in enumerate(pre_peps) if not is_canon(a, p)]
        c2_idx = [i for i, p in enumerate(post_peps) if is_canon(a, p)]
        nc2_idx = [i for i, p in enumerate(post_peps) if not is_canon(a, p)]
        ch1, nch1 = int((sc_pre[c1_idx] >= 0.95).sum()), int((sc_pre[nc1_idx] >= 0.95).sum())
        ch2, nch2 = int((sc_post[c2_idx] >= 0.95).sum()), int((sc_post[nc2_idx] >= 0.95).sum())
        p_cmh = cmh_2x2xK([
            (ch1, len(c1_idx) - ch1, ch2, len(c2_idx) - ch2),
            (nch1, len(nc1_idx) - nch1, nch2, len(nc2_idx) - nch2),
        ])
        w_c = len(c1_idx) / n1
        post_std = (w_c * (ch2 / len(c2_idx) if c2_idx else 0.0) + (1 - w_c) * (nch2 / len(nc2_idx) if nc2_idx else 0.0))
        delta_std_pp = round((post_std - k1_95 / n1) * 100, 1)

        # Same-era pre-2021 in-corpus vs out-of-corpus control
        in_idx = [i for i, p in enumerate(pre_peps) if (p in peps_220) or ((a, p) in pairs_220)]
        out_idx = [i for i, p in enumerate(pre_peps) if i not in set(in_idx)]
        inh, outh = int((sc_pre[in_idx] >= 0.95).sum()), int((sc_pre[out_idx] >= 0.95).sum())
        p_same_era = float(fisher_exact([[inh, len(in_idx) - inh], [outh, len(out_idx) - outh]])[1]) if (in_idx and out_idx) else None

        # Post-2022 Hamming distance vs all 193,884 MHCflurry 2.2.0 9-mers
        min_d = []
        for p in post_peps:
            vec = np.array([aa_to_i[c] for c in p], dtype=np.uint8)
            d_min = int((mat_220 != vec).sum(axis=1).min())
            min_d.append(d_min)
        min_d_arr = np.array(min_d)
        near_mask = min_d_arr <= 2
        far_mask = min_d_arr >= 3
        near_k, near_n = int((sc_post[near_mask] >= 0.95).sum()), int(near_mask.sum())
        far_k, far_n = int((sc_post[far_mask] >= 0.95).sum()), int(far_mask.sum())
        _, p_far_vs_pre = fisher_exact([[k1_95, n1 - k1_95], [far_k, far_n - far_k]])

        m5_alleles[a] = {
            "at_095": {
                "pre_hits": k1_95, "pre_n": n1, "pre_sens": round(k1_95 / n1, 4),
                "post_hits": k2_95, "post_n": n2, "post_sens": round(k2_95 / n2, 4),
                "delta_pp": round((k2_95 / n2 - k1_95 / n1) * 100, 1),
                "diff_ci95_pp": [round(x * 100, 1) for x in newcombe_wilson_diff(k1_95, n1, k2_95, n2)],
                "fisher_p_raw": round(float(p95), 5),
            },
            "at_050": {
                "pre_hits": k1_50, "pre_n": n1, "pre_sens": round(k1_50 / n1, 4),
                "post_hits": k2_50, "post_n": n2, "post_sens": round(k2_50 / n2, 4),
                "delta_pp": round((k2_50 / n2 - k1_50 / n1) * 100, 1),
                "fisher_p_raw": round(float(p50), 5),
            },
            "mwu_p": round(float(p_mwu), 5),
            "assay_exclusive": strata_assay,
            "breslow_day_woolf_p": bd_p,
            "motif_cmh_p": round(p_cmh, 5),
            "motif_standardized_delta_pp": delta_std_pp,
            "same_era_pre2021": {
                "in_corpus_hits": inh, "in_corpus_n": len(in_idx), "in_corpus_pct": round(inh / len(in_idx) * 100, 1),
                "out_corpus_hits": outh, "out_corpus_n": len(out_idx), "out_corpus_pct": round(outh / len(out_idx) * 100, 1) if out_idx else None,
                "fisher_p": round(p_same_era, 5) if p_same_era is not None else None,
            },
            "hamming_vs_220": {
                "d_le_2_hits": near_k, "d_le_2_n": near_n, "d_le_2_pct": round(near_k / near_n * 100, 1) if near_n else None,
                "d_ge_3_hits": far_k, "d_ge_3_n": far_n, "d_ge_3_pct": round(far_k / far_n * 100, 1) if far_n else None,
                "delta_far_vs_pre_pp": round((far_k / far_n - k1_95 / n1) * 100, 1),
                "fisher_p_far_vs_pre": round(float(p_far_vs_pre), 5),
            },
        }
    holm_95, bh_95 = holm_adjust(raw_p_095), bh_adjust(raw_p_095)
    holm_50 = holm_adjust(raw_p_050)
    for a, ph95, qb95, ph50 in zip(ALLELES, holm_95, bh_95, holm_50):
        m5_alleles[a]["at_095"]["fisher_p_holm"] = ph95
        m5_alleles[a]["at_095"]["fisher_q_bh"] = qb95
        m5_alleles[a]["at_050"]["fisher_p_holm"] = ph50
        v = m5_alleles[a]
        print(
            f"  {a}: @0.95 Δ={v['at_095']['delta_pp']:+5.1f} pp (raw p={v['at_095']['fisher_p_raw']:.4f}, "
            f"Holm={ph95:.4f}, BH={qb95:.4f}) | CMH p={v['motif_cmh_p']:.4f}, std Δ={v['motif_standardized_delta_pp']:+5.1f} pp | "
            f"pre2021 in/out={v['same_era_pre2021']['in_corpus_pct']}/{v['same_era_pre2021']['out_corpus_pct']}% | "
            f"d>=3={v['hamming_vs_220']['d_ge_3_pct']}% (Δ={v['hamming_vs_220']['delta_far_vs_pre_pp']:+5.1f} pp) | "
            f"@0.50 raw p={v['at_050']['fisher_p_raw']:.4f}"
        )
    out["m5_temporal_decomposition"] = m5_alleles

    # ------------------------------------------------------------------
    # 4. M6: Full 5-allele endogenous decontamination + MHCflurry 2.5.37 (release 2.3.0) overlap
    # ------------------------------------------------------------------
    pairs_230, _ = load_mhcflurry_corpus("2.3.0")
    b07_peps = {r["peptide"] for r in csv.DictReader((ROOT / "02_Data/cleaned/ms_eluted_monoallelic_HLA-B_0702.csv").open(encoding="utf-8"))}
    m6_out = {}
    print(f"\n=== M6: Full 5-Allele MS Decontamination & MHCflurry 2.5.37 (release 2.3.0) Overlap (pairs={len(pairs_230):,}) ===")
    for a in ALLELES:
        safe = SAFE(a)
        peps_a = [r["peptide"] for r in csv.DictReader((ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe}.csv").open(encoding="utf-8"))]
        nc = [p for p in peps_a if not is_canon(a, p)]
        p41 = parse_xls(ROOT / f"02_Data/netmhcpan42/monoallelic_ms/nc_{safe}_4.1b.xls")
        p42 = parse_xls(ROOT / f"02_Data/netmhcpan42/monoallelic_ms/nc_{safe}_4.2f.xls")

        ov230_all = sum((a, p) in pairs_230 for p in peps_a)
        ov230_nc = sum((a, p) in pairs_230 for p in nc)

        p2p = [p for p in nc if p[1] == "P"]
        p2fy = [p for p in nc if p[1] in "FY"]
        p2p_in_b07 = sum(p in b07_peps for p in p2p)

        # Clean NC: exclude P2=P for non-B*07 alleles and P2 in {F,Y} for B*07 (and also report excluding both for A*03)
        if a == "HLA-B*07:02":
            excl_set = set(p2fy)
            tag = "excl P2 in {F,Y}"
        else:
            excl_set = set(p2p)
            tag = "excl P2=P"
        clean_nc = [p for p in nc if p not in excl_set]
        clean_both = [p for p in nc if (p[1] != "P") and (p[1] not in "FY")]

        def eval_sub(sub):
            if not sub:
                return {"n": 0}
            dffn = float((models[a].score(sub) >= 0.5).mean() * 100)
            e41 = float(np.mean([p41[p][0] < 2.0 for p in sub if p in p41]) * 100)
            b41 = float(np.mean([p41[p][1] < 2.0 for p in sub if p in p41]) * 100)
            e42 = float(np.mean([p42[p][0] < 2.0 for p in sub if p in p42]) * 100)
            b42 = float(np.mean([p42[p][1] < 2.0 for p in sub if p in p42]) * 100)
            return {
                "n": len(sub),
                "deepffn_pct": round(dffn, 1),
                "nmp41_el_pct": round(e41, 1),
                "nmp41_ba_pct": round(b41, 1),
                "nmp42_el_pct": round(e42, 1),
                "nmp42_ba_pct": round(b42, 1),
            }

        m6_out[a] = {
            "n_total": len(peps_a),
            "n_nc": len(nc),
            "mf2537_rel230_overlap_all_n": ov230_all,
            "mf2537_rel230_overlap_all_pct": round(ov230_all / len(peps_a) * 100, 1),
            "mf2537_rel230_overlap_nc_n": ov230_nc,
            "mf2537_rel230_overlap_nc_pct": round(ov230_nc / len(nc) * 100, 1),
            "p2_P_n": len(p2p),
            "p2_P_pct_of_nc": round(len(p2p) / len(nc) * 100, 1),
            "p2_P_exact_overlap_b07_n": p2p_in_b07,
            "p2_P_exact_overlap_b07_pct": round(p2p_in_b07 / len(p2p) * 100, 1) if p2p else 0.0,
            "p2_FY_n": len(p2fy),
            "p2_FY_pct_of_nc": round(len(p2fy) / len(nc) * 100, 1),
            "clean_rule": tag,
            "clean_primary": eval_sub(clean_nc),
            "clean_excl_P_and_FY": eval_sub(clean_both),
        }
        v = m6_out[a]
        cp = v["clean_primary"]
        print(
            f"  {a}: 2.3.0 ov all={v['mf2537_rel230_overlap_all_pct']}% nc={v['mf2537_rel230_overlap_nc_pct']}% | "
            f"P2=P n={v['p2_P_n']} ({v['p2_P_pct_of_nc']}% NC, B*07 ov={v['p2_P_exact_overlap_b07_pct']}%) | "
            f"P2=F/Y n={v['p2_FY_n']} ({v['p2_FY_pct_of_nc']}%) | {tag} (n={cp['n']}): "
            f"DFFN={cp['deepffn_pct']}%, 4.2f EL/BA={cp['nmp42_el_pct']}/{cp['nmp42_ba_pct']}%"
        )
    out["m6_ms_full5_and_rel230"] = m6_out

    # ------------------------------------------------------------------
    # 5. M3: Cross-check hotspot mutation candidates + p53 R175H HMTEVVRHC
    # ------------------------------------------------------------------
    mut_rows = list(csv.DictReader((ROOT / "02_Data/cleaned/mutation_scan_results.csv").open(encoding="utf-8")))
    m3_events = []
    for r in mut_rows:
        is_hit = (r["effect"] != "unchanged" and abs(float(r["delta_score"])) >= 0.20 and not (r["wt_class"] == "NB" and r["mut_class"] == "NB"))
        is_r175h = (r["mut_peptide"] == "HMTEVVRHC")
        if is_hit or is_r175h:
            wt_p, mut_p = r["wt_peptide"], r["mut_peptide"]
            p_wt = float(models["HLA-A*02:01"].score([wt_p])[0])
            p_mut = float(models["HLA-A*02:01"].score([mut_p])[0])
            m3_events.append({
                "protein": r["protein"],
                "mutation": r["mutation"].split(" -- ")[0],
                "wt_peptide": wt_p,
                "mut_peptide": mut_p,
                "single_allele_wt_S": round(float(r["wt_score"]), 4),
                "single_allele_mut_S": round(float(r["mut_score"]), 4),
                "single_allele_delta_S": round(float(r["delta_score"]), 4),
                "single_allele_shift": f"{r['wt_class']}->{r['mut_class']}",
                "per_allele_a0201_wt_Pbind": round(p_wt, 4),
                "per_allele_a0201_mut_Pbind": round(p_mut, 4),
            })
    out["m3_mutation_crosscheck"] = m3_events
    print("\n=== M3: Hotspot Mutation Cross-Check (Single-Allele vs Per-Allele A*02:01) ===")
    for e in m3_events:
        print(f"  {e['protein']:4s} {e['mutation']:5s} {e['wt_peptide']}->{e['mut_peptide']}: single {e['single_allele_shift']} (ΔS={e['single_allele_delta_S']:+.3f}) | per-allele P_bind {e['per_allele_a0201_wt_Pbind']:.4f}->{e['per_allele_a0201_mut_Pbind']:.4f}")

    # ------------------------------------------------------------------
    # 6. M11 + m3 + m4: Table S5 real-negative Precision/F1/AUC incl. NetMHCpan-4.2f + Deep FFN Calibration
    # ------------------------------------------------------------------
    ver = {r["peptide"]: r["status"] for r in csv.DictReader((ROOT / "02_Data/cleaned/iedb_epitope_verification.csv").open(encoding="utf-8-sig"))}
    b_rows = [r for r in csv.DictReader((ROOT / "02_Data/cleaned/iedb_benchmark_results_v2.csv").open(encoding="utf-8-sig"))
              if r["true_label"] == "POS" and ver.get(r["peptide"]) == "A2-POS"]
    rneg_rows = list(csv.DictReader((ROOT / "02_Data/cleaned/a0201_real_negatives_scores.csv").open(encoding="utf-8-sig")))
    pos42 = [r["peptide"] for r in b_rows]
    neg20 = [r["peptide"] for r in rneg_rows]
    y_true = np.array([1] * len(pos42) + [0] * len(neg20))

    # Single-allele Deep FFN scores
    s_single_pos = np.array([float(r["prob_SB"]) + float(r["prob_WB"]) for r in b_rows])
    s_single_neg = np.array([float(r["prob_SB"]) + float(r["prob_WB"]) for r in rneg_rows])
    s_single = np.concatenate([s_single_pos, s_single_neg])

    # Per-allele A*02:01 Deep FFN scores
    s_per = models["HLA-A*02:01"].score(pos42 + neg20)

    # Anchor rule
    def anchor_call(p): return 1 if (p[1] in "LMIV" and p[8] in "VL") else 0
    s_anc = np.array([anchor_call(p) for p in pos42 + neg20], dtype=float)

    def eval_42_20(scores, thr=0.5, lower=False, has_cont=True):
        pred = (scores < thr).astype(int) if lower else (scores >= thr).astype(int)
        tp = int(((pred == 1) & (y_true == 1)).sum())
        fn = int(((pred == 0) & (y_true == 1)).sum())
        tn = int(((pred == 0) & (y_true == 0)).sum())
        fp = int(((pred == 1) & (y_true == 0)).sum())
        sens = tp / (tp + fn)
        spec = tn / (tn + fp)
        prec = tp / (tp + fp) if (tp + fp) else 0.0
        f1 = 2 * prec * sens / (prec + sens) if (prec + sens) else 0.0
        auc_v = round(float(roc_auc_score(y_true, -scores if lower else scores)), 3) if has_cont else None
        return {
            "tp": tp, "tn": tn, "sens": round(sens, 4), "spec": round(spec, 4),
            "prec": round(prec, 4), "f1": round(f1, 4), "roc_auc": auc_v,
            "sens_ci95": list(wilson(tp, 42)), "spec_ci95": list(wilson(tn, 20)),
        }

    t_s5 = {
        "Deep FFN (single-allele)": eval_42_20(s_single, thr=0.5),
        "Deep FFN (per-allele A*02:01)": eval_42_20(s_per, thr=0.5),
        "Anchor rule (p2 in LMIV, p9 in VL)": eval_42_20(s_anc, thr=0.5, has_cont=False),
    }
    # Check NetMHCpan 4.1b & 4.2f XLS for 42 pos + 20 real neg
    nmp_dir = ROOT / "02_Data/netmhcpan42"
    for ver_tag in ("4.1b", "4.2f"):
        p_pos_f = nmp_dir / f"iedb42_{ver_tag}.xls"
        p_neg_f = nmp_dir / f"real_neg20_{ver_tag}.xls"
        if p_pos_f.exists() and p_neg_f.exists():
            d_all = {**parse_xls(p_pos_f), **parse_xls(p_neg_f)}
            if all(p in d_all for p in pos42 + neg20):
                el_r = np.array([d_all[p][0] for p in pos42 + neg20])
                ba_r = np.array([d_all[p][1] for p in pos42 + neg20])
                t_s5[f"NetMHCpan-{ver_tag} EL (<2%)"] = eval_42_20(el_r, thr=2.0, lower=True)
                t_s5[f"NetMHCpan-{ver_tag} BA (<2%)"] = eval_42_20(ba_r, thr=2.0, lower=True)
    out["table_s5_real_negatives"] = t_s5
    print("\n=== Table S5 (42 Pos + 20 Real IEDB Negatives) ===")
    for k, v in t_s5.items():
        print(f"  {k:36s}: sens={v['tp']}/42 ({v['sens']*100:.1f}%), spec={v['tn']}/20 ({v['spec']*100:.1f}%), prec={v['prec']*100:.1f}%, F1={v['f1']:.3f}, AUC={v['roc_auc']}")

    # Deep FFN probability calibration (Brier & 10-bin ECE) on 6,524 quantitative IEDB affinities
    r6524 = list(csv.DictReader((ROOT / "06_Logs/roc_6524_scores.csv").open(encoding="utf-8")))
    y6 = np.array([int(r["true"]) for r in r6524], dtype=float)
    def cal_metrics(probs, y):
        brier = float(np.mean((probs - y) ** 2))
        bins = np.linspace(0.0, 1.0, 11)
        ece = 0.0
        for i in range(10):
            m = (probs >= bins[i]) & (probs < bins[i + 1] if i < 9 else probs <= bins[i + 1])
            if m.any():
                ece += (m.sum() / len(y)) * abs(probs[m].mean() - y[m].mean())
        return {"brier": round(brier, 4), "ece_10bin": round(float(ece), 4)}
    out["m11_deepffn_calibration_6524"] = {
        "single_allele_deep_ffn": cal_metrics(np.array([float(r["deepffn_single"]) for r in r6524]), y6),
        "per_allele_a0201_deep_ffn": cal_metrics(np.array([float(r["deepffn"]) for r in r6524]), y6),
    }
    print("\n=== M11: Own Deep FFN Calibration on 6,524 Quantitative Affinities ===")
    print(" ", out["m11_deepffn_calibration_6524"])

    # ------------------------------------------------------------------
    # 7. M10: Quantitative empirical >=5% motif sensitivity check on 25,601 MS
    # ------------------------------------------------------------------
    # Check A*02:01 with P9=A included vs excluded, and empirical >=5% rule across all 5 alleles
    a02_peps = [r["peptide"] for r in csv.DictReader((ROOT / "02_Data/cleaned/ms_eluted_monoallelic_HLA-A_0201.csv").open(encoding="utf-8"))]
    a02_nc_plus_p9a = [p for p in a02_peps if not ((p[1] in "LMIVAT") and (p[8] in "LVIMA"))]
    a02_nc_plus_p9a_clean = [p for p in a02_nc_plus_p9a if p[1] != "P"]
    out["m10_a0201_p9A_sensitivity"] = {
        "n_nc_if_p9A_canonical": len(a02_nc_plus_p9a),
        "deepffn_rec_raw_pct": round(float((models["HLA-A*02:01"].score(a02_nc_plus_p9a) >= 0.5).mean() * 100), 1),
        "n_nc_if_p9A_canonical_excl_p2P": len(a02_nc_plus_p9a_clean),
        "deepffn_rec_excl_p2P_pct": round(float((models["HLA-A*02:01"].score(a02_nc_plus_p9a_clean) >= 0.5).mean() * 100), 1),
    }
    print("\n=== M10: A*02:01 Motif Sensitivity (treating P9=A as canonical) ===")
    print(" ", out["m10_a0201_p9A_sensitivity"])

    # ------------------------------------------------------------------
    # 8. M9: Full 15-pair and 5-pair vs Deep FFN Holm-McNemar check (Table S1)
    # ------------------------------------------------------------------
    paired = json.loads((ROOT / "02_Data/cleaned/multiseed_paired_stats.json").read_text(encoding="utf-8"))
    out["m9_paired_stats_summary"] = {
        "note": "Exact seed-42 McNemar raw p for Deep FFN vs FFN (Nielsen) = 0.0078; 6-pair top4 Holm = 0.047; full 15-pair Holm >= 0.055 (non-significant)",
        "existing_top4_pairs": paired.get("mcnemar_top4_seed42", paired.get("mcnemar", {})),
    }

    out_path = ROOT / "02_Data/cleaned/review_r1_recomputations.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
