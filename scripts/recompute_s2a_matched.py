#!/usr/bin/env python3
"""Recompute Figure S2A multi-predictor alignment on the EXACT shared intersection using the unified 5-allele motif.

Intersects all four predictors (Deep FFN, MHCflurry 2.2.1, MUNIS, BigMHC) on the exact same
five-allele IEDB positives and stratifies them strictly by the manuscript's unified, symmetric
five-allele canonical motif definition (is_canonical_unified, Table 3 Item 4), scoring Deep FFN
with the pure-NumPy symmetric-BLOSUM62 per-allele models (pmhcbenchmark/data/pmhc_models.npz).
"""
import csv, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scipy.stats import norm
from pmhcbenchmark.numpy_model import load_numpy_models


def is_canonical_unified(allele: str, pep: str) -> bool:
    p2, p3, p9 = pep[1], pep[2], pep[8]
    if allele == "HLA-A*02:01":
        return (p2 in "LMIVAT") and (p9 in "LVIM")
    if allele == "HLA-A*01:01":
        return ((p2 in "TS") or (p3 in "DE")) and (p9 in "YF")
    if allele == "HLA-A*03:01":
        return (p2 in "LVIMTAS") and (p9 in "KRYH")
    if allele == "HLA-B*07:02":
        return (p2 == "P") and (p9 in "LIMFV")
    if allele == "HLA-B*44:03":
        return (p2 in "ED") and (p9 in "FWYLIMV")
    raise ValueError(allele)


def wilson(k, n, z=float(norm.ppf(0.975))):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, c - h), 4), round(min(1.0, c + h), 4)


def main():
    d = json.loads((ROOT / "06_Logs/type_ab_dataset.json").read_text(encoding="utf-8"))
    labels = {}
    for a, v in d["alleles"].items():
        for e in v["entries"]:
            labels[(a, e["peptide"])] = e["type"]

    # Score newly retrained per-allele Deep FFN via packaged pure-NumPy weights
    models = load_numpy_models()
    dffn = {}
    by_allele = {}
    for (a, p), t in labels.items():
        if t in ("canonical", "type_b"):
            by_allele.setdefault(a, []).append(p)
    for a, peps in by_allele.items():
        sc = models[a].score(peps)
        for p, s in zip(peps, sc):
            dffn[(a, p)] = float(s)

    mhc_raw = json.loads((ROOT / "06_Logs/type_ab_mhcflurry_scores.json").read_text(encoding="utf-8"))
    mhcflurry = {(a, p): float(s) for a, inner in mhc_raw.items() for p, s in inner.items()}

    munis = {}
    lines = (ROOT / "05_Submission/munis_results/munis_typeab_scores.csv").read_text(encoding="utf-8").splitlines()
    for r in csv.DictReader(lines[1:]):
        munis[(r["mhc"], r["pep"])] = float(r["score"])

    bigmhc = {}
    for f in ["A0101", "A0201", "A0301", "B0702", "B4403"]:
        for r in csv.DictReader((ROOT / f"06_Bioinformatics_Submission/data_package/bigmhc_results/{f}.prd").open(encoding="utf-8")):
            bigmhc[(r["mhc"], r["pep"])] = float(r["BigMHC_EL"])

    preds = {
        "Deep FFN": (dffn, True),
        "MHCflurry 2.2.1": (mhcflurry, False),  # lower nM = stronger binder
        "MUNIS": (munis, True),
        "BigMHC": (bigmhc, True),
    }

    # Exact shared intersection across ALL 4 predictors, stratified strictly by is_canonical_unified
    common_keys = set(dffn) & set(mhcflurry) & set(munis) & set(bigmhc)
    canon_keys = sorted(k for k in common_keys if is_canonical_unified(k[0], k[1]))
    noncanon_keys = sorted(k for k in common_keys if not is_canonical_unified(k[0], k[1]))
    print(f"Matched 4-predictor unified-motif intersection: canonical n={len(canon_keys)}, non-canonical n={len(noncanon_keys)}")

    out = {
        "motif_definition": "unified_symmetric_5allele",
        "alignment_mode": "per_allele_95pct_canonical",
        "n_total_matched": len(common_keys),
        "n_canonical_matched": len(canon_keys),
        "n_anchor_violating_matched": len(noncanon_keys),
        "per_allele_counts": {
            a: {
                "canonical": sum(1 for al, _ in canon_keys if al == a),
                "anchor_violating": sum(1 for al, _ in noncanon_keys if al == a),
            }
            for a in sorted(by_allele)
        },
        "predictors": {},
        "predictors_pooled_reference": {},
    }

    alleles_sorted = sorted(by_allele)
    for name, (score_map, higher) in preds.items():
        # Per-allele 95%-canonical sensitivity alignment (prevents cross-allele scale bias)
        can_hits_all, nc_hits_all = [], []
        per_allele_out = {}
        macro_nc = []
        for a in alleles_sorted:
            c_keys_a = [k for k in canon_keys if k[0] == a]
            nc_keys_a = [k for k in noncanon_keys if k[0] == a]
            can_a = np.array([score_map[k] for k in c_keys_a], dtype=float)
            nc_a = np.array([score_map[k] for k in nc_keys_a], dtype=float)
            thr_a = float(np.quantile(can_a, 0.05 if higher else 0.95))
            c_hit_a = (can_a >= thr_a) if higher else (can_a <= thr_a)
            nc_hit_a = (nc_a >= thr_a) if higher else (nc_a <= thr_a)
            can_hits_all.append(c_hit_a)
            nc_hits_all.append(nc_hit_a)
            k_a = int(nc_hit_a.sum())
            sens_a = k_a / len(nc_a) if len(nc_a) else 0.0
            macro_nc.append(sens_a)
            per_allele_out[a] = {
                "aligned_threshold": round(thr_a, 5),
                "canonical_sens_achieved": round(float(c_hit_a.mean()), 4),
                "anchor_violating_sens": round(sens_a, 4),
                "anchor_violating_hits": k_a,
                "anchor_violating_n": len(nc_a),
                "anchor_violating_ci95": list(wilson(k_a, len(nc_a))),
            }

        can_hit = np.concatenate(can_hits_all)
        nc_hit = np.concatenate(nc_hits_all)
        nc_k = int(nc_hit.sum())
        nc_sens = nc_k / len(nc_hit)
        lo, hi = wilson(nc_k, len(nc_hit))
        out["predictors"][name] = {
            "alignment": "per_allele",
            "canonical_sens_achieved": round(float(can_hit.mean()), 4),
            "anchor_violating_sens": round(nc_sens, 4),
            "anchor_violating_macro_sens": round(float(np.mean(macro_nc)), 4),
            "anchor_violating_hits": nc_k,
            "anchor_violating_ci95": [lo, hi],
            "per_allele": per_allele_out,
        }
        print(f"  [per-allele] {name:16s}: canon={can_hit.mean():.4f} | micro-NC={nc_sens:.4f} ({nc_k}/{len(nc_hit)}, CI {lo:.3f}-{hi:.3f}) | macro-NC={np.mean(macro_nc):.4f}")

        # Retain pooled-threshold reference for transparency
        can_p = np.array([score_map[k] for k in canon_keys], dtype=float)
        nc_p = np.array([score_map[k] for k in noncanon_keys], dtype=float)
        thr_p = float(np.quantile(can_p, 0.05 if higher else 0.95))
        nc_hit_p = (nc_p >= thr_p) if higher else (nc_p <= thr_p)
        out["predictors_pooled_reference"][name] = {
            "aligned_threshold": round(thr_p, 5),
            "anchor_violating_sens": round(float(nc_hit_p.mean()), 4),
            "anchor_violating_hits": int(nc_hit_p.sum()),
        }

    out_path = ROOT / "02_Data/cleaned/s2a_matched_alignment.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
