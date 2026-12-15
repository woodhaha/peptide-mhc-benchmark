#!/usr/bin/env python3
"""Recompute 6,524 experimental-affinity benchmark with verified encoders & MHCflurry versions.

Fixes Round-1 audit defects:
  1. Scores single-allele Deep_FFN.keras and per-allele deep_ffn_HLA-A_0201.keras
     using the true symmetric BLOSUM62 encoder (BLOSUM62[W,H] = -2).
  2. Scores MHCflurry 2.2.1 (June 2020 weights, matching study labeler) via
     .venv-nmp221 and records exact version metadata in JSON & CSV.
  3. Computes exact ROC AUCs, bootstrap 95% CIs (2,000 resamples), sensitivity &
     specificity at threshold 0.5, and writes 06_Logs/roc_6524_scores.csv +
     02_Data/cleaned/benchmark_6524_verified.json.

Usage:
  1) python scripts/recompute_6524_benchmark.py --mhcflurry-only  # in MHCflurry 2.2.1 env
  2) KERAS_BACKEND=torch python scripts/recompute_6524_benchmark.py --models
"""
import argparse, csv, json, sys
from pathlib import Path
import numpy as np
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "03_Analysis"))
from blosum_utils import encode_blosum

MHC_CACHE = ROOT / "02_Data/cleaned/mhcflurry221_6524_affinities.json"
ROC_CSV = ROOT / "06_Logs/roc_6524_scores.csv"
OUT_JSON = ROOT / "02_Data/cleaned/benchmark_6524_verified.json"


def load_6524():
    d = json.loads((ROOT / "experimental_label_scores.json").read_text(encoding="utf-8"))
    binders = list(d["binders"].keys())
    nonbinders = list(d["nonbinders"].keys())
    peps = binders + nonbinders
    y = np.array([1] * len(binders) + [0] * len(nonbinders), dtype=int)
    return binders, nonbinders, peps, y


def boot_auc_ci(y, score, n_boot=2000, seed=42):
    rng = np.random.RandomState(seed)
    n = len(y)
    aucs = []
    for _ in range(n_boot):
        idx = rng.randint(0, n, size=n)
        if len(np.unique(y[idx])) < 2:
            continue
        aucs.append(roc_auc_score(y[idx], score[idx]))
    lo, hi = np.percentile(aucs, [2.5, 97.5])
    return round(float(lo), 4), round(float(hi), 4)


def run_mhcflurry():
    import mhcflurry
    from mhcflurry import Class1AffinityPredictor
    _, _, peps, _ = load_6524()
    pred = Class1AffinityPredictor.load()
    aff = pred.predict(peptides=peps, alleles=["HLA-A*02:01"] * len(peps))
    pct = pred.predict_to_dataframe(peptides=peps, allele="HLA-A*02:01")["prediction_percentile"].to_numpy()
    payload = {
        "mhcflurry_version": mhcflurry.__version__,
        "n_peptides": len(peps),
        "affinity_nM": {p: round(float(a), 4) for p, a in zip(peps, aff)},
        "percentile_rank": {p: round(float(r), 4) for p, r in zip(peps, pct)},
    }
    MHC_CACHE.write_text(json.dumps(payload), encoding="utf-8")
    print(f"Saved {MHC_CACHE} (mhcflurry {mhcflurry.__version__}, n={len(peps)})", flush=True)


def run_models():
    import keras
    binders, nonbinders, peps, y = load_6524()
    X = encode_blosum(peps)

    m_single = keras.models.load_model(ROOT / "03_Analysis/models/Deep_FFN.keras", compile=False)
    p_single = m_single.predict(X, verbose=0)
    s_single = p_single[:, 1] + p_single[:, 2]

    m_per = keras.models.load_model(ROOT / "models/deep_ffn_HLA-A_0201.keras", compile=False)
    p_per = m_per.predict(X, verbose=0)
    s_per = p_per[:, 1] + p_per[:, 2]

    mhc = json.loads(MHC_CACHE.read_text(encoding="utf-8"))
    aff221 = np.array([mhc["affinity_nM"][p] for p in peps], dtype=float)
    pct221 = np.array([mhc["percentile_rank"][p] for p in peps], dtype=float)

    def summarize(name, sc, higher_is_binder=True, thr=0.5):
        s_roc = sc if higher_is_binder else -sc
        auc_val = float(roc_auc_score(y, s_roc))
        ci = boot_auc_ci(y, s_roc)
        res = {"auc": round(auc_val, 4), "auc_ci95": list(ci)}
        if thr is not None:
            pred_bin = (sc >= thr) if higher_is_binder else (sc <= thr)
            sens = float(pred_bin[y == 1].mean())
            spec = float((~pred_bin[y == 0]).mean())
            res.update({"threshold": thr, "sens": round(sens, 4), "spec": round(spec, 4)})
        print(f"  {name:28s}: AUC={res['auc']:.4f} CI{res['auc_ci95']} sens={res.get('sens')} spec={res.get('spec')}", flush=True)
        return res

    summary = {
        "n_binders": len(binders),
        "n_nonbinders": len(nonbinders),
        "n_total": len(peps),
        "mhcflurry_version": mhc["mhcflurry_version"],
        "models": {
            "single_allele_Deep_FFN": summarize("Deep_FFN (single-allele)", s_single, True, 0.5),
            "per_allele_A0201_Deep_FFN": summarize("Deep_FFN (per-allele A*02:01)", s_per, True, 0.5),
            "mhcflurry_221_affinity_nM": summarize(f"MHCflurry {mhc['mhcflurry_version']} affinity", aff221, False, 500.0),
            "mhcflurry_221_pct_rank": summarize(f"MHCflurry {mhc['mhcflurry_version']} pct_rank", pct221, False, 2.0),
        },
    }
    OUT_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Update experimental_label_scores*.json and roc_6524_scores.csv cleanly
    nb = len(binders)
    (ROOT / "experimental_label_scores.json").write_text(json.dumps({
        "binders": {p: round(float(v), 4) for p, v in zip(binders, s_per[:nb])},
        "nonbinders": {p: round(float(v), 4) for p, v in zip(nonbinders, s_per[nb:])},
    }, indent=1), encoding="utf-8")
    (ROOT / "experimental_label_scores_deepffn.json").write_text(json.dumps({
        "binders": {p: round(float(v), 4) for p, v in zip(binders, s_single[:nb])},
        "nonbinders": {p: round(float(v), 4) for p, v in zip(nonbinders, s_single[nb:])},
    }, indent=1), encoding="utf-8")

    with ROC_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["peptide", "true", "deepffn_single", "deepffn", "mhcflurry_affinity_nM", "mhcflurry_pct_rank"])
        for p, t, s1, s2, a, r in zip(peps, y, s_single, s_per, aff221, pct221):
            w.writerow([p, int(t), round(float(s1), 6), round(float(s2), 6), round(float(a), 4), round(float(r), 4)])
    print(f"Wrote {OUT_JSON} and {ROC_CSV}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mhcflurry-only", action="store_true")
    ap.add_argument("--models", action="store_true")
    args = ap.parse_args()
    if args.mhcflurry_only:
        run_mhcflurry()
    if args.models:
        run_models()


if __name__ == "__main__":
    main()
