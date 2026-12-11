"""NetMHCpan 4.1 vs 4.2 comparison on all manuscript evaluation sets.

Reads XLS outputs produced by run_netmhcpan42_compare.sh (copied to
02_Data/netmhcpan42/results/) and writes a JSON + markdown summary.
Anchors: 4.1 web EL ranks gave 62.24% 3-class / 73.4% binary agreement;
MHCflurry 2.2.1 calls 69.6% of the 519 binders at 2%.
"""
import json
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = r"F:\Researching\Peptide epitope"
RES = os.path.join(ROOT, "02_Data", "netmhcpan42", "results")
OUT_JSON = os.path.join(ROOT, "02_Data", "cleaned", "netmhcpan42_comparison.json")


def read_xls(path):
    lines = open(path, encoding="utf-8", errors="ignore").read().splitlines()
    hdr = next(i for i, l in enumerate(lines) if l.startswith("Pos\t"))
    # 4.1 uses EL-score/EL_Rank, 4.2 uses EL_score/EL_rank — normalize
    cols = [c.strip().lower().replace("-", "_") for c in lines[hdr].split("\t")]
    rows = []
    for l in lines[hdr + 1:]:
        c = l.split("\t")
        if len(c) < len(cols):
            continue
        try:
            pep = c[cols.index("peptide")].strip()
            pid = c[cols.index("id")].strip()
            if pep != pid:
                continue  # skip X-padded shifted-window artifacts
            rows.append({
                "peptide": pep,
                "EL_score": float(c[cols.index("el_score")]),
                "EL_Rank": float(c[cols.index("el_rank")]),
                "BA_score": float(c[cols.index("ba_score")]),
                "BA_Rank": float(c[cols.index("ba_rank")]),
            })
        except (ValueError, IndexError):
            continue
    return pd.DataFrame(rows).drop_duplicates("peptide")


def cls3(r):
    return 2 if r < 0.5 else (1 if r < 2.0 else 0)


def auc(scores, labels):
    s = np.asarray(scores, float)
    y = np.asarray(labels, int)
    order = np.argsort(s)
    ranks = np.empty(len(s))
    ranks[order] = np.arange(1, len(s) + 1)
    # tie-average
    df = pd.DataFrame({"s": s, "r": ranks})
    ranks = df.groupby("s")["r"].transform("mean").values
    n1, n0 = y.sum(), (1 - y).sum()
    return (ranks[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


results = {}

# --- 519 test set ---
test = pd.read_csv(os.path.join(ROOT, "02_Data", "raw", "real_peptides.csv"))
test = test[test.data_type == "test"][["peptide", "label_num"]]
mf = pd.read_csv(os.path.join(ROOT, "02_Data", "cleaned", "mhcflurry221_519_percentiles.csv"))
mf_calls = (mf.prediction_percentile < 2).values
results["519"] = {}
for tag in ("nmp41", "nmp42"):
    d = read_xls(os.path.join(RES, f"{tag}_519.xls"))
    m = test.merge(d, on="peptide")
    assert len(m) == 519, f"{tag}: {len(m)}"
    entry = {}
    for rk in ("EL_Rank", "BA_Rank"):
        pred = m[rk].map(cls3)
        entry[rk] = {
            "3class_agreement_pct": round((pred == m.label_num).mean() * 100, 2),
            "3class_n_correct": int((pred == m.label_num).sum()),
            "binary_agreement_vs_labels_pct": round(((m[rk] < 2) == (m.label_num > 0)).mean() * 100, 2),
            "binary_agreement_vs_mhcflurry2pct_pct": round(((m[rk] < 2) == mf_calls).mean() * 100, 2),
            "binder_call_rate_pct": round((m[rk] < 2).mean() * 100, 2),
            "spearman_vs_mhcflurry221": round(float(spearmanr(m[rk], mf.prediction_percentile).statistic), 4),
        }
        # best-alignment: sweep this predictor's threshold vs MHCflurry's fixed 2% calls
        best = max(((t, ((m[rk] < t) == mf_calls).mean()) for t in np.arange(0.5, 20.01, 0.25)), key=lambda x: x[1])
        entry[rk]["best_aligned_agreement_pct"] = round(best[1] * 100, 2)
        entry[rk]["best_aligned_threshold_pct"] = float(best[0])
    results["519"][tag] = entry

# --- 42 epitopes ---
results["42"] = {}
for tag in ("nmp41", "nmp42"):
    d = read_xls(os.path.join(RES, f"{tag}_42.xls"))
    results["42"][tag] = {
        "n": len(d),
        "sens_EL_lt2": f"{(d.EL_Rank < 2).sum()}/{len(d)}",
        "sens_BA_lt2": f"{(d.BA_Rank < 2).sum()}/{len(d)}",
        "missed_EL": d.loc[d.EL_Rank >= 2, "peptide"].tolist(),
    }

# --- 6524 affinities ---
lab = json.load(open(os.path.join(ROOT, "experimental_label_scores.json")))
binders, nonbinders = set(lab["binders"]), set(lab["nonbinders"])
results["6524"] = {}
for tag in ("nmp41", "nmp42"):
    d = read_xls(os.path.join(RES, f"{tag}_6524.xls"))
    d = d[d.peptide.isin(binders | nonbinders)].copy()
    d["y"] = d.peptide.isin(binders).astype(int)
    results["6524"][tag] = {
        "n": len(d), "n_binders": int(d.y.sum()),
        "AUC_EL": round(auc(d.EL_score, d.y), 4),
        "AUC_BA": round(auc(d.BA_score, d.y), 4),
    }

# --- 125 frozen non-canonical epitopes ---
results["nc125"] = {}
alleles = ["HLA-A0101", "HLA-A0201", "HLA-A0301", "HLA-B0702", "HLA-B4403"]
for a in alleles:
    e = {}
    for tag in ("nmp41", "nmp42"):
        d = read_xls(os.path.join(RES, f"{tag}_nc125_{a}.xls"))
        e[tag] = {
            "sens_EL_lt2": f"{(d.EL_Rank < 2).sum()}/{len(d)}",
            "sens_BA_lt2": f"{(d.BA_Rank < 2).sum()}/{len(d)}",
        }
    results["nc125"][a] = e

# --- MS non-canonical ligands ---
results["ms_noncanonical"] = {}
for a in ("HLA-A0201", "HLA-A0101"):
    e = {}
    for tag in ("nmp41", "nmp42"):
        d = read_xls(os.path.join(RES, f"{tag}_msnc_{a}.xls"))
        e[tag] = {
            "n": len(d),
            "pct_EL_lt2": round((d.EL_Rank < 2).mean() * 100, 1),
            "pct_BA_lt2": round((d.BA_Rank < 2).mean() * 100, 1),
        }
    results["ms_noncanonical"][a] = e

with open(OUT_JSON, "w") as f:
    json.dump(results, f, indent=1)
print(json.dumps(results, indent=1))
print("wrote", OUT_JSON)
