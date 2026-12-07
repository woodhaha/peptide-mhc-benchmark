#!/usr/bin/env python3
"""Score the per-allele Deep FFN on large MS-eluted HLA-I ligand sets.

Quantifies the binding-vs-presentation gap: how many experimentally-eluted ligands
does an affinity-trained model recognise (score >= 0.5), overall and split by
canonical vs non-canonical anchor motif.
"""
import csv, sys, numpy as np
sys.path.insert(0, ".")
from pmhcbenchmark.numpy_model import load_numpy_models
from pmhcbenchmark.predictor import ALLELES

MOTIFS = {
    "HLA-A*02:01": {"p2": "LMIVAT", "p9": "LVIM"},
    "HLA-A*01:01": {"p3": "DE", "p9": "YF"},
    "HLA-A*03:01": {"p2": "LVIM", "p9": "KR"},
    "HLA-B*07:02": {"p2": "P", "p9": "LIMF"},
    "HLA-B*44:03": {"p2": "ED", "p9": "FWYL"},
}


def is_canonical(pep, m):
    if "p2" in m and pep[1] not in m["p2"]:
        return False
    if "p3" in m and pep[2] not in m["p3"]:
        return False
    if "p9" in m and pep[8] not in m["p9"]:
        return False
    return True


def safe(a):
    return a.replace("*", "_").replace(":", "")


models = load_numpy_models("pmhc_models.npz")
rows_out = []
print(f"{'allele':16} {'n':>6} {'rec%':>7} {'canon_rec%':>12} {'noncanon_rec%':>14} {'missed':>7}")
for a in ALLELES:
    f = f"02_Data/cleaned/ms_eluted_{safe(a)}.csv"
    peps = [r["peptide"] for r in csv.DictReader(open(f, encoding="utf-8"))]
    scores = np.concatenate([models[a].score(peps[i:i + 5000]) for i in range(0, len(peps), 5000)])
    rec = scores >= 0.5
    canon = np.array([is_canonical(p, MOTIFS[a]) for p in peps])
    n = len(peps)
    n_c = int(canon.sum()); n_nc = n - n_c
    rec_c = rec[canon].mean() * 100 if n_c else float("nan")
    rec_nc = rec[~canon].mean() * 100 if n_nc else float("nan")
    rows_out.append({"allele": a, "n": n, "n_canon": n_c, "n_noncanon": n_nc,
                     "rec_pct": round(rec.mean() * 100, 2),
                     "rec_canon_pct": round(rec_c, 2), "rec_noncanon_pct": round(rec_nc, 2)})
    print(f"{a:16} {n:6d} {rec.mean()*100:6.1f}% {rec_c:11.1f}% {rec_nc:13.1f}% {int((~rec).sum()):7d}")

with open("02_Data/cleaned/ms_eluted_recognition.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=rows_out[0].keys())
    w.writeheader(); w.writerows(rows_out)
print("\nwrote 02_Data/cleaned/ms_eluted_recognition.csv")
