#!/usr/bin/env python3
"""Frozen temporal holdout — rebut rejection #3 (label circularity).

MHCflurry 2.x trained on IEDB up to ~2021. Score epitopes published 2022+
(unseen by the labeler) vs pre-2021 (in-distribution). If sensitivity holds on
post-2022, the model's performance is not a training-era artifact.

Freezes the fetched epitopes (so the benchmark is reproducible), then scores the
per-allele Deep FFN on pre2021 vs post2022 buckets for all 5 alleles.

Usage: KERAS_BACKEND=torch python src/rerun_temporal_holdout.py
"""
import json, os, urllib.request, urllib.parse, collections
import numpy as np

AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
BASE = "https://query-api.iedb.org/mhc_export"
SAFE = lambda a: a.replace("*", "_").replace(":", "")
ALLELES = ["HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]

BLOSUM62 = np.array([
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2, 2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
], dtype=np.float32)
BLOSUM62_NORM = np.array([(row-row.min())/(row.max()-row.min()+1e-8) for row in BLOSUM62])

FROZEN = "02_Data/cleaned/temporal_holdout_frozen.json"

def encode(pep):
    v = []
    for aa in pep:
        if aa not in AA_ORDER: aa = 'A'
        v.extend(BLOSUM62_NORM[AA_ORDER.index(aa)].tolist())
    return np.array(v, dtype=np.float32)

def fetch(allele):
    q = urllib.parse.urlencode({
        "select": "epitope__name,reference__date",
        "mhc_restriction__name": f"eq.{allele}",
        "epitope__object_type": "eq.Linear peptide",
        "assay__qualitative_measurement": "eq.Positive",
    }, safe="*")
    req = urllib.request.Request(BASE + "?" + q, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)

def bucket_of(date):
    yr = str(date or "")[:4]
    if yr and yr >= "2022": return "post2022"
    if yr and yr < "2021": return "pre2021"
    return "mid"

def main():
    import keras
    frozen = {}
    if os.path.exists(FROZEN):
        frozen = json.load(open(FROZEN, encoding="utf-8"))
    else:
        for a in ALLELES:
            by = {"pre2021": [], "post2022": []}
            seen = set()
            for x in fetch(a):
                n = x.get("epitope__name")
                if not n or len(n) != 9 or n in seen: continue
                if max(n.count(c) for c in set(n)) >= 4: continue
                b = bucket_of(x.get("reference__date"))
                if b in by and len(by[b]) < 200:
                    by[b].append(n); seen.add(n)
            frozen[a] = by
        json.dump(frozen, open(FROZEN, "w", encoding="utf-8"), indent=1)

    out = {}
    for a in ALLELES:
        m = keras.models.load_model(f"models/deep_ffn_{SAFE(a)}.keras", compile=False)
        res = {}
        for bucket in ["pre2021", "post2022"]:
            peps = frozen[a][bucket]
            if not peps:
                res[bucket] = {"n": 0}; continue
            X = np.array([encode(p) for p in peps], dtype=np.float32)
            probs = m.predict(X, verbose=0)
            scores = probs[:, 1] + probs[:, 2]
            res[bucket] = {
                "n": len(peps),
                "sens@0.5": round(float((scores >= 0.5).mean()), 3),
                "sens@0.9": round(float((scores >= 0.9).mean()), 3),
                "sens@0.95": round(float((scores >= 0.95).mean()), 3),
            }
        out[a] = res
        print(a, "pre2021", res.get("pre2021"), "post2022", res.get("post2022"))

    json.dump(out, open("06_Logs/temporal_holdout_results.json", "w", encoding="utf-8"), indent=1)
    print("\nsaved 06_Logs/temporal_holdout_results.json")

if __name__ == "__main__":
    main()
