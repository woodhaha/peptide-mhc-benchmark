import sys, csv, json, numpy as np
sys.path.insert(0, '.')
from pmhcbenchmark.numpy_model import load_numpy_models

MOTIFS = {
    "HLA-A*02:01": {"p2": "LMIVAT", "p9": "LVIM"},
    "HLA-A*01:01": {"p3": "DE", "p9": "YF"},
    "HLA-A*03:01": {"p2": "LVIM", "p9": "KR"},
    "HLA-B*07:02": {"p2": "P", "p9": "LIMF"},
    "HLA-B*44:03": {"p2": "ED", "p9": "FWYL"},
}

def is_canon(pep, m):
    if "p2" in m and pep[1] not in m["p2"]: return False
    if "p3" in m and pep[2] not in m["p3"]: return False
    if "p9" in m and pep[8] not in m["p9"]: return False
    return True

def fname(a):
    return a.replace('*', '_').replace(':', '')

def main():
    print("loading models...", flush=True)
    models = load_numpy_models("pmhc_models.npz")
    TH = [0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95]
    print("allele | n | canon@0.5 | noncanon@" + " ".join(f"{t:.2f}" for t in TH), flush=True)
    results = {}
    for a in sorted(models.keys()):
        try:
            path = f"02_Data/cleaned/ms_eluted_{fname(a)}.csv"
            peps = [r['peptide'] for r in csv.DictReader(open(path, encoding='utf-8-sig'))]
            m = MOTIFS[a]
            canon_flag = np.array([is_canon(p, m) for p in peps])
            scores = np.concatenate([models[a].score(peps[i:i+5000]) for i in range(0, len(peps), 5000)])
            c = scores[canon_flag]; nc = scores[~canon_flag]
            canon05 = float((c >= 0.5).mean() * 100)
            ncs = [float((nc >= t).mean() * 100) for t in TH]
            results[a] = {
                'n': len(peps),
                'n_canonical': int(canon_flag.sum()),
                'n_noncanonical': int((~canon_flag).sum()),
                'canon@0.5': canon05,
                'noncanon@threshold': {f"{t:.2f}": ncs[i] for i, t in enumerate(TH)},
            }
            print(f"{a} | {len(peps)} | {canon05:.1f} | " + " ".join(f"{x:.1f}" for x in ncs), flush=True)
        except Exception as e:
            import traceback; traceback.print_exc(); print(f"ERROR on {a}: {e}", flush=True)
    json.dump(results, open('02_Data/cleaned/ms_threshold_sweep.json', 'w'), indent=1)
    print("DONE -> 02_Data/cleaned/ms_threshold_sweep.json", flush=True)

if __name__ == "__main__":
    main()
