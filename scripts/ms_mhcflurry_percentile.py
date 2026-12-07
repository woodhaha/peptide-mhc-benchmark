import sys, csv, json
import numpy as np
import pandas as pd

import mhcflurry
from mhcflurry import Class1AffinityPredictor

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
    outfile = sys.argv[1] if len(sys.argv) > 1 else '02_Data/cleaned/ms_mhcflurry_percentile.json'
    print(f"loading mhcflurry {mhcflurry.__version__} predictor...", flush=True)
    p = Class1AffinityPredictor.load()
    out = {}
    for a in sorted(MOTIFS.keys()):
        path = f"02_Data/cleaned/ms_eluted_{fname(a)}.csv"
        peps = [r['peptide'] for r in csv.DictReader(open(path, encoding='utf-8-sig'))]
        peps = [x for x in peps if len(x) == 9 and all('A' <= c <= 'Z' for c in x)]
        m = MOTIFS[a]
        canon = np.array([is_canon(x, m) for x in peps])
        # score in chunks
        percentiles = np.empty(len(peps))
        CH = 2000
        for i in range(0, len(peps), CH):
            chunk = peps[i:i+CH]
            df = p.predict_to_dataframe(chunk, alleles=[a]*len(chunk),
                                        include_percentile_ranks=True,
                                        include_confidence_intervals=False)
            percentiles[i:i+CH] = df['prediction_percentile'].values
            print(f"  {a}: scored {min(i+CH, len(peps))}/{len(peps)}", flush=True)
        pc = percentiles[canon]; pnc = percentiles[~canon]
        def dist(x):
            if len(x) == 0: return None
            return {
                'n': int(len(x)),
                'median_pct': float(np.median(x)),
                'pct_le_0.5': float((x <= 0.5).mean() * 100),
                'pct_le_2.0': float((x <= 2.0).mean() * 100),
                'pct_le_5.0': float((x <= 5.0).mean() * 100),
                'pct_gt_5.0': float((x > 5.0).mean() * 100),
            }
        out[a] = {'canonical': dist(pc), 'non_canonical': dist(pnc)}
        c, n = dist(pc), dist(pnc)
        print(f"{a} | n={len(peps)} canon={c['n']} noncanon={n['n']}", flush=True)
        print(f"   canonical   : median {c['median_pct']:.2f}% | <=0.5% {c['pct_le_0.5']:.1f}% | <=2% {c['pct_le_2.0']:.1f}%", flush=True)
        print(f"   non-canonical: median {n['median_pct']:.2f}% | <=0.5% {n['pct_le_0.5']:.1f}% | <=2% {n['pct_le_2.0']:.1f}% | >5% {n['pct_gt_5.0']:.1f}%", flush=True)
    out['_metadata'] = {'mhcflurry_version': mhcflurry.__version__}
    json.dump(out, open(outfile, 'w'), indent=1)
    print(f"DONE -> {outfile}", flush=True)

if __name__ == "__main__":
    main()
