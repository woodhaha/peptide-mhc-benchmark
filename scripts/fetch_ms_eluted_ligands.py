#!/usr/bin/env python3
"""Fetch mono-allelic MS-eluted HLA-I ligands from IEDB for the 5 benchmark alleles.

Tries Clash proxy first, falls back to direct; PostgREST Range pagination;
retries on transient SSL resets; incremental save + flushed progress.
"""
import urllib.request, urllib.parse, json, csv, time, os

BASE = "https://query-api.iedb.org/mhc_export"
ALLELES = ["HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]  # A*02:01 already complete (37,107)
AA = set("ARNDCQEGHILKMFPSTWYV")
PAGE = 1000
PROXY = "http://127.0.0.1:15715"

proxy_opener = urllib.request.build_opener(
    urllib.request.ProxyHandler({"http": PROXY, "https": PROXY}))
direct_opener = urllib.request.build_opener()


def fetch(url, opener, timeout=40):
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with opener.open(req, timeout=timeout) as r:
        return json.load(r)


def query(allele, start):
    q = {
        "select": "epitope__name,assay__method",
        "mhc_restriction__name": f"eq.{allele}",
        "assay__qualitative_measurement": "eq.Positive",
        "assay__method": "like.*mass spectrom*",
        "epitope__object_type": "eq.Linear peptide",
    }
    url = BASE + "?" + urllib.parse.urlencode(q, safe="*:")
    rng = f"{start}-{start + PAGE - 1}"
    for opener, name in ((proxy_opener, "proxy"), (direct_opener, "direct")):
        for attempt in range(4):
            try:
                req = urllib.request.Request(url, headers={"Accept": "application/json",
                                                           "Range": rng})
                return fetch(url, opener), name
            except Exception as e:
                if attempt == 3:
                    break
                time.sleep(1 + attempt)
    return None, "fail"


def clean(pep):
    return pep.split(" +")[0].strip()


for allele in ALLELES:
    safe = allele.replace("*", "_").replace(":", "")
    out = f"02_Data/cleaned/ms_eluted_{safe}.csv"
    peps = set()
    if os.path.exists(out):
        with open(out, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                peps.add(r["peptide"])
        print(f"{allele}: resumed with {len(peps)} existing", flush=True)
    start = 0
    stagnant = 0
    while True:
        rows, src = query(allele, start)
        if rows is None:
            print(f"  {allele} start={start}: FAILED (both proxy+direct)", flush=True)
            break
        if not rows:
            break
        n_new = 0
        for r in rows:
            p = clean(r.get("epitope__name", ""))
            if len(p) == 9 and all(c in AA for c in p) and p not in peps:
                peps.add(p); n_new += 1
        with open(out, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f); w.writerow(["peptide", "allele"])
            for p in sorted(peps): w.writerow([p, allele])
        print(f"  {allele} start={start} [{src}]: +{n_new} (total {len(peps)})", flush=True)
        if n_new < 10:
            stagnant += 1
        else:
            stagnant = 0
        if stagnant >= 3:
            print(f"  {allele}: plateau (3 stagnant pages), done", flush=True)
            break
        if len(rows) < PAGE:
            break
        start += PAGE
    print(f"{allele}: DONE {len(peps)} unique 9-mer MS ligands", flush=True)
print("ALL DONE", flush=True)
