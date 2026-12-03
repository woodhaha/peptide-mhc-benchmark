#!/usr/bin/env python3
"""Verify high-risk (2025-2026) references against Crossref, field-level (title/first-author/year/journal)."""
import urllib.request, urllib.parse, json, time

PROXY = "http://127.0.0.1:15715"
opener = urllib.request.build_opener(urllib.request.ProxyHandler({"http": PROXY, "https": PROXY}))

# (key, title, expected first-author surname, expected year)
REFS = [
    ("Cheng ESMpHLA", "ESMpHLA evolutionary scale model deep learning HLA class I binding peptides", "Cheng", "2025"),
    ("Preibisch bioRxiv", "Resolution of recursive data corruption to transform T-cell epitope discovery", "Preibisch", "2026"),
    ("Mares PMLR", "Continued domain-specific pre-training of protein language models for pMHC-I binding prediction", "Mares", "2025"),
    ("Mitlehner NatComm", "Dynamic states of an MHC class I molecule during peptide exchange", "Mitlehner", "2026"),
    ("Munim arXiv", "A free knob a sensitivity audit for calibration in threshold-based evaluation", "Munim", "2026"),
    ("Sanz-Guerrero arXiv", "Calibration as a first-class criterion in LLM evaluation", "Sanz-Guerrero", "2026"),
    ("Sasse JBigData", "Overview of leakage scenarios in supervised machine learning", "Sasse", "2025"),
    ("Schuh ChemSci", "Auditing widely used biomolecular benchmarks reveals systematic data inconsistencies", "Schuh", "2026"),
    ("Shapiro TrendsCancer", "From prediction to precision how immunopeptidomics advances neoantigen discovery", "Shapiro", "2026"),
    ("Villanueva-Flores npjVacc", "AI-driven epitope prediction systematic review comparative analysis practical guide vaccine development", "Villanueva-Flores", "2025"),
    ("Vo ProteomicsClinAppl", "Artificial intelligence and the evolving landscape of immunopeptidomics", "Vo", "2025"),
    ("Wang GPB", "Comprehensive evaluation and explainable interpretation of peptide-HLA binding prediction tools", "Wang", "2026"),
    ("Wohlwend NatMachIntell", "Deep learning enhances the prediction of HLA class I-presented CD8 T cell epitopes in foreign pathogens", "Wohlwend", "2025"),
]


def cr(title):
    q = urllib.parse.urlencode({"query.bibliographic": title, "rows": "3"})
    url = f"https://api.crossref.org/works?{q}"
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "ref-check/1.0 (mailto:zhouzhuha@wmu.edu.cn)"})
    for a in range(3):
        try:
            return json.load(opener.open(req, timeout=40))
        except Exception as e:
            if a == 2:
                return {"error": str(e)}
            time.sleep(2)
    return {"error": "unreachable"}


for key, title, exp_auth, exp_year in REFS:
    r = cr(title)
    if "error" in r:
        print(f"[{key}] ERR {r['error'][:60]}")
        continue
    items = r.get("message", {}).get("items", [])
    if not items:
        print(f"[{key}] NO MATCH  <-- likely hallucinated")
        continue
    it = items[0]
    auth = it.get("author", [{}])
    fa = (auth[0].get("family", "") if auth else "")
    yr = (it.get("issued", {}).get("date-parts", [[None]])[0][0])
    title_cr = (it.get("title", [""])[0][:70])
    jr = (it.get("container-title", [""])[0] if it.get("container-title") else "")
    doi = it.get("DOI", "")
    ok_a = fa.lower() == exp_auth.lower()
    ok_y = str(yr) == exp_year
    flag = "OK " if (ok_a and ok_y) else "CHECK"
    print(f"[{key}] {flag} fa={fa} yr={yr} | {title_cr} | {jr} | {doi}")
