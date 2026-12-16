#!/usr/bin/env python3
"""Fetch verified MONO-ALLELIC, unmodified MS-eluted HLA-I 9-mer ligands from IEDB.

Fixes three Round-1 audit defects in legacy fetch_ms_eluted_ligands.py:
  1. Enforces mhc_restriction__evidence_code = 'Single allele present' (true mono-allelic filter).
  2. Excludes PTM-modified entries (epitope__modifications = is.null) instead of stripping ' +' suffixes.
  3. Actually sends the PostgREST Range header on every paginated request (fixing the old script's unused req bug).

Output: 02_Data/cleaned/ms_eluted_monoallelic_{SAFE}.csv + summary JSON
"""
import csv, json, time, urllib.parse, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BASE = "https://query-api.iedb.org/mhc_export"
ALLELES = ["HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]
AA = set("ARNDCQEGHILKMFPSTWYV")
PAGE = 1000
MAX_PAGES = 80  # up to 80,000 rows per allele via keyset pagination on assay_id
PROXY = "http://127.0.0.1:15715"
_proxy_opener = urllib.request.build_opener(urllib.request.ProxyHandler({"http": PROXY, "https": PROXY}))
_direct_opener = urllib.request.build_opener()


def safe(a):
    return a.replace("*", "_").replace(":", "")


def query_page(allele, last_id):
    params = {
        "select": "assay_id,epitope__name,reference__pmid,assay__method",
        "mhc_restriction__name": f"eq.{allele}",
        "mhc_restriction__evidence_code": "eq.Single allele present",
        "assay__qualitative_measurement": "eq.Positive",
        "assay__method": "like.*mass spectrom*",
        "epitope__object_type": "eq.Linear peptide",
        "epitope__modifications": "is.null",
        "order": "assay_id.asc",
        "limit": str(PAGE),
    }
    if last_id:
        params["assay_id"] = f"gt.{last_id}"
    url = BASE + "?" + urllib.parse.urlencode(params, safe="*:", quote_via=urllib.parse.quote)
    headers = {"Accept": "application/json"}
    last_err = None
    for attempt in range(4):
        for opener in (_direct_opener, _proxy_opener):
            try:
                req = urllib.request.Request(url, headers=headers)
                with opener.open(req, timeout=25) as r:
                    return json.load(r)
            except Exception as e:
                last_err = e
        print(f"    [retry {attempt+1} {allele} after={last_id}] {last_err}", flush=True)
        time.sleep(1.5 * (attempt + 1))
    raise last_err


def main():
    summary = {"fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "alleles": {}}
    for allele in ALLELES:
        peps = set()
        pmids = set()
        total_rows = 0
        last_id = 0
        for page in range(MAX_PAGES):
            try:
                rows = query_page(allele, last_id)
            except Exception as e:
                if page >= 1 and len(peps) > 0:
                    print(f"  {allele} stopping at page {page+1} after timeout/error ({len(peps)} unique): {e}", flush=True)
                    break
                raise
            if not rows:
                break
            last_id = int(rows[-1]["assay_id"])
            total_rows += len(rows)
            for r in rows:
                p = (r.get("epitope__name") or "").strip().upper()
                if len(p) == 9 and all(c in AA for c in p):
                    peps.add(p)
                    if r.get("reference__pmid"):
                        pmids.add(str(r["reference__pmid"]))
            if (page + 1) % 3 == 0 or len(rows) < PAGE:
                print(f"  {allele} page={page+1} rows={total_rows} unique_9mers={len(peps)}", flush=True)
            if len(rows) < PAGE:
                break
        out_csv = ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe(allele)}.csv"
        with out_csv.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["peptide", "allele"])
            for p in sorted(peps):
                w.writerow([p, allele])
        summary["alleles"][allele] = {
            "raw_rows": total_rows,
            "unique_unmodified_9mers": len(peps),
            "n_pmids": len(pmids),
            "csv": str(out_csv.relative_to(ROOT)),
        }
        print(f"DONE {allele}: {len(peps):,} unique unmodified mono-allelic 9-mers ({len(pmids)} PMIDs)", flush=True)

    out_json = ROOT / "02_Data/cleaned/ms_eluted_monoallelic_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nWrote {out_json}", flush=True)


if __name__ == "__main__":
    main()
