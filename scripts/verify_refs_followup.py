#!/usr/bin/env python3
"""Follow-up: get exact article numbers for DOIs + author-search for the two CHECK refs."""
import urllib.request, urllib.parse, json, time

PROXY = "http://127.0.0.1:15715"
opener = urllib.request.build_opener(urllib.request.ProxyHandler({"http": PROXY, "https": PROXY}))
HDR = {"Accept": "application/json", "User-Agent": "ref-check/1.0 (mailto:zhouzhuha@wmu.edu.cn)"}


def get(url):
    for a in range(4):
        try:
            return json.load(opener.open(urllib.request.Request(url, headers=HDR), timeout=45))
        except Exception as e:
            if a == 3:
                return {"error": str(e)[:60]}
            time.sleep(2)


def show_doi(doi):
    r = get(f"https://api.crossref.org/works/{doi}")
    m = r.get("message", {})
    return {
        "title": (m.get("title") or [""])[0][:60],
        "journal": (m.get("container-title") or [""])[0],
        "volume": m.get("volume"),
        "issue": m.get("issue"),
        "page": m.get("page"),
        "article-number": m.get("article-number"),
        "year": (m.get("issued", {}).get("date-parts", [[None]])[0][0]),
    }


print("=== exact article numbers from DOIs ===")
for doi in ["10.1038/s41467-026-77731-6", "10.1186/s40537-025-01193-8", "10.1038/s41541-025-01258-y"]:
    r = show_doi(doi)
    print(f"{doi}: vol={r['volume']} issue={r['issue']} page={r['page']} art={r['article-number']} | {r['title']} | {r['journal']}")

print("\n=== author search: Mares (Ioannidis pMHC) ===")
r = get("https://api.crossref.org/works?query.author=Mares+Ioannidis&query.bibliographic=protein+language+model+pMHC+I+binding&rows=5")
for it in r.get("message", {}).get("items", []):
    fa = (it.get("author") or [{}])[0].get("family", "")
    yr = (it.get("issued", {}).get("date-parts", [[None]])[0][0])
    print(f"  fa={fa} yr={yr} | {(it.get('title') or [''])[0][:70]} | {it.get('DOI')}")

print("\n=== Munim (retry) ===")
r = get("https://api.crossref.org/works?query.bibliographic=A+free+knob+sensitivity+audit+calibration+threshold+based+evaluation&rows=3")
for it in r.get("message", {}).get("items", []):
    fa = (it.get("author") or [{}])[0].get("family", "")
    print(f"  fa={fa} yr={(it.get('issued',{}).get('date-parts',[[None]])[0][0])} | {(it.get('title') or [''])[0][:70]} | {it.get('DOI')}")

print("\n=== Schuh actual paper (doi 10.1039/d6sc01799a) ===")
r = get("https://api.crossref.org/works/10.1039/d6sc01799a")
m = r.get("message", {})
print(f"  title={(m.get('title') or [''])[0][:70]} | vol={m.get('volume')} page={m.get('page')} | {(m.get('container-title') or [''])[0]} | year={(m.get('issued',{}).get('date-parts',[[None]])[0][0])}")
