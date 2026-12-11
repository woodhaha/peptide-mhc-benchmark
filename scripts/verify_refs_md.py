"""Field-level Crossref verification of the markdown numbered reference list.

Adapts paper-audit's verify_references SOP to Vancouver-style markdown refs.
Cache: SHA-256 of each ref line -> audit_verify_cache.json (discipline B).
Usage: python scripts/verify_refs_md.py [--no-cache]
"""
import hashlib
import json
import os
import re
import sys
import time
import unicodedata
import urllib.parse
import urllib.request

ROOT = r"F:\Researching\Peptide epitope"
SRC = os.path.join(ROOT, "06_Bioinformatics_Submission", "manuscript_plos_numbered.md")
CACHE = os.path.join(ROOT, "audit_verify_cache.json")
UA = {"User-Agent": "audit-ref-check/1.0 (mailto:zhouzhuha@wmu.edu.cn)"}
NO_CACHE = "--no-cache" in sys.argv


def norm(s):
    s = re.sub(r"<[^>]+>", " ", s)  # Crossref <scp> etc. markup
    s = unicodedata.normalize("NFKD", s)
    s = "".join(c for c in s if not unicodedata.combining(c))
    s = s.lower()
    s = re.sub(r"[^a-z0-9 ]", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def get_json(url):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.load(r)


def crossref_search(refbody):
    q = urllib.parse.quote(refbody[:300])
    url = f"https://api.crossref.org/works?query.bibliographic={q}&rows=3"
    return get_json(url)["message"]["items"]


def initials(given):
    parts = re.split(r"[\s.-]+", given.strip())
    return "".join(p[0].upper() for p in parts if p)


def parse_ref(line):
    body = re.sub(r"^\d+\.\s*", "", line).strip()
    if "et al." in body:
        authors_s, rest = body.split("et al.", 1)
        etal = True
    else:
        m = re.match(r"^(.*?[A-Z]{1,3})\.\s+(.*)$", body)
        authors_s, rest = (m.group(1), m.group(2)) if m else ("", body)
        etal = False
    authors = []
    for a in authors_s.split(","):
        a = a.strip().rstrip(".")
        if not a:
            continue
        m = re.match(r"^(.*?)\s+([A-Z]{1,4})$", a)
        if m:
            authors.append((m.group(1).strip(), m.group(2)))
        else:
            authors.append((a, ""))
    return body, authors, etal, rest.strip()


def lev1(a, b):
    if abs(len(a) - len(b)) > 1:
        return False
    if a == b:
        return True
    # single substitution / insertion / deletion (accent-transliteration class)
    if len(a) == len(b):
        return sum(x != y for x, y in zip(a, b)) == 1
    s, l = (a, b) if len(a) < len(b) else (b, a)
    for i in range(len(l)):
        if l[:i] + l[i + 1:] == s:
            return True
    return False


def check(line, item):
    """Field-level comparison; returns list of problems (empty = OK)."""
    probs = []
    body, authors, etal, rest = parse_ref(line)
    ct = norm(item.get("title", [""])[0])
    nb = norm(body)
    ct_tokens = ct.split()
    missing = [w for w in ct_tokens if w not in nb.split()]
    if len(ct_tokens) > 4 and len(missing) > max(1, len(ct_tokens) * 0.15):
        probs.append(f"TITLE mismatch: crossref='{item['title'][0][:80]}' missing_words={missing[:6]}")
    ca = item.get("author", [])
    for i, (fam, ini) in enumerate(authors):
        if i >= len(ca):
            probs.append(f"AUTHOR#{i+1} {fam}: not in Crossref list (len={len(ca)})")
            continue
        cf = norm(ca[i].get("family", ""))
        if norm(fam) != cf and not lev1(norm(fam), cf):
            probs.append(f"AUTHOR#{i+1} surname: ref={fam} crossref={ca[i].get('family')}")
        ci = initials(ca[i].get("given", ""))
        if ini and ci and ini != ci:
            probs.append(f"AUTHOR#{i+1} initials: ref={ini} crossref={ci} ({ca[i].get('given')})")
    if etal and len(ca) <= len(authors):
        probs.append(f"ET-AL unjustified: ref names {len(authors)}, Crossref has {len(ca)}")
    if not etal and authors and len(ca) != len(authors):
        probs.append(f"AUTHOR count: ref={len(authors)} crossref={len(ca)}")
    yr = item.get("issued", {}).get("date-parts", [[None]])[0][0]
    my = re.search(r"(19|20)\d{2}", rest)
    if yr and my and abs(int(my.group(0)) - yr) > 1:
        probs.append(f"YEAR: ref={my.group(0)} crossref={yr}")
    vol = item.get("volume")
    mv = re.search(r";(\d+)", rest)
    if vol and mv and mv.group(1) != str(vol):
        probs.append(f"VOLUME: ref={mv.group(1)} crossref={vol}")
    pg = item.get("page") or item.get("article-number")
    mp = re.search(r":([\w.-]+)\.?$", rest.split("doi:")[0].strip().rstrip("."))
    if pg and mp:
        a, b = norm(str(pg)), norm(mp.group(1))
        if a != b and not a.startswith(b) and not b.startswith(a):
            probs.append(f"PAGE/ART: ref={mp.group(1)} crossref={pg}")
    return probs


def main():
    text = open(SRC, encoding="utf-8").read()
    refs = [l for l in text.split("## References")[1].strip().splitlines() if l.strip()]
    cache = {} if NO_CACHE else (json.load(open(CACHE)) if os.path.exists(CACHE) else {})
    fails = []
    for line in refs:
        num = re.match(r"^(\d+)\.", line).group(1)
        h = hashlib.sha256(line.encode("utf-8")).hexdigest()
        if h in cache:
            print(f"[{num}] [cache] {cache[h]['status']}")
            if cache[h]["status"] != "OK":
                fails.append((num, cache[h].get("problems", []), line))
            continue
        body = re.sub(r"^\d+\.\s*", "", line).strip()
        status, problems, doi = "OK", [], ""
        if "arXiv" in body:
            aid = re.search(r"(\d{4}\.\d{4,5})", body)
            try:
                req = urllib.request.Request(
                    f"https://export.arxiv.org/api/query?id_list={aid.group(1)}", headers=UA)
                with urllib.request.urlopen(req, timeout=30) as r:
                    xml = r.read().decode("utf-8")
                titles = re.findall(r"<entry>.*?<title>(.*?)</title>", xml, re.S)
                names = re.findall(r"<name>([^<]*)</name>", xml)
                if not titles or "Error" in titles[0]:
                    status, problems = "FAIL", ["arXiv id not found"]
                else:
                    xt = norm(titles[0])
                    missing = [w for w in xt.split() if w not in norm(body).split()]
                    if len(missing) > max(1, len(xt.split()) * 0.15):
                        status, problems = "FAIL", [f"arXiv title mismatch: {titles[0][:80]}"]
                    _, authors, etal, _ = parse_ref(line)
                    for i, (fam, ini) in enumerate(authors):
                        if i >= len(names):
                            problems.append(f"arXiv AUTHOR#{i+1} {fam}: missing")
                            continue
                        parts = names[i].split()
                        if norm(parts[-1]) != norm(fam):
                            problems.append(f"arXiv AUTHOR#{i+1}: ref={fam} arxiv={parts[-1]}")
                    if problems:
                        status = "FAIL"
                    doi = "arXiv:" + aid.group(1)
            except Exception as ex:
                status, problems = "ERROR", [str(ex)[:80]]
        else:
            try:
                items = crossref_search(body)
                best, bestp = None, None
                for it in items:
                    p = check(line, it)
                    if best is None or len(p) < len(bestp):
                        best, bestp = it, p
                if best is None:
                    status, problems = "FAIL", ["NO MATCH on Crossref"]
                else:
                    doi = best.get("DOI", "")
                    problems = bestp
                    if problems:
                        status = "FAIL"
            except Exception as ex:
                status, problems = "ERROR", [str(ex)[:80]]
        cache[h] = {"status": status, "problems": problems, "doi": doi, "ref": line[:120]}
        print(f"[{num}] {status} doi={doi}" + (f" :: {'; '.join(problems)}" if problems else ""))
        if status != "OK":
            fails.append((num, problems, line))
        time.sleep(0.4)
    json.dump(cache, open(CACHE, "w"), indent=1, ensure_ascii=False)
    print(f"\n=== {len(refs)} refs, {len(fails)} non-OK ===")
    for num, problems, line in fails:
        print(f"[{num}] {'; '.join(problems)}\n    {line[:150]}")


if __name__ == "__main__":
    main()
