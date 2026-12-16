#!/usr/bin/env python3
"""Build a verified zero-contamination temporal holdout across 5 HLA-I alleles.

Fixes all Round-1 audit defects in the legacy temporal holdout:
  1. Uses PostgREST Range pagination (fixing B*44:03 truncation at n=5).
  2. Excludes PTM-modified entries (epitope__modifications=is.null) and non-standard AAs.
  3. Explicitly removes 100% of peptides present in MHCflurry 2.2.0's June 2020
     training corpus (union of pan and combined train_data.csv.bz2).
  4. Verifies against IEDB (reference__date < 2022) that every retained post-2022
     peptide has NO pre-2022 IEDB publication record for that allele (true earliest date >= 2022).
  5. Uses seeded random sampling (seed=42, up to 200/bin) and records assay type
     (MS elution vs non-MS binding/other) for stratified analysis.

Output: 02_Data/cleaned/temporal_holdout_clean_frozen.json
"""
import json, os, random, time, urllib.parse, urllib.request
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
BASE = "https://query-api.iedb.org/mhc_export"
ALLELES = ["HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]
AA = set("ARNDCQEGHILKMFPSTWYV")
SEED = 42
MAX_PER_BIN = 200
PAGE = 1000
MAX_PAGES_PRE = 4    # 4,000 rows -> ~1,000-2,000 unique 9-mers (need 200)
MAX_PAGES_POST = 6   # 6,000 rows descending (stop early once >=500 unseen collected)
PROXY = "http://127.0.0.1:15715"
_proxy_opener = urllib.request.build_opener(urllib.request.ProxyHandler({"http": PROXY, "https": PROXY}))
_direct_opener = urllib.request.build_opener()


def load_mhcflurry_220_corpus():
    """Locate MHCflurry 2.2.0 June 2020 training corpus without hardcoded usernames."""
    candidates = [
        Path(os.environ.get("LOCALAPPDATA", "")) / "mhcflurry/mhcflurry/4/2.2.0/models_class1_pan",
        Path.home() / "AppData/Local/mhcflurry/mhcflurry/4/2.2.0/models_class1_pan",
        Path.home() / ".local/share/mhcflurry/4/2.2.0/models_class1_pan",
    ]
    base = next((p for p in candidates if (p / "train_data.csv.bz2").exists()), None)
    if base is None:
        raise FileNotFoundError("Could not locate MHCflurry 2.2.0 train_data.csv.bz2")
    pan = pd.read_csv(base / "train_data.csv.bz2", usecols=["peptide", "allele"])
    comb = pd.read_csv(base / "models.combined/train_data.csv.bz2", usecols=["peptide", "allele"])
    peps = set(pan["peptide"].str.upper()) | set(comb["peptide"].str.upper())
    pairs = (
        set(zip(pan["allele"].astype(str), pan["peptide"].str.upper()))
        | set(zip(comb["allele"].astype(str), comb["peptide"].str.upper()))
    )
    print(f"Loaded MHCflurry 2.2.0 corpus from {base}: {len(peps):,} unique peptides, {len(pairs):,} (allele, pep) pairs", flush=True)
    return peps, pairs


def iedb_get(params, limit=PAGE):
    q = dict(params)
    q["limit"] = str(limit)
    url = BASE + "?" + urllib.parse.urlencode(q, safe="*:(),.", quote_via=urllib.parse.quote)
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
        print(f"    [retry {attempt+1}] {last_err}", flush=True)
        time.sleep(1.5 * (attempt + 1))
    raise last_err


def is_valid_9mer(p):
    return (
        isinstance(p, str)
        and len(p) == 9
        and all(c in AA for c in p)
        and max(p.count(c) for c in set(p)) < 4
    )


def assay_kind(method):
    m = (method or "").lower()
    return "ms_elution" if "mass spectrom" in m else "binding_other"


def fetch_bin(allele, date_filter, max_pages=MAX_PAGES_PRE, descending=False, stop_unseen_corpus=None, target_unseen=500):
    """Fetch unique valid unmodified 9-mers via fast keyset pagination on assay_id."""
    peps = {}
    last_id = None
    order = "assay_id.desc" if descending else "assay_id.asc"
    for page in range(max_pages):
        params = {
            "select": "assay_id,epitope__name,reference__date,assay__method",
            "mhc_restriction__name": f"eq.{allele}",
            "epitope__object_type": "eq.Linear peptide",
            "epitope__modifications": "is.null",
            "assay__qualitative_measurement": "eq.Positive",
            "reference__date": date_filter,
            "order": order,
        }
        if last_id is not None:
            params["assay_id"] = f"lt.{last_id}" if descending else f"gt.{last_id}"
        try:
            rows = iedb_get(params, limit=PAGE)
        except Exception as e:
            if page >= 1 and len(peps) > 0:
                print(f"    {allele} [{date_filter}] stopping at page {page+1} after timeout/error ({len(peps)} collected): {e}", flush=True)
                break
            raise
        if not rows:
            break
        last_id = int(rows[-1]["assay_id"])
        for r in rows:
            p = (r.get("epitope__name") or "").strip().upper()
            if not is_valid_9mer(p):
                continue
            yr = int(str(r.get("reference__date") or "0")[:4] or 0)
            kind = assay_kind(r.get("assay__method"))
            if p not in peps:
                peps[p] = {"min_year": yr, "assay_types": {kind}}
            else:
                if yr and (not peps[p]["min_year"] or yr < peps[p]["min_year"]):
                    peps[p]["min_year"] = yr
                peps[p]["assay_types"].add(kind)
        unseen_n = sum(1 for p in peps if p not in stop_unseen_corpus) if stop_unseen_corpus is not None else len(peps)
        print(f"    {allele} [{date_filter}] page {page+1}: +{len(rows)} rows -> {len(peps)} unique (unseen={unseen_n})", flush=True)
        if len(rows) < PAGE:
            break
        if stop_unseen_corpus is not None and unseen_n >= target_unseen:
            break
    return peps


def find_pre2022_published(allele, candidates):
    """Return subset of candidate peptides that have ANY IEDB record before 2022 for this allele."""
    earlier = set()
    cands = sorted(candidates)
    for i in range(0, len(cands), 25):
        batch = cands[i : i + 25]
        params = {
            "select": "epitope__name",
            "mhc_restriction__name": f"eq.{allele}",
            "reference__date": "lt.2022",
            "epitope__name": f"in.({','.join(batch)})",
        }
        try:
            rows = iedb_get(params, limit=1000)
        except Exception:
            # fallback: query without allele restriction filter or smaller chunks of 10
            rows = []
            for j in range(0, len(batch), 5):
                sub = batch[j : j + 5]
                p2 = {"select": "epitope__name", "mhc_restriction__name": f"eq.{allele}",
                      "reference__date": "lt.2022", "epitope__name": f"in.({','.join(sub)})"}
                rows.extend(iedb_get(p2, limit=200))
        for r in rows:
            p = (r.get("epitope__name") or "").strip().upper()
            if p:
                earlier.add(p)
    return earlier


def main():
    corpus_peps, corpus_pairs = load_mhcflurry_220_corpus()
    rng = random.Random(SEED)
    frozen = {
        "meta": {
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "seed": SEED,
            "max_per_bin": MAX_PER_BIN,
            "filters": {
                "epitope__object_type": "Linear peptide",
                "epitope__modifications": "is.null",
                "assay__qualitative_measurement": "Positive",
                "length": 9,
                "max_single_aa_count": 3,
                "post2022_corpus_exclusion": "0% peptide overlap with MHCflurry 2.2.0 pan+combined training corpus AND 0 pre-2022 IEDB records for allele",
            },
        },
        "alleles": {},
    }

    out_path = ROOT / "02_Data/cleaned/temporal_holdout_clean_frozen.json"
    if out_path.exists():
        frozen = json.loads(out_path.read_text(encoding="utf-8"))

    for allele in ALLELES:
        if allele in frozen.get("alleles", {}) and frozen["alleles"][allele]["counts"]["sampled_post2022_unseen"] > 0:
            print(f"\n=== {allele} (already saved, skipping) ===", flush=True)
            continue
        print(f"\n=== {allele} ===", flush=True)
        pre_map = fetch_bin(allele, "lt.2021", max_pages=MAX_PAGES_PRE, descending=False)
        post_map = fetch_bin(allele, "gte.2022", max_pages=MAX_PAGES_POST, descending=True,
                             stop_unseen_corpus=corpus_peps, target_unseen=500)
        print(f"  raw unique 9-mers: pre2021={len(pre_map)}, post2022={len(post_map)}", flush=True)

        # Exclude all peptides present in MHCflurry 2.2.0 training corpus from post2022
        post_unseen_corpus = {p: v for p, v in post_map.items() if p not in corpus_peps}
        print(f"  post2022 after removing MHCflurry 2.2.0 corpus: {len(post_unseen_corpus)} (removed {len(post_map) - len(post_unseen_corpus)})", flush=True)

        # Verify zero pre-2022 IEDB records for post2022 unseen candidates
        # Sample up to 300 before checking earlier dates to keep API fast
        cand_list = sorted(post_unseen_corpus.keys())
        if len(cand_list) > 300:
            cand_list = sorted(rng.sample(cand_list, 300))
        earlier = find_pre2022_published(allele, cand_list)
        post_clean = [p for p in cand_list if p not in earlier]
        print(f"  post2022 after removing pre-2022 IEDB history: {len(post_clean)} (removed {len(earlier)} earlier-published)", flush=True)

        # Sample up to MAX_PER_BIN per bin (deterministic)
        pre_list = sorted(pre_map.keys())
        pre_sample = sorted(rng.sample(pre_list, min(MAX_PER_BIN, len(pre_list))))
        post_sample = sorted(rng.sample(post_clean, min(MAX_PER_BIN, len(post_clean))))

        # Verify 0% contamination in post_sample
        assert all(p not in corpus_peps for p in post_sample)
        assert all((allele, p) not in corpus_pairs for p in post_sample)

        pre_in_corpus = sum(1 for p in pre_sample if p in corpus_peps)
        pre_ms = sum(1 for p in pre_sample if "ms_elution" in pre_map[p]["assay_types"])
        post_ms = sum(1 for p in post_sample if "ms_elution" in post_map[p]["assay_types"])

        frozen["alleles"][allele] = {
            "pre2021": pre_sample,
            "post2022_unseen": post_sample,
            "pre2021_assay": {p: sorted(pre_map[p]["assay_types"]) for p in pre_sample},
            "post2022_assay": {p: sorted(post_map[p]["assay_types"]) for p in post_sample},
            "counts": {
                "raw_pre2021": len(pre_map),
                "raw_post2022": len(post_map),
                "post2022_after_corpus_filter": len(post_unseen_corpus),
                "post2022_after_pre2022_history_filter": len(post_clean),
                "sampled_pre2021": len(pre_sample),
                "sampled_pre2021_in_corpus": pre_in_corpus,
                "sampled_pre2021_ms_elution": pre_ms,
                "sampled_post2022_unseen": len(post_sample),
                "sampled_post2022_in_corpus": 0,
                "sampled_post2022_ms_elution": post_ms,
            },
        }
        print(f"  FINAL {allele}: pre2021={len(pre_sample)} (in_corpus={pre_in_corpus}, ms={pre_ms}) | post2022_unseen={len(post_sample)} (in_corpus=0, ms={post_ms})", flush=True)
        out_path.write_text(json.dumps(frozen, indent=1), encoding="utf-8")

    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
