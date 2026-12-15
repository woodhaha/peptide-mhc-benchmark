#!/usr/bin/env python3
"""Build verified, leak-free IEDB benchmarks in a single pass over IEDB's official bulk export.

Reads mhc_ligand_full_single_file.zip (official IEDB bulk download) and produces:
  1. 02_Data/cleaned/ms_eluted_monoallelic_{SAFE}.csv + ms_eluted_monoallelic_summary.json
     - Strictly mhc_restriction__evidence_code == 'Single allele present'
     - Strictly unmodified linear 9-mer peptides (empty Modified residues & Modifications)
     - Mass-spectrometry ligand elution assays with Positive* qualitative outcome
     - Computes empirical P2/P3/P9 residue frequencies on the clean mono-allelic sets.
  2. 02_Data/cleaned/temporal_holdout_clean_frozen.json
     - Computes EXACT earliest IEDB publication year (min year) per (allele, peptide) across 100% of IEDB.
     - Strictly excludes 100% of peptides in MHCflurry 2.2.0's June 2020 training corpus
       (pan union combined, 431,118 unique peptides) from post2022_unseen.
     - Seeded random sample (seed=42, up to 200 per bin) + exact MS-elution vs non-MS breakdown.
  3. 02_Data/cleaned/noncanonical_unified_frozen.json + noncanonical_unified_overlap.json
     - Top 25 evidence-ranked (unique PMIDs) unmodified 9-mer positives per allele violating
       the unified, symmetric, literature-grounded 5-allele canonical motif table.

Usage:
  python scripts/build_clean_iedb_benchmarks.py --zip <path/to/mhc_ligand_full_single_file.zip>
"""
import argparse, collections, csv, io, json, os, random, time, zipfile
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
ALLELES = ["HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]
ALLELE_SET = set(ALLELES)
AA = set("ARNDCQEGHILKMFPSTWYV")
SEED = 42
MAX_PER_BIN = 200


def safe(a):
    return a.replace("*", "_").replace(":", "")


# Unified, symmetric, literature-grounded canonical anchor motifs across all 5 alleles
# (Rammensee et al. 1995; Sarkizova et al. 2020 MHC Motif Atlas; empirically verified below):
#   - A*02:01: p2 in {L,M,I,V,A,T} AND p9 in {L,V,I,M}
#   - A*01:01: (p2 in {T,S} OR p3 in {D,E}) AND p9 in {Y,F}   [co-dominant p2/p3 N-term anchors]
#   - A*03:01: p2 in {L,V,I,M,T,A,S} AND p9 in {K,R,Y,H}     [A3-supertype canonical + sub-anchors]
#   - B*07:02: p2 in {P} AND p9 in {L,I,M,F,V}               [B7-supertype P2-Pro + hydrophobic F-pocket]
#   - B*44:03: p2 in {E,D} AND p9 in {F,W,Y,L,I,M,V}         [B44-supertype P2-Glu/Asp + hydrophobic/arom F-pocket]
def is_canonical_unified(allele: str, pep: str) -> bool:
    if len(pep) != 9:
        return False
    p2, p3, p9 = pep[1], pep[2], pep[8]
    if allele == "HLA-A*02:01":
        return (p2 in "LMIVAT") and (p9 in "LVIM")
    if allele == "HLA-A*01:01":
        return ((p2 in "TS") or (p3 in "DE")) and (p9 in "YF")
    if allele == "HLA-A*03:01":
        return (p2 in "LVIMTAS") and (p9 in "KRYH")
    if allele == "HLA-B*07:02":
        return (p2 == "P") and (p9 in "LIMFV")
    if allele == "HLA-B*44:03":
        return (p2 in "ED") and (p9 in "FWYLIMV")
    raise ValueError(allele)


def load_mhcflurry_220_corpus():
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
    print(f"MHCflurry 2.2.0 corpus: {len(peps):,} unique peptides, {len(pairs):,} (allele, pep) pairs", flush=True)
    return peps, pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", required=True, help="Path to IEDB mhc_ligand_full_single_file.zip")
    args = ap.parse_args()

    t0 = time.perf_counter()
    corpus_peps, corpus_pairs = load_mhcflurry_220_corpus()

    # Per-allele accumulators
    # 1) Mono-allelic unmodified MS-eluted 9-mers
    ms_mono = {a: set() for a in ALLELES}
    ms_mono_pmids = {a: set() for a in ALLELES}
    # 2) All unmodified positive 9-mers: earliest year, PMIDs, assay types
    all_pos = {a: {} for a in ALLELES}  # pep -> [min_year, pmids_set, assay_types_set]

    n_rows = 0
    n_matched = 0
    with zipfile.ZipFile(args.zip) as zf:
        csv_name = zf.namelist()[0]
        with zf.open(csv_name) as f:
            reader = csv.reader(io.TextIOWrapper(f, encoding="utf-8", errors="replace"))
            _h1 = next(reader)
            _h2 = next(reader)
            for row in reader:
                n_rows += 1
                if len(row) <= 109:
                    continue
                allele = row[107]
                if allele not in ALLELE_SET:
                    continue
                if row[10] != "Linear peptide":
                    continue
                # Strictly unmodified peptides (no PTM stripping)
                if row[13] or row[14]:
                    continue
                qual = row[94]
                if not qual.startswith("Positive"):
                    continue
                pep = row[11].strip().upper()
                if len(pep) != 9 or not all(c in AA for c in pep):
                    continue
                n_matched += 1
                method = row[90].lower()
                is_ms = "mass spectrom" in method
                ev_code = row[109].strip()
                pmid = row[3].strip()
                yr_str = row[7].strip()[:4]
                yr = int(yr_str) if yr_str.isdigit() else 9999

                # 1) Verified mono-allelic MS-eluted set
                if is_ms and ev_code == "Single allele present":
                    ms_mono[allele].add(pep)
                    if pmid:
                        ms_mono_pmids[allele].add(pmid)

                # 2) Track exact earliest year + PMIDs + assay kind across ALL IEDB positive assays
                kind = "ms_elution" if is_ms else "binding_other"
                rec = all_pos[allele].get(pep)
                if rec is None:
                    pm = {pmid} if pmid else set()
                    all_pos[allele][pep] = [yr, pm, {kind}]
                else:
                    if yr < rec[0]:
                        rec[0] = yr
                    if pmid:
                        rec[1].add(pmid)
                    rec[2].add(kind)

    print(f"Scanned {n_rows:,} IEDB rows ({n_matched:,} matched unmodified 5-allele positive 9-mer rows) in {time.perf_counter()-t0:.1f}s", flush=True)

    # ---- Output 1: Verified mono-allelic MS-eluted CSVs + empirical motif audit ----
    ms_summary = {"source": "IEDB mhc_ligand_full_single_file.zip", "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "alleles": {}}
    total_ms = 0
    for a in ALLELES:
        peps = sorted(ms_mono[a])
        total_ms += len(peps)
        out_csv = ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe(a)}.csv"
        with out_csv.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["peptide", "allele"])
            for p in peps:
                w.writerow([p, a])
        # Empirical top residues at P2, P3, P9 (>=5% frequency)
        pos_top = {}
        for pos_idx, label in [(1, "p2"), (2, "p3"), (8, "p9")]:
            cnt = collections.Counter(p[pos_idx] for p in peps)
            pos_top[label] = {aa: round(c / len(peps) * 100, 1) for aa, c in cnt.most_common() if c / len(peps) >= 0.05}
        n_canon = sum(1 for p in peps if is_canonical_unified(a, p))
        n_noncanon = len(peps) - n_canon
        ms_summary["alleles"][a] = {
            "n_unique_9mers": len(peps),
            "n_pmids": len(ms_mono_pmids[a]),
            "n_canonical_unified": n_canon,
            "n_noncanonical_unified": n_noncanon,
            "noncanonical_pct": round(n_noncanon / len(peps) * 100, 2) if peps else 0.0,
            "empirical_ge5pct": pos_top,
        }
        print(f"  [MS mono] {a:12s}: n={len(peps):6,d} ({len(ms_mono_pmids[a]):3d} PMIDs) | canon={n_canon:6,d} noncanon={n_noncanon:5,d} ({n_noncanon/len(peps)*100:4.1f}%) | P2={pos_top['p2']} P9={pos_top['p9']}", flush=True)
    ms_summary["total_unique_allele_peptide_pairs"] = total_ms
    (ROOT / "02_Data/cleaned/ms_eluted_monoallelic_summary.json").write_text(json.dumps(ms_summary, indent=2), encoding="utf-8")

    # ---- Output 2: Zero-contamination Temporal Holdout ----
    rng = random.Random(SEED)
    temp_out = {
        "meta": {
            "source": "IEDB mhc_ligand_full_single_file.zip (exhaustive exact min publication year per allele-peptide)",
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "seed": SEED,
            "max_per_bin": MAX_PER_BIN,
            "post2022_corpus_exclusion": "0% peptide overlap with MHCflurry 2.2.0 pan+combined training corpus AND exact min(IEDB reference_date) >= 2022",
        },
        "alleles": {},
    }
    print("\n=== Temporal Holdout (exact earliest IEDB year + 0% MHCflurry 2.2.0 overlap) ===", flush=True)
    for a in ALLELES:
        # Exclude homopolymers / low-complexity (max single AA >= 4) matching original filter
        pre_cands = []
        post_cands_all = []
        post_cands_unseen = []
        for p, (min_yr, pmids, kinds) in all_pos[a].items():
            if max(p.count(c) for c in set(p)) >= 4:
                continue
            if min_yr < 2021:
                pre_cands.append(p)
            elif 2022 <= min_yr < 9999:
                post_cands_all.append(p)
                if p not in corpus_peps and (a, p) not in corpus_pairs:
                    post_cands_unseen.append(p)
        pre_cands.sort(); post_cands_unseen.sort()
        pre_s = sorted(rng.sample(pre_cands, min(MAX_PER_BIN, len(pre_cands))))
        post_s = sorted(rng.sample(post_cands_unseen, min(MAX_PER_BIN, len(post_cands_unseen))))
        assert all(p not in corpus_peps for p in post_s)
        pre_in_c = sum(1 for p in pre_s if p in corpus_peps)
        pre_ms = sum(1 for p in pre_s if "ms_elution" in all_pos[a][p][2])
        post_ms = sum(1 for p in post_s if "ms_elution" in all_pos[a][p][2])
        pre_bind = sum(1 for p in pre_s if "binding_other" in all_pos[a][p][2])
        post_bind = sum(1 for p in post_s if "binding_other" in all_pos[a][p][2])
        temp_out["alleles"][a] = {
            "pre2021": pre_s,
            "post2022_unseen": post_s,
            "pre2021_assay": {p: sorted(all_pos[a][p][2]) for p in pre_s},
            "post2022_assay": {p: sorted(all_pos[a][p][2]) for p in post_s},
            "counts": {
                "pool_pre2021": len(pre_cands),
                "pool_post2022_all_minyr": len(post_cands_all),
                "pool_post2022_unseen": len(post_cands_unseen),
                "sampled_pre2021": len(pre_s),
                "sampled_pre2021_in_corpus": pre_in_c,
                "sampled_pre2021_ms": pre_ms,
                "sampled_pre2021_binding": pre_bind,
                "sampled_post2022_unseen": len(post_s),
                "sampled_post2022_in_corpus": 0,
                "sampled_post2022_ms": post_ms,
                "sampled_post2022_binding": post_bind,
            },
        }
        print(f"  [Temp] {a:12s}: pre2021={len(pre_s)} (pool={len(pre_cands):5d}, in_corpus={pre_in_c:3d}, ms={pre_ms:3d}, bind={pre_bind:3d}) | "
              f"post2022_unseen={len(post_s)} (pool={len(post_cands_unseen):5d}, in_corpus=0, ms={post_ms:3d}, bind={post_bind:3d})", flush=True)
    (ROOT / "02_Data/cleaned/temporal_holdout_clean_frozen.json").write_text(json.dumps(temp_out, indent=1), encoding="utf-8")

    # ---- Output 3: Curated non-canonical top-25 per allele under UNIFIED motif ----
    nc_frozen = {}
    nc_overlap = {"per_allele": {}, "total_epitopes": 0, "total_in_corpus": 0, "non_overlapping": []}
    print("\n=== Curated Non-Canonical (Top-25 PMID-ranked, Unified Motif) ===", flush=True)
    for a in ALLELES:
        cands = []
        for p, (min_yr, pmids, kinds) in all_pos[a].items():
            if max(p.count(c) for c in set(p)) >= 4:
                continue
            if is_canonical_unified(a, p):
                continue
            cands.append((len(pmids), p))
        cands.sort(key=lambda kv: (-kv[0], kv[1]))
        top25 = [p for _, p in cands[:25]]
        nc_frozen[a] = top25
        in_c = [p for p in top25 if p in corpus_peps]
        out_c = [p for p in top25 if p not in corpus_peps]
        nc_overlap["per_allele"][a] = {"n": len(top25), "in_mhcflurry_training": len(in_c), "non_overlapping": out_c}
        nc_overlap["total_epitopes"] += len(top25)
        nc_overlap["total_in_corpus"] += len(in_c)
        nc_overlap["non_overlapping"].extend(out_c)
        print(f"  [NC25] {a:12s}: top25 in_corpus={len(in_c)}/25, unseen={len(out_c)} ({out_c[:5]})", flush=True)
    (ROOT / "02_Data/cleaned/noncanonical_unified_frozen.json").write_text(json.dumps(nc_frozen, indent=1), encoding="utf-8")
    (ROOT / "02_Data/cleaned/noncanonical_unified_overlap.json").write_text(json.dumps(nc_overlap, indent=1), encoding="utf-8")
    print(f"\nALL CLEAN IEDB BENCHMARKS BUILT in {time.perf_counter()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
