#!/usr/bin/env python3
"""Exact quantitative verification for Round 3 R1 & R2 findings (zero guesswork)."""
import csv, json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from pmhcbenchmark.numpy_model import load_numpy_models

ALLELES = [
    ("HLA-A*02:01", "HLA-A_0201"),
    ("HLA-A*01:01", "HLA-A_0101"),
    ("HLA-A*03:01", "HLA-A_0301"),
    ("HLA-B*07:02", "HLA-B_0702"),
    ("HLA-B*44:03", "HLA-B_4403"),
]


def is_canon(allele: str, pep: str) -> bool:
    p2, p3, p9 = pep[1], pep[2], pep[8]
    if allele == "HLA-A*02:01": return (p2 in "LMIVAT") and (p9 in "LVIM")
    if allele == "HLA-A*01:01": return ((p2 in "TS") or (p3 in "DE")) and (p9 in "YF")
    if allele == "HLA-A*03:01": return (p2 in "LVIMTAS") and (p9 in "KRYH")
    if allele == "HLA-B*07:02": return (p2 == "P") and (p9 in "LIMFV")
    if allele == "HLA-B*44:03": return (p2 in "ED") and (p9 in "FWYLIMV")
    raise ValueError(allele)


def parse_xls(path: Path):
    rows = {}
    with path.open(encoding="utf-8", errors="ignore") as f:
        lines = [l.rstrip("\r\n") for l in f if l.strip()]
    hdr_row = next(i for i, l in enumerate(lines) if "Peptide" in l.split("\t"))
    hdr = [h.strip() for h in lines[hdr_row].split("\t")]
    el_idx = next(i for i, h in enumerate(hdr) if h.lower() in ("el_rank", "%rank_el", "el-rank"))
    ba_idx = next(i for i, h in enumerate(hdr) if h.lower() in ("ba_rank", "%rank_ba", "ba-rank"))
    pep_idx = next(i for i, h in enumerate(hdr) if h.lower() == "peptide")
    for l in lines[hdr_row + 1:]:
        parts = [p.strip() for p in l.split("\t")]
        if len(parts) > max(el_idx, ba_idx, pep_idx):
            rows[parts[pep_idx]] = (float(parts[el_idx]), float(parts[ba_idx]))
    return rows


def main():
    # 1. 519 alignment tie check
    real = {r["peptide"].strip(): float(r["pct_rank"]) for r in csv.DictReader(open(ROOT / "02_Data/raw/real_peptides.csv", encoding="utf-8-sig")) if r["data_type"] != "train"}
    net = {r["peptide"].strip(): float(r["netmhcpan_rank"]) for r in csv.DictReader(open(ROOT / "02_Data/cleaned/netmhcpan_results.csv", encoding="utf-8-sig"))}
    peps = sorted(set(real) & set(net))
    mf = np.array([real[p] < 2.0 for p in peps])
    nr = np.array([net[p] for p in peps])
    print("=== 1. 519 alignment (< vs <=) ===")
    for t in [8.0, 9.6, 9.7]:
        lt = (mf == (nr < t))
        le = (mf == (nr <= t))
        print(f"  t={t:.1f}: (<) {lt.mean()*100:.2f}% ({lt.sum()}/{len(peps)}) | (<=) {le.mean()*100:.2f}% ({le.sum()}/{len(peps)})")

    # 2. Mono-allelic PMID deduplication
    all_pmids = set()
    per_allele_pmids = {}
    for a, safe in ALLELES:
        rows = list(csv.DictReader(open(ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe}.csv", encoding="utf-8")))
        ps = set()
        for r in rows:
            for col in ("pmids", "pmid", "pubmed_ids"):
                if col in r and r[col]:
                    for pm in r[col].replace(",", ";").split(";"):
                        if pm.strip(): ps.add(pm.strip())
        per_allele_pmids[a] = len(ps)
        all_pmids |= ps
    print(f"\n=== 2. Mono-allelic PMIDs ===\n  per_allele={per_allele_pmids} sum={sum(per_allele_pmids.values())} unique_dedup={len(all_pmids)}")

    # 3. MHCflurry 2.2.0 corpus overlap + endogenous contaminant audit
    candidates = [
        Path(os.environ.get("LOCALAPPDATA", "")) / "mhcflurry/mhcflurry/4/2.2.0/models_class1_pan",
        Path.home() / "AppData/Local/mhcflurry/mhcflurry/4/2.2.0/models_class1_pan",
        Path.home() / ".local/share/mhcflurry/4/2.2.0/models_class1_pan",
    ]
    base = next((p for p in candidates if (p / "train_data.csv.bz2").exists()), None)
    corpus_pairs = set()
    if base is not None:
        for rel in ("train_data.csv.bz2", "models.combined/train_data.csv.bz2"):
            p = base / rel
            if p.exists():
                df = pd.read_csv(p, usecols=["allele", "peptide"])
                corpus_pairs |= set(zip(df["allele"].astype(str), df["peptide"].str.upper()))
    print(f"\n=== 3. MHCflurry 2.2.0 corpus overlap (pairs={len(corpus_pairs)}) & Endogenous Contaminants ===")
    models = load_numpy_models()
    audit_out = {
        "unique_pmids_deduplicated": len(all_pmids),
        "allele_pmid_sum": sum(per_allele_pmids.values()),
        "alleles": {},
    }
    for a, safe in ALLELES:
        rows = list(csv.DictReader(open(ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe}.csv", encoding="utf-8")))
        peps_a = [r["peptide"] for r in rows]
        nc = [p for p in peps_a if not is_canon(a, p)]
        ov_all = sum((a, p) in corpus_pairs for p in peps_a)
        ov_nc = sum((a, p) in corpus_pairs for p in nc)
        entry = {
            "n_total": len(peps_a),
            "n_noncanon": len(nc),
            "mhcflurry_220_overlap_all_n": ov_all,
            "mhcflurry_220_overlap_all_pct": round(ov_all / len(peps_a) * 100, 1),
            "mhcflurry_220_overlap_nc_n": ov_nc,
            "mhcflurry_220_overlap_nc_pct": round(ov_nc / len(nc) * 100, 1),
        }
        print(f"  {a}: all_ov={ov_all}/{len(peps_a)} ({entry['mhcflurry_220_overlap_all_pct']}%) | nc_ov={ov_nc}/{len(nc)} ({entry['mhcflurry_220_overlap_nc_pct']}%)")
        # Check NetMHCpan-4.1b & 4.2f XLS on contaminants vs cleaned NC
        p41 = parse_xls(ROOT / f"02_Data/netmhcpan42/monoallelic_ms/nc_{safe}_4.1b.xls")
        p42 = parse_xls(ROOT / f"02_Data/netmhcpan42/monoallelic_ms/nc_{safe}_4.2f.xls")
        if a in ("HLA-A*02:01", "HLA-B*07:02"):
            tag = "P2=P" if a == "HLA-A*02:01" else "P2 in {F,Y} (C1R HLA-C*04:01)"
            is_cont = (lambda p: p[1] == "P") if a == "HLA-A*02:01" else (lambda p: p[1] in "FY")
            contam = [p for p in nc if is_cont(p)]
            clean = [p for p in nc if not is_cont(p)]
            def stats_sub(sub):
                dffn = (models[a].score(sub) >= 0.5).mean() * 100
                e41 = np.mean([p41[p][0] < 2.0 for p in sub if p in p41]) * 100
                b41 = np.mean([p41[p][1] < 2.0 for p in sub if p in p41]) * 100
                e42 = np.mean([p42[p][0] < 2.0 for p in sub if p in p42]) * 100
                b42 = np.mean([p42[p][1] < 2.0 for p in sub if p in p42]) * 100
                ov = sum((a, p) in corpus_pairs for p in sub)
                return {
                    "n": len(sub),
                    "corpus_ov_n": ov,
                    "corpus_ov_pct": round(ov / len(sub) * 100, 1),
                    "deepffn_pct": round(float(dffn), 1),
                    "nmp41_el_pct": round(float(e41), 1),
                    "nmp41_ba_pct": round(float(b41), 1),
                    "nmp42_el_pct": round(float(e42), 1),
                    "nmp42_ba_pct": round(float(b42), 1),
                }
            sc_c = stats_sub(contam)
            sc_cl = stats_sub(clean)
            entry["contaminant_tag"] = tag
            entry["contaminant_subset"] = sc_c
            entry["noncanon_excl_contaminant"] = sc_cl
            print(f"    [{tag}] contam n={sc_c['n']} ({sc_c['n']/len(nc)*100:.1f}% NC, {sc_c['n']/len(peps_a)*100:.1f}% all): ov={sc_c['corpus_ov_n']} ({sc_c['corpus_ov_pct']}%), DFFN={sc_c['deepffn_pct']}%, 4.1b EL/BA={sc_c['nmp41_el_pct']}/{sc_c['nmp41_ba_pct']}%, 4.2f EL/BA={sc_c['nmp42_el_pct']}/{sc_c['nmp42_ba_pct']}%")
            print(f"    [excl contam] n={sc_cl['n']}: DFFN={sc_cl['deepffn_pct']}%, 4.1b EL/BA={sc_cl['nmp41_el_pct']}/{sc_cl['nmp41_ba_pct']}%, 4.2f EL/BA={sc_cl['nmp42_el_pct']}/{sc_cl['nmp42_ba_pct']}%")
        audit_out["alleles"][a] = entry

    # 4. Temporal holdout canonical share & within-stratum sensitivity
    th = json.loads((ROOT / "02_Data/cleaned/temporal_holdout_clean_frozen.json").read_text(encoding="utf-8"))
    print("\n=== 4. Temporal holdout canonical share & stratified sens @0.95 ===")
    temp_strata = {}
    for a, _ in ALLELES:
        temp_strata[a] = {}
        for era in ("pre2021", "post2022_unseen"):
            ps = [x["peptide"] if isinstance(x, dict) else x for x in th["alleles"][a][era]]
            c = [p for p in ps if is_canon(a, p)]
            nc = [p for p in ps if not is_canon(a, p)]
            sc_c = round(float((models[a].score(c) >= 0.95).mean() * 100), 1) if c else None
            sc_nc = round(float((models[a].score(nc) >= 0.95).mean() * 100), 1) if nc else None
            temp_strata[a][era] = {
                "n": len(ps), "n_canon": len(c), "canon_pct": round(len(c)/len(ps)*100, 1),
                "sens_canon_pct": sc_c, "sens_nc_pct": sc_nc,
            }
            print(f"  {a} {era:15s}: n={len(ps):3d} canon={len(c):3d} ({len(c)/len(ps)*100:5.1f}%) | sens_canon={sc_c}% sens_nc={sc_nc}%")
    audit_out["temporal_motif_stratification"] = temp_strata
    (ROOT / "02_Data/cleaned/ms_monoallelic_contaminant_audit.json").write_text(json.dumps(audit_out, indent=2), encoding="utf-8")
    print("\nWrote 02_Data/cleaned/ms_monoallelic_contaminant_audit.json")


if __name__ == "__main__":
    main()
