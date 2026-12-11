"""Labeler-overlap check for the 125 frozen non-canonical epitopes (5 alleles x 25).

Same method as iedb_overlap_check.json (42-epitope benchmark): sequence-identity
match against MHCflurry 2.2.0 pan-model and combined-model training peptides.
"""
import json
import pandas as pd

BASE = r"C:\Users\woodh\AppData\Local\mhcflurry\mhcflurry\4\2.2.0\models_class1_pan"
PAN = BASE + r"\train_data.csv.bz2"
COMBINED = BASE + r"\models.combined\train_data.csv.bz2"
FROZEN = r"F:\Researching\Peptide epitope\02_Data\cleaned\noncannonical_frozen.json"
OUT = r"F:\Researching\Peptide epitope\02_Data\cleaned\noncanonical_overlap_check.json"

pan = pd.read_csv(PAN)
combined = pd.read_csv(COMBINED)
pan_peps = set(pan["peptide"].str.upper())
combined_peps = set(combined["peptide"].str.upper())
corpus = pan_peps | combined_peps
print(f"pan unique peptides: {len(pan_peps)}")
print(f"combined unique peptides: {len(combined_peps)}")
print(f"union: {len(corpus)}")

frozen = json.load(open(FROZEN))
result = {
    "method": (
        "Sequence-identity match of the 125 frozen non-canonical IEDB epitopes "
        "(25 per allele, frozen 2026-11-24) against MHCflurry 2.2.0 pan-model "
        f"training data ({len(pan_peps):,} unique peptides) and combined-model "
        f"training data ({len(combined_peps):,} unique peptides) from the "
        "built-in installation; same corpus and method as iedb_overlap_check.json."
    ),
    "pan_unique_peptides": len(pan_peps),
    "combined_unique_peptides": len(combined_peps),
    "per_allele": {},
    "total_epitopes": 0,
    "total_in_corpus": 0,
    "non_overlapping": [],
}
for allele, peps in frozen.items():
    peps = [p.upper() for p in peps]
    hit = [p for p in peps if p in corpus]
    miss = [p for p in peps if p not in corpus]
    result["per_allele"][allele] = {
        "n": len(peps),
        "in_mhcflurry_training": len(hit),
        "non_overlapping": miss,
    }
    result["total_epitopes"] += len(peps)
    result["total_in_corpus"] += len(hit)
    result["non_overlapping"].extend(miss)
    print(f"{allele}: {len(hit)}/{len(peps)} in labeler training corpus; miss={miss}")

print(f"TOTAL: {result['total_in_corpus']}/{result['total_epitopes']}")
with open(OUT, "w") as f:
    json.dump(result, f, indent=1)
print("wrote", OUT)
