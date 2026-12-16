#!/usr/bin/env python3
"""Build gpb_submission/supplementary_data.zip cleanly from verified Phase 15 outputs.

Auto-generates README.md inside the archive with exact 1:1 file inventory and SHA-256 hashes,
ensuring the archive README can never drift from its contents.
"""
import hashlib
import pathlib
import zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "gpb_submission/supplementary_data.zip"

DATA_FILES = [
    ("02_Data/cleaned/multiseed_results.json", "5-seed accuracy and per-class F1 for all 6 architectures (Table S1)"),
    ("02_Data/cleaned/multiseed_paired_stats.json", "Seed-42 exact Holm-McNemar and paired bootstrap statistics (Table S1)"),
    ("02_Data/cleaned/random_label_results.json", "i.i.d. random-label null control across all 6 architectures (Table S2, Figure S1A)"),
    ("02_Data/cleaned/pssm_multiseed_results.json", "5-seed crystallographic PSSM label-source control across Deep FFN, CNN, and RF (Table S2, Figure 1C)"),
    ("02_Data/cleaned/esm2_cv_unified_results.csv", "Fold-level accuracies for unified 5-fold CV across 6 encodings (Table S3)"),
    ("02_Data/cleaned/esm2_cv_unified_summary.json", "Summary and paired fold-level t-tests for BLOSUM62 vs ESM-2 variants (Table S3)"),
    ("02_Data/cleaned/iedb_epitope_verification.csv", "Re-verification of 49 candidate epitopes yielding 42 HLA-A*02:01 positives (Table S5)"),
    ("02_Data/cleaned/iedb_benchmark_results_v2.csv", "Deep FFN per-peptide predictions on the 42 curated epitopes and 20 homopolymers (Table S5, Figure 3B-C)"),
    ("02_Data/cleaned/a0201_real_negatives_scores.csv", "Single-allele Deep FFN per-peptide predictions on the 20 experimental HLA-A*02:01 IEDB negatives (Table S5, Figure 3B-C)"),
    ("02_Data/cleaned/netmhcpan_iedb49_results.csv", "Standalone NetMHCpan-4.1b BA/EL predictions on the IEDB epitope panel (Table S5)"),
    ("02_Data/cleaned/netmhcpan_negatives_spec.json", "NetMHCpan-4.1b & 4.2f specificity on 20 homopolymers and 20 IEDB negatives (Table S5)"),
    ("02_Data/cleaned/benchmark_6524_verified.json", "Verified ROC AUC and operating metrics on 6,524 HLA-A*02:01 experimental affinities (Figure 3A)"),
    ("06_Logs/roc_6524_scores.csv", "Per-peptide scores for single-allele Deep FFN, per-allele A*02:01 Deep FFN, and MHCflurry 2.2.1 (n=6,524)"),
    ("02_Data/cleaned/s2a_matched_alignment.json", "Exact shared intersection (n=4,027 canonical & n=2,197 unified non-canonical) alignment across 4 predictors (Figure S2A)"),
    ("02_Data/cleaned/noncanonical_unified_frozen.json", "Frozen unified-motif top-25 non-canonical IEDB epitopes per allele (5 alleles, n=125)"),
    ("02_Data/cleaned/noncanonical_unified_overlap.json", "Exact sequence overlap of the 125 unified non-canonical epitopes with MHCflurry 2.2.0 corpus (117/125)"),
    ("06_Logs/pan_adjudication_clean.json", "Five-allele per-allele vs downsampled pan vs 5-seed inverse-weighted pan benchmark at threshold 0.95 (Table S4, Figure 2A-B)"),
    ("02_Data/cleaned/temporal_holdout_clean_frozen.json", "Zero-contamination pre-2021 vs unseen post-2022 temporal holdout panels from full IEDB bulk archive"),
    ("06_Logs/temporal_holdout_clean_results.json", "Temporal holdout evaluation at threshold 0.95 with assay-composition breakdown (Table 2, Figure 2C)"),
    ("02_Data/cleaned/ms_eluted_monoallelic_HLA-A_0201.csv", "Verified mono-allelic PTM-free MS-eluted 9-mers for HLA-A*02:01 (n=10,494)"),
    ("02_Data/cleaned/ms_eluted_monoallelic_HLA-A_0101.csv", "Verified mono-allelic PTM-free MS-eluted 9-mers for HLA-A*01:01 (n=2,358)"),
    ("02_Data/cleaned/ms_eluted_monoallelic_HLA-A_0301.csv", "Verified mono-allelic PTM-free MS-eluted 9-mers for HLA-A*03:01 (n=3,251)"),
    ("02_Data/cleaned/ms_eluted_monoallelic_HLA-B_0702.csv", "Verified mono-allelic PTM-free MS-eluted 9-mers for HLA-B*07:02 (n=8,373)"),
    ("02_Data/cleaned/ms_eluted_monoallelic_HLA-B_4403.csv", "Verified mono-allelic PTM-free MS-eluted 9-mers for HLA-B*44:03 (n=1,125)"),
    ("02_Data/cleaned/ms_eluted_monoallelic_summary.json", "Summary counts and PMIDs for the 25,601 verified mono-allelic MS-eluted 9-mers"),
    ("02_Data/cleaned/ms_eluted_monoallelic_recognition.csv", "Deep FFN canonical vs non-canonical MS recognition with Wilson 95% CIs (Figure S2B)"),
    ("02_Data/cleaned/ms_monoallelic_threshold_sweep.json", "Threshold-robustness sweep (0.30-0.95) on mono-allelic MS non-canonical ligands"),
    ("02_Data/cleaned/ms_monoallelic_mhcflurry_221.json", "MHCflurry 2.2.1 percentile-rank evaluation on mono-allelic MS ligands"),
    ("02_Data/cleaned/ms_monoallelic_mhcflurry_2537.json", "MHCflurry 2.5.37 percentile-rank evaluation on mono-allelic MS ligands"),
    ("02_Data/cleaned/ms_monoallelic_netmhcpan41_42.json", "NetMHCpan-4.1b & 4.2f (EL_Rank & BA_Rank) evaluation on mono-allelic MS ligands"),
    ("02_Data/cleaned/ms_monoallelic_contaminant_audit.json", "Endogenous C1R HLA-C*04:01 / P2=P contaminant audit, MHCflurry 2.2.0 corpus overlap, and temporal motif-share stratification"),
    ("02_Data/cleaned/ms_monoallelic_munis.json", "MUNIS (5-model no-flanks ensemble) summary on 25,601 mono-allelic MS ligands (Table S7, Figure S2C-D)"),
    ("02_Data/cleaned/ms_monoallelic_munis_scores.csv", "MUNIS per-peptide scores on 25,601 mono-allelic MS ligands"),
    ("02_Data/cleaned/ms_monoallelic_bigmhc.json", "BigMHC_EL (7-model ensemble) summary on 25,601 mono-allelic MS ligands (Table S7, Figure S2C-D)"),
    ("02_Data/cleaned/ms_monoallelic_bigmhc_scores.csv", "BigMHC_EL per-peptide scores on 25,601 mono-allelic MS ligands"),
    ("02_Data/cleaned/protein_epitope_scan_extended.csv", "Sliding-window HLA-A*02:01 scanning across 10 viral and tumor proteins (Figure 6A)"),
    ("02_Data/cleaned/mutation_scan_results.csv", "Paired WT vs mutant scoring across 16 cancer hotspot mutations (69 windows; Table S6, Figure 6B)"),
    ("02_Data/cleaned/sequence_motif_rules_summary.json", "Exact 6,524 Pos/Neg/Pred quadrant statistics, (P2, P9) matrix, case attributions, and 5-allele DMS/MS sequence rules (Figure 5, Figure S4)"),
]

CODE_FILES = [
    ("peptide_audit.py", "Standalone zero-private-path benchmark-hygiene CLI implementing Table 3 checks"),
    ("audit_config.json", "Manuscript consistency tripwire configuration"),
    ("03_Analysis/blosum_utils.py", "Shared symmetric BLOSUM62 encoding module (asserted symmetric)"),
    ("pmhcbenchmark/predictor.py", "Pure-NumPy predictor interface and symmetric BLOSUM62 encoder"),
    ("pmhcbenchmark/numpy_model.py", "TensorFlow/Keras-free NumPy inference engine for pmhc_models.npz"),
    ("scripts/multiseed_table2_s1.py", "5-seed 6-architecture training & paired Holm-McNemar statistics"),
    ("scripts/multiseed_pssm_control.py", "5-seed crystallographic PSSM label-source control (Table S2, Figure 1C)"),
    ("scripts/cv_encodings_unified.py", "Unified 5-fold stratified CV across BLOSUM62 and ESM-2 encodings"),
    ("src/train_allele_v2.py", "Leak-free per-allele 5-HLA Deep FFN training (symmetric BLOSUM62, MHCflurry 2.2.1)"),
    ("src/train_pan_multiseed.py", "Leak-free inverse-allele-frequency weighted 5-seed pan-allele training"),
    ("scripts/build_clean_iedb_benchmarks.py", "Exhaustive offline IEDB bulk-archive parser for mono-allelic MS, temporal holdout, and non-canonical sets"),
    ("scripts/evaluate_all_clean_benchmarks.py", "Fixed-threshold (0.95) five-allele, temporal, and MS benchmark evaluator"),
    ("scripts/run_netmhcpan_monoallelic_ms.py", "NetMHCpan-4.1b & 4.2f mono-allelic MS and negative-control runner"),
    ("scripts/run_munis_monoallelic_ms.py", "MUNIS 5-model no-flanks ensemble runner on 25,601 mono-allelic MS ligands"),
    ("scripts/run_bigmhc_monoallelic_ms.py", "BigMHC_EL 7-model ensemble runner on 25,601 mono-allelic MS ligands"),
    ("scripts/recompute_6524_benchmark.py", "Verified 6,524-affinity ROC AUC benchmark"),
    ("scripts/recompute_s2a_matched.py", "Matched n=3,112 canonical/anchor-violating alignment across 4 predictors"),
    ("scripts/audit_gpb_figures.py", "GPB vector/EPS figure QA script"),
    ("scripts/fig_sequence_motif_rules.py", "Print-sized vector SeqLogo, 20x9 log2(OR)+DMS, (P2,P9), and 5-allele atlas generator (Figure 5, Figure S4)"),
    ("scripts/merge_fig4_fig5.py", "Merged 2x2 cutpoint calibration, cross-objective Spearman, and t-SNE generator (Figure 4)"),
]

EXTRA_FILES = [
    ("gpb_submission/supplementary_tables.md", "Supplementary Tables S1-S8 in Markdown"),
]


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


entries = []
for src_rel, desc in DATA_FILES:
    src = ROOT / src_rel
    assert src.exists(), f"Missing data file: {src}"
    arc = f"data/{src.name}"
    entries.append((src, arc, desc))

for src_rel, desc in CODE_FILES:
    src = ROOT / src_rel
    assert src.exists(), f"Missing code file: {src}"
    arc = f"code/{src.name}"
    entries.append((src, arc, desc))

for src_rel, desc in EXTRA_FILES:
    src = ROOT / src_rel
    assert src.exists(), f"Missing extra file: {src}"
    arc = src.name
    entries.append((src, arc, desc))

readme_lines = [
    "# Peptide–MHC-I Binding Prediction — Supplementary Data & Code Package",
    "",
    'Accompanying archive for *"Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier"* (*Genomics, Proteomics & Bioinformatics*).',
    "",
    f"Total packaged files (excluding this README): **{len(entries)}** (every entry below is verified present with SHA-256 prefix).",
    "",
    "> Note: Trained `.keras` model weights (~50 MB) and the `pmhcbenchmark` NumPy package (`pmhc_models.npz`) are archived separately on Zenodo (`https://doi.org/10.5281/zenodo.23615308`) and GitHub (`https://github.com/woodhaha/peptide-mhc-benchmark`) to keep the journal supplementary zip compact.",
    "",
    "## File Inventory",
    "",
    "| Archive path | SHA-256 (first 16 hex) | Description |",
    "|---|---|---|",
]
for src, arc, desc in entries:
    readme_lines.append(f"| `{arc}` | `{sha256_file(src)}` | {desc} |")
readme_lines.append("")

with zipfile.ZipFile(OUT, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
    zf.writestr("README.md", "\n".join(readme_lines))
    for src, arc, _ in entries:
        zf.write(src, arc)

size_kb = OUT.stat().st_size / 1024.0
print(f"Wrote {OUT} ({len(entries) + 1} files including README.md, {size_kb:.1f} KB)")
