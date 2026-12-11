# Peptide-MHC Binding Prediction — Data Package

Accompanying data for "The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization" (target: *Genomics, Proteomics & Bioinformatics*).

## Contents

- `data/` — curated multi-allele dataset, predictor scores, and MS-eluted ligand analyses
  - `type_ab_dataset.json` — 14,488 IEDB positives (5 alleles; canonical 11,225 / Type A 151 / Type B 3,112)
  - `type_ab_deepffn_scores.json` — Deep FFN binding scores per peptide
  - `type_ab_mhcflurry_scores.json` — MHCflurry affinity scores per peptide
  - `multiseed_results.json` — rebalanced pan model 5-seed non-canonical sensitivities
  - `munis_typeab_scores.csv` — MUNIS (sequence-based) scores
  - `a0201_benchmark_42.csv`, `a0201_real_negatives.csv` — A*02:01 benchmark and protein-derived negatives
  - `experimental_label_scores.json`, `experimental_label_scores_deepffn.json` — experimental-label benchmark scores
  - `netmhcpan_42_results.csv`, `netmhcpan_42_standalone.csv` — NetMHCpan-4.1 results
  - `ms_eluted_HLA-{A_0101,A_0201,A_0301,B_0702,B_4403}.csv` — per-allele MS-eluted ligands
  - `ms_eluted_recognition.csv` — MS ligand recognition summary (Figure S4)
  - `ms_threshold_sweep.json` — MS non-canonical threshold-robustness sweep (0.30–0.95)
  - `ms_mhcflurry_percentile.json` — labeler-percentile stratification (MHCflurry 2.2.1, the labeler version)
  - `ms_mhcflurry_percentile_2537.json` — version-comparison stratification (MHCflurry 2.5.37, latest)
  - `noncanonical_overlap_check.json` — labeler-corpus overlap of the 125 frozen non-canonical epitopes (120/125 in-corpus)
  - `noncanonical_overlap_sensitivity.json` — per-allele sensitivity split by corpus overlap (4/5 recovery on corpus-absent peptides)
  - `netmhcpan42_comparison.json` — NetMHCpan-4.1b vs 4.2f under identical local protocol (519/42/6,524/nc125/MS non-canonical sets)
- `models/` — trained models
  - `deep_ffn_pan_seed{0,1,42,123,2024}.keras` — rebalanced pan model (5 seeds)
  - `deep_ffn_pan16.keras` — 15-allele panel model
  - `deep_ffn_pan_b7x4.keras` — B*07:02 upsampled 4× variant
  - `pmhc_models.npz` — NumPy-exported per-allele models (used by MS analysis scripts)
- `code/` — analysis scripts
  - `collect_type_ab.py` — multi-allele data curation
  - `eval_pan_multiseed.py` — 5-seed pan evaluation
  - `eval_pan16.py` — 15-allele panel evaluation
  - `score_deepffn_type_ab.py` — Deep FFN scoring
  - `temporal_holdout.py` — temporal holdout validation
  - `prepare_bigmhc_input.py` — BigMHC input preparation
  - `ms_threshold_sweep.py` — MS non-canonical threshold-robustness sweep
  - `ms_mhcflurry_percentile.py` — labeler-percentile stratification / version comparison
  - `noncanonical_overlap_check.py` — labeler-corpus overlap check for the frozen non-canonical epitopes
  - `run_netmhcpan42_compare.sh` / `analyze_netmhcpan42_compare.py` — NetMHCpan-4.1/4.2 comparison runner and analysis (WSL; requires DTU-licensed standalone builds)
- `figures/` — manuscript figure PDFs, matching the submitted manuscript numbering:
  Figure 1–6 (main) + Figure S1–S4 (supplementary)

## Reproducibility

Full pipeline available at https://github.com/woodhaha/peptide-mhc-benchmark.
Random seed for train/test split: 42.
MS analysis scripts run from the repository root (they read `02_Data/cleaned/ms_eluted_*.csv`
and `pmhc_models.npz`; identical copies are provided in `data/` and `models/`).
`ms_mhcflurry_percentile.py` uses the installed MHCflurry version; the two percentile JSONs
were generated with 2.2.1 (labeler) and 2.5.37 (latest), recorded in each file's `_metadata`.
