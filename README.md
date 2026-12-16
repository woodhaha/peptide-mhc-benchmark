# Peptide–MHC-I Binding Prediction Benchmark

> **Benchmark hygiene, cutpoint sensitivity, and the non-canonical binding frontier across five human HLA class I alleles.**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23615308.svg)](https://doi.org/10.5281/zenodo.23615308)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue)
![R 4.6.0+](https://img.shields.io/badge/R-4.6.0%2B-blue)

Systematic computational benchmark of six model architectures (5-seed paired evaluation), six peptide encodings (unified 5-fold cross-validation), label-source controls, external experimental validation, and five-allele generalization (*HLA-A\*02:01*, *A\*01:01*, *A\*03:01*, *B\*07:02*, and *B\*44:03*) including 25,601 verified mono-allelic mass-spectrometry-eluted ligands and a zero-contamination post-2022 temporal holdout.

**Manuscript**: *Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier* (submitted to *Genomics, Proteomics & Bioinformatics*; 6 main figures + Figures S1–S4, Tables 1–3 + Tables S1–S7, 44 numbered AMA references). Frozen v2.1.0 archive on Zenodo: [10.5281/zenodo.23615308](https://doi.org/10.5281/zenodo.23615308) (version DOI [10.5281/zenodo.25272537](https://doi.org/10.5281/zenodo.25272537)).

---

## Core Findings

### 1. Six-Architecture Benchmark (5-seed, *n* = 519 held-out *HLA-A\*02:01* test set)

| Model | Parameters | Test accuracy (5-seed mean ± SD) |
|---|---:|:---:|
| Deep FFN | 152,823 | **92.5% ± 1.0%** |
| LSTM | 23,939 | 91.0% ± 0.8% |
| CNN | 1,053,863 | 90.8% ± 0.6% |
| FFN (Nielsen) | 49,143 | 89.8% ± 1.1% |
| ResNet | 53,059 | 87.6% ± 1.3% |
| Random Forest | 100 trees | 78.7% ± 0.8% |

The top three neural architectures span 1.7 percentage points (Holm-adjusted paired McNemar *p* ≥ 0.676; top four within 2.7 pp). Under true i.i.d. random labels, all models collapse to chance (32.4–35.1%).

### 2. Cutpoint Sensitivity & Labeler Alignment

- On the held-out *HLA-A\*02:01* test set (*n* = 519), MHCflurry 2.2.1 (the labeler) and NetMHCpan-4.1 rank peptides nearly identically (Spearman ρ = 0.956) yet agree on only **62.24%** of discrete three-class labels (standalone BA 55.11%, EL 54.91%) because of a systematic percentile-rank offset (~2% vs. ~8%).
- On 6,524 experimentally measured *HLA-A\*02:01* affinities, the single-allele Deep FFN achieves ROC AUC **0.942** (per-allele *A\*02:01* Deep FFN **0.945**) versus verified MHCflurry 2.2.1 **0.950**.

### 3. External Validation & Five-Allele Non-Canonical Frontier

| Benchmark | Key Verified Result |
|---|---|
| 42 curated IEDB *HLA-A\*02:01* epitopes | Deep FFN sensitivity **97.6% (41/42)**, ROC AUC **0.974** (homopolymer spec 75.0%, IEDB negative spec 90.0%); NetMHCpan-4.1b BA 85.7% (*p* = 0.063), EL 90.5% (*p* = 0.250) |
| Unified 5-fold encoding CV (BLOSUM62 vs. ESM-2) | BLOSUM62 **93.1% ± 0.6%** vs. ESM-2 t12 **91.0% ± 0.6%** (*p* = 0.002), t33 (650M) **90.5% ± 0.7%** (*p* = 0.001), t6 **81.6% ± 0.7%**, t6 mean pool **62.5% ± 0.8%** |
| Matched canonical vs. non-canonical (unified motif; *n* = 4,027 / 2,197) | Canonical aligned to 0.95 → non-canonical: Deep FFN **0.268**, MHCflurry 2.2.1 **0.384**, BigMHC **0.530**, MUNIS **0.585** |
| Verified mono-allelic MS-eluted 9-mers (*n* = 25,601, 5 alleles) | Canonical **97.7–100.0%** vs. non-canonical: Deep FFN **16.7–57.8%**, MHCflurry 2.2.1 **44.4–85.6%**, MHCflurry 2.5.37 **44.4–89.8%**, NetMHCpan-4.1b EL **38.6–58.5%** (BA **29.3–43.7%**), NetMHCpan-4.2f EL **37.7–58.0%** (BA **32.1–47.1%**), MUNIS **64.0–90.9%** (nominal; **52.3–74.1%** at canonical-95 alignment), BigMHC_EL **16.7–54.9%** (canonical-95 aligned) |
| Zero-contamination post-2022 temporal holdout (0/812 in-corpus) | *A\*02:01* 0.730 → 0.625 (*p* = 0.032); *A\*01:01* 0.605 → 0.503 (*p* = 0.043); *A\*03:01* 0.815 → 0.790 (*p* = 0.616); *B\*07:02* 0.720 → 0.815 (*p* = 0.033); *B\*44:03* 0.955 → 0.316 (*n* = 19, *p* < 0.001) |
| Cancer hotspot mutation scan (16 mutations, 69 windows) | **7 epitope-altering events** (*\|ΔS\|* ≥ 0.20), led by *KRAS* G12V (`YKLVVVGAV`, +0.50) and *TP53* R248W (`MNWRPILTI`, +0.43) |

---

## Standalone Benchmark-Hygiene CLI (`peptide_audit.py`)

`peptide_audit.py` is a zero-private-path command-line tool implementing the four benchmark-hygiene checks recommended in the manuscript:

```bash
# 1. Cutpoint sensitivity diagnostic (rank correlation, cutpoint alignment & natural-prior agreement)
python peptide_audit.py cutpoint --csv scores.csv --col-a mhcflurry_rank --col-b netmhcpan_rank

# 2. Label-null control (verify random-label accuracy against exact-chance floor)
python peptide_audit.py null --accuracy 0.345 --n 519 --n-classes 3

# 3. Frozen snapshot integrity manifest (SHA-256)
python peptide_audit.py snapshot 02_Data/cleaned/temporal_holdout_clean_frozen.json

# 4. Manuscript / artifact consistency tripwire audit (via audit_config.json)
python peptide_audit.py check --config audit_config.json
```

---

## Standalone Predictor Package (`pmhcbenchmark`)

Trained BLOSUM62 per-allele Deep FFNs for five HLA class I alleles (*HLA-A\*02:01*, *A\*01:01*, *A\*03:01*, *B\*07:02*, *B\*44:03*) are packaged in `pmhcbenchmark/` (weights in `pmhcbenchmark/data/pmhc_models.npz`, pure NumPy inference):

```bash
pip install -e .

pmhc-predict YKLVVVGAV --allele HLA-A*02:01
pmhc-predict YKLVVVGAV,GILGFVFTL --allele HLA-A*02:01
pmhc-predict --file peptides.txt --allele HLA-B*07:02

# or without installing
python -m pmhcbenchmark YKLVVVGAV
```

Each per-allele model was trained on MHCflurry 2.2.1-labeled balanced 9-mer corpora (*n* = 6,267–16,098 per allele) using symmetric BLOSUM62 encoding (`9 × 20`) and a unified binder score `P(SB) + P(WB)` (threshold 0.50).

---

## Reproducing the Analysis Pipeline

Key reproducible scripts (Python 3.10+ / PyTorch / Keras 3 + R 4.6 for composite ggplot2 figures):

```bash
# 1. Core 5-seed architecture benchmark & paired Holm-McNemar statistics (Table S1)
python scripts/multiseed_table2_s1.py

# 2. Unified 5-fold CV across BLOSUM62 and ESM-2 encodings (Table S3)
python scripts/cv_encodings_unified.py

# 3. Five-allele leak-free per-allele & inverse-frequency-weighted pan-allele training
python src/train_allele_v2.py all
python src/train_pan_multiseed.py
python export_weights.py

# 4. Build verified mono-allelic MS, zero-contamination temporal, and unified non-canonical sets from IEDB bulk export
python scripts/build_clean_iedb_benchmarks.py --zip <path/to/mhc_ligand_full_single_file.zip>

# 5. Evaluate all multi-allele, temporal, MS, 6,524-affinity, and matched-alignment benchmarks
python scripts/evaluate_all_clean_benchmarks.py --models --mhc221 --mhc2537
python scripts/run_netmhcpan_monoallelic_ms.py
python scripts/recompute_6524_benchmark.py --mhcflurry-only --models
python scripts/recompute_s2a_matched.py

# 6. Regenerate all 6 main + 4 supplementary figures and run GPB figure QA
Rscript scripts/merge_figures.R
python src/regenerate_multi_allele_figures.py
python scripts/regenerate_figure3.py
python scripts/merge_fig4_fig5.py
python scripts/fig_sequence_motif_rules.py
Rscript scripts/merge_figures_fig6.R
python scripts/merge_supplementary.py
python scripts/audit_gpb_figures.py --column 146.6
```

---

## Repository Structure

```
├── 02_Data/                        # Original read-only HLA-A*02:01 corpora & cleaned benchmark datasets
├── 03_Analysis/                    # Single-allele symmetric-BLOSUM62 checkpoints & analysis tables
├── 06_Logs/                        # Audit logs, pan/temporal adjudication JSONs, and ROC score tables
├── figures/                        # Finalized Figures 1–6 and Supplementary Figures S1–S4 (PNG previews)
├── models/                         # Retrained per-allele and 5-seed weighted pan-allele .keras checkpoints
├── pmhcbenchmark/                  # Pure-NumPy inference package for the five HLA class I alleles
├── scripts/                        # End-to-end benchmark, evaluation, plotting, and GPB figure QA scripts
├── src/                            # Multi-allele training, weight export, and Figure 2 generation scripts
├── supplementary/                  # Supplementary Tables S1–S7, motif rules report, and supplementary_data.zip
├── peptide_audit.py                # Standalone benchmark-hygiene CLI
├── audit_config.json               # Manuscript consistency tripwire configuration
├── CITATION.cff                    # Machine-readable citation metadata (Zenodo DOI 10.5281/zenodo.23615308)
└── LICENSE                         # MIT License
```

---

## Citation

```bibtex
@article{zhuang2026noncanonical,
  title={Benchmark Hygiene in Peptide--MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier},
  author={Zhuang, Xiaopeng and Huang, Yunshi and Chen, Weisheng and Cai, Yiqi and Zhou, Zhuxian and Zhou, Zhuha},
  journal={Submitted to Genomics, Proteomics \& Bioinformatics},
  year={2026}
}
```

## License & Contact

MIT License — see [LICENSE](LICENSE).  
Corresponding author: **Zhuha Zhou** (`zhouzhuha@wmu.edu.cn`), Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University.
