# Peptide–MHC-I Binding Prediction Benchmark

> **Benchmark hygiene, cutpoint sensitivity, and the non-canonical binding frontier across five human HLA class I alleles.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-blue)
![R 4.6.0+](https://img.shields.io/badge/R-4.6.0%2B-blue)

Systematic computational benchmark of six model architectures (5-seed paired evaluation), six peptide encodings (5-fold cross-validation with Nadeau–Bengio overlap-corrected t-tests), label-source controls, external experimental validation, and five-allele generalization (*HLA-A\*02:01*, *A\*01:01*, *A\*03:01*, *B\*07:02*, and *B\*44:03*) including 25,601 verified mono-allelic mass-spectrometry-eluted ligands and a zero-exact-overlap, Hamming-stratified post-2022 temporal holdout.

**Manuscript**: *Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier* (49 numbered references, 6 main figures, Online Resources 1–3: Figs. S1–S4, Tables S1–S7, and Supplementary Data) — targeting *Interdisciplinary Sciences: Computational Life Sciences* (Springer).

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

The top three neural architectures span 1.7 percentage points (top four within 2.7 pp; all-15-pair Holm-adjusted McNemar non-significant). Under true i.i.d. random labels, all models collapse to chance (32.4–35.1%).

### 2. Cutpoint Sensitivity & Labeler Alignment

- On the held-out *HLA-A\*02:01* test set (*n* = 519), MHCflurry 2.2.1 (the labeler) and NetMHCpan-4.1 rank peptides nearly identically (Spearman ρ = 0.956) yet agree on only **62.24%** of balanced three-class hard labels (95.6% [95% CI 95.3–96.0%] under the uniform random-9-mer prior, κ = 0.539; standalone BA 55.11%, EL 54.91%) because of a ~4-fold percentile-cutpoint offset (MHCflurry 2% ≈ NetMHCpan ~8%; binary agreement 73.4% → 96.1% on alignment, and 65.3–71.9% → 94.8–97.7% across standalone 4.1b/4.2f).
- On 6,524 experimentally measured *HLA-A\*02:01* affinities, the single-allele Deep FFN achieves ROC AUC **0.942** (Brier 0.124, ECE 0.123; per-allele *A\*02:01* Deep FFN **0.945**, Brier 0.095, ECE 0.086) versus verified MHCflurry 2.2.1 **0.950**.

### 3. External Validation & Five-Allele Non-Canonical Frontier

| Benchmark | Key Verified Result |
|---|---|
| 42 curated IEDB *HLA-A\*02:01* epitopes | Deep FFN sensitivity **97.6% (41/42)**, real-negative spec 85.0% (per-allele 90.0%, AUC 0.987; homopolymer spec 75.0%, AUC **0.974**); NetMHCpan-4.1b BA **85.7%** (*p* = 0.063), EL 90.5% (*p* = 0.250); NetMHCpan-4.2f BA 88.1%, EL 85.7% |
| 5-fold encoding CV (BLOSUM62 vs. ESM-2; Nadeau–Bengio) | BLOSUM62 **93.1% ± 0.6%** vs. ESM-2 t12 **91.0% ± 0.6%** (*p*_NB = 0.007), t12 + L2 **90.8% ± 1.4%** (*p*_NB = 0.077), t33 (650M) **90.5% ± 0.7%** (*p*_NB = 0.006), t6 **81.6% ± 0.7%**, t6 mean pool **62.5% ± 0.8%** |
| Per-allele matched canonical vs. non-canonical (*n* = 4,027 / 2,197) | Canonical aligned per allele to 0.95 → micro non-canonical: Deep FFN **0.269**, MHCflurry 2.2.1 **0.343**, BigMHC **0.465**, MUNIS **0.560** (macro 0.208–0.483) |
| Verified mono-allelic MS-eluted 9-mers (*n* = 25,601, 5 alleles) | Canonical **97.7–100.0%** vs. raw non-canonical: Deep FFN **16.7–57.8%** (post-decontamination: A\*02:01 78.7%, B\*07:02 51.5%, A\*01:01 48.5%, A\*03:01 32.1%), NetMHCpan-4.2f EL **37.7–58.0%** (65.1–79.3% clean on A\*02:01/A\*01:01/B\*07:02), MHCflurry 2.2.1 **44.4–85.6%**, MHCflurry 2.5.37 (`release 2.3.0`, 49.4–96.7% NC overlap) **44.4–89.8%** |
| Zero-exact-overlap & Hamming `d ≥ 3` temporal holdout | *A\*02:01* 0.730 → 0.625 (raw *p* = 0.032, Holm *p* = 0.129; CMH *p* = 0.058; distant `d ≥ 3`: 0.581, −14.9 pp; MS-only −19.3 pp vs Bind-only +21.6 pp, Breslow–Day *p* = 0.00035) |
| Cautionary cancer hotspot scan (16 hotspots, 144 registers) | 3 replicated canonical *KRAS* G12 enhancements (`LVVVGA[V/C/D]GV`); all 4 `CREATED/DESTROYED` hits rejected as NB by per-allele & MHCflurry 2.2.1; clinically validated *TP53* R175H (`HMTEVVRHC`, ΔS = +0.071) missed by `|ΔS| ≥ 0.20` |

---

## Standalone Benchmark-Hygiene CLI (`peptide_audit.py`)

`peptide_audit.py` is a zero-private-dependency command-line tool implementing the core empirical checks of Table 3 in the manuscript:

```bash
# 1. Cutpoint sensitivity diagnostic (rank correlation, cutpoint alignment, prior-reweighted agreement/CI/kappa/PPV)
python peptide_audit.py cutpoint --csv 02_Data/cleaned/cutpoint_519_joined.csv --col-a mhcflurry_rank --col-b netmhcpan_rank

# 2. Label-null control (verify random-label accuracy against exact-chance floor)
python peptide_audit.py null --accuracy 0.345 --n 519 --n-classes 3

# 3. Frozen snapshot integrity manifest (SHA-256 + runtime package versions)
python peptide_audit.py snapshot 02_Data/cleaned/temporal_holdout_clean_frozen.json

# 4. Manuscript / artifact consistency tripwire audit (via audit_config.json)
python peptide_audit.py check --config audit_config.json
```

---

## Standalone Predictor Package (`pmhcbenchmark`)

Trained BLOSUM62 per-allele Deep FFNs for five HLA class I alleles (*HLA-A\*02:01*, *A\*01:01*, *A\*03:01*, *B\*07:02*, *B\*44:03*) are packaged in `pmhcbenchmark/` (weights in `pmhcbenchmark/data/pmhc_models.npz`, pure NumPy inference):

```bash
pip install -e .

pmhc-predict GILGFVFTL --allele HLA-A*02:01
pmhc-predict GILGFVFTL,LVVVGAVGV --allele HLA-A*02:01
pmhc-predict --file peptides.txt --allele HLA-B*07:02

# or without installing
python -m pmhcbenchmark GILGFVFTL
```

Each per-allele model was trained on MHCflurry 2.2.1-labeled balanced 9-mer corpora (*n* = 6,267–16,098 per allele) using symmetric BLOSUM62 encoding (`9 × 20`) and a unified binder score `P(SB) + P(WB)` (threshold 0.50).

---

## Reproducing the Analysis Pipeline

Key reproducible scripts (Python 3.10+ / PyTorch / Keras 3 + R 4.6 for composite ggplot2 figures):

```bash
# 1. Core 5-seed architecture benchmark & paired Holm-McNemar statistics (Table 2, Table S1)
python scripts/multiseed_table2_s1.py

# 2. Unified 5-fold CV across BLOSUM62 and ESM-2 encodings (Table 4)
python scripts/cv_encodings_unified.py

# 3. Five-allele leak-free per-allele & inverse-frequency-weighted pan-allele training
python src/train_allele_v2.py all
python src/train_pan_multiseed.py
python export_weights.py

# 4. Build verified mono-allelic MS, temporal holdout, and unified non-canonical sets from IEDB bulk export
python scripts/build_clean_iedb_benchmarks.py --zip <path/to/mhc_ligand_full_single_file.zip>

# 5. Evaluate all multi-allele, temporal, MS, 6,524-affinity, per-allele matched-alignment, and audit controls
python scripts/evaluate_all_clean_benchmarks.py --models --mhc221 --mhc2537
python scripts/run_netmhcpan_monoallelic_ms.py
python scripts/recompute_6524_benchmark.py --mhcflurry-only --models
python scripts/recompute_s2a_matched.py
python scripts/recompute_review_r1_fixes.py

# 6. Rebuild publication figures & ISCLS submission bundle
python scripts/fig_sequence_motif_rules.py
python scripts/merge_supplementary.py
python scripts/build_figS3_cns.py
python scripts/build_iscls_submission.py
python peptide_audit.py
```

---

## Repository Structure

```
├── 02_Data/
│   ├── raw/                        # Original read-only HLA-A*02:01 benchmark corpora
│   └── cleaned/                    # Verified benchmark datasets, scores, and summary JSONs/CSVs
├── 06_Bioinformatics_Submission/   # Canonical numbered manuscript and master figure PDFs
├── 06_Logs/                        # Audit logs, multi-allele/temporal adjudication JSONs, ROC score tables
├── iscls_submission/               # Submission-ready ISCLS DOCX/PDF, EPS figures, Graphical Abstract & ESM 1–3
├── models/                         # Retrained per-allele and 5-seed weighted multi-allele .keras checkpoints
├── pmhcbenchmark/                  # Pure-NumPy inference package for the five HLA class I alleles
├── scripts/                        # End-to-end benchmark, evaluation, plotting, and submission build scripts
├── src/                            # Multi-allele training, weight export, and Fig. 2 generation scripts
├── peptide_audit.py                # Standalone benchmark-hygiene CLI
├── audit_config.json               # Manuscript consistency tripwire configuration
└── LICENSE                         # MIT License
```

---

## Citation

```bibtex
@article{zhuang2026benchmarkhygiene,
  title={Benchmark Hygiene in Peptide--MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier},
  author={Zhuang, Xiaopeng and Huang, Yunshi and Chen, Weisheng and Cai, Yiqi and Zhou, Zhuxian and Zhou, Zhuha},
  journal={Submitted to Interdisciplinary Sciences: Computational Life Sciences},
  year={2026}
}
```

## License & Contact

MIT License — see [LICENSE](LICENSE).  
Corresponding author: **Zhuha Zhou** (`zhouzhuha@wmu.edu.cn`), Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University.
