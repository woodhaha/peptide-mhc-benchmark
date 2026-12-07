# Peptide-MHC Binding Prediction Benchmark

> **A systematic benchmark showing that benchmark composition can manufacture false conclusions — and that cutpoint sensitivity is a named failure mode in peptide-MHC-I benchmarking.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
![R 4.6.0+](https://img.shields.io/badge/R-4.6.0%2B-blue)
![Python 3.13+](https://img.shields.io/badge/Python-3.13%2B-blue)

Systematic benchmarking of six deep-learning architectures (with multi-seed estimates) for HLA-A\*02:01 peptide-MHC-I binding prediction, external validation against 42 IEDB epitopes (after re-verification excluded seven mis-annotated peptides), and a data-integrity re-analysis that corrected two benchmark artifacts.

**Manuscript**: `06_Bioinformatics_Submission/manuscript_bioinformatics_v2.md` (authoryear source) → `manuscript_plos_numbered.md` (40 numbered references, ~5,500 words, 6 figures + S1–S4) — targeting *Genomics, Proteomics & Bioinformatics* (GPB)

---

## Core Findings

| Model | Accuracy (5-seed mean ± SD) |
|-------|:---------------------------:|
| CNN | **91.5% ± 0.8%** |
| Deep FFN | 90.6% ± 1.2% |
| FFN (Nielsen) | 89.8% ± 1.1% |
| LSTM | 89.7% ± 0.9% |
| ResNet | 87.6% ± 1.8% |
| Random Forest | 79.7% ± 0.4% |

Architecture has a modest effect (top four within ~2 pp; CNN modestly best). Random labels fall to chance (~33%), confirming no noise overfitting. The genuinely hard problem is **non-canonical binding**: a zero-parameter anchor rule underperforms the trained model, which recovers non-canonical binders the rule misses.

---

## Key Results

| Metric | Value |
|--------|:-----:|
| Best architecture | CNN (1.05M parameters) |
| IEDB sensitivity | **97.6%** (41/42) |
| IEDB ROC AUC | **0.970** |
| Anchor-rule baseline | sensitivity 0.79 on canonical peptides |
| Non-canonical plateau | ~0.65 across 4 sequence predictors |
| Cancer neoepitopes | p53 R248W (`MNWRPILTI`), KRAS G12V (`YKLVVVGAV`) |

---

## Repository Structure

```
├── 01_Literature/           # Literature review + notes
├── 02_Data/                 # Features, predictions, results
│   ├── raw/                 # Original feature matrices
│   └── cleaned/             # Processed benchmark results
├── 03_Analysis/             # ALL code
│   ├── R_scripts/           # R analysis (peptide_mhc_binding_study.R, 1,700+ lines)
│   ├── Python_scripts/      # Python benchmarks
│   ├── figures/             # Publication-quality figures (Nature palette)
│   └── models/              # Trained .keras models
├── 04_Manuscript/           # Manuscript + tables + reports
│   ├── manuscript.md        # Primary draft
│   ├── tables/              # Tables 1-5
│   └── reports/             # 10 analysis reports
├── 05_Submission/           # Supplementary figures, tables, MD notes
├── 06_Bioinformatics_Submission/  # Current submission — Genomics, Proteomics & Bioinformatics (GPB)
├── 06_Logs/                 # Decisions + change log
├── docking/                 # Structural analysis (withdrawn — not in submission)
│   ├── salt_bridge_validate.py    # K-E63 (withdrawn)
│   ├── md_salt_bridge.py          # MD simulation (withdrawn)
│   ├── visualize_salt_bridge.py   # Publication figures (withdrawn)
│   ├── 1DUZ.pdb                   # Template structure
│   ├── figures/                   # Docking figures
│   └── hdock_results/             # HDOCKlite outputs
├── CLAUDE.md                # Project constitution
└── RUN_PIPELINE.md          # Full pipeline docs
```

---

## Quick Start

### Prerequisites

```bash
# R 4.6.0+
install.packages(c("keras", "tensorflow", "pROC", "tidyverse", "caret", "ggsci", "gridExtra"))

# Python 3.13+
pip install openmm pdbfixer py3Dmol matplotlib numpy biopython tensorflow mhcflurry
```

### Reproduce All Results

```bash
# Step 1: Train models and generate benchmark results
cd 03_Analysis/R_scripts && Rscript run_main_pipeline.R

# Step 2: Regenerate all figures (Nature Publishing Group palette)
Rscript regenerate_all_figures_nature.R

# Step 3: MHCflurry direct comparison
cd ../03_Analysis/Python_scripts && python mhcflurry_direct_compare.py
```

---

## Software

The trained per-allele Deep FFN is distributed as the `pmhcbenchmark` Python package.

```bash
pip install -e .                          # from the repo root

pmhc-predict YKLVVVGAV                    # score = P(weak binder) + P(strong binder)
pmhc-predict YKLVVVGAV,GILGFVFTL --allele HLA-A*02:01
pmhc-predict --file peptides.txt --allele HLA-B*07:02

# or without installing
python -m pmhcbenchmark YKLVVVGAV
```

Five HLA class I alleles are supported (A\*02:01, A\*01:01, A\*03:01, B\*07:02, B\*44:03). Models are BLOSUM62-encoded per-allele Deep FFNs trained on IEDB positives with protein-background negatives; a score ≥ 0.5 is classified as a binder.

## Methodological Highlights

### Benchmark Artifacts (Methods Hygiene)

Two apparent findings dissolved under controlled re-analysis:

```
label quality dominates  → degenerate random-null artifact
Deep FFN > CNN           → stale-checkpoint artifact
```

A true i.i.d. random-label control falls to chance (~33%), and multi-seed re-training shows a CNN ranks above the Deep FFN (a small, statistically inconclusive margin).

### MHCflurry Cutpoint Sensitivity

When MHCflurry 2.2.1 is evaluated on the held-out test set (which it labelled), it achieves **100% accuracy** — quantifying the 8.5 percentage point gap as the information loss between a known decision boundary and a finite-sample approximation.

---

## Figures

| Figure | Description |
|--------|-------------|
| **Figure 1** | Model performance comparison across six architectures (accuracy, 5-seed mean ± SD) |
| **Figure 2** | Architecture comparison + label-source controls — MHCflurry (90.6%), PSSM (82.6%), random (chance ~33%) |
| **Figure 3** | IEDB benchmark — ROC curve (AUC 0.970), confusion matrix, per-epitope scores |
| **Figure 4** | Protein epitope scanning — SB/WB/NB distribution across 10 proteins |
| **Figure 5** | Cancer hotspot mutation analysis — delta scores for 8 epitope-altering events (7 mutations) |
| **Figure 6** | t-SNE of the Deep FFN 45-dim penultimate layer, coloured by binding class |
| **Figure 7** | ESM-2 embedding comparison — 5 encoding strategies |

---

## Citation

```bibtex
@article{zhou2026benchmarking,
  title={The Non-Canonical Frontier of Peptide-MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization},
  author={Zhuang, Xiaopeng and Huang, Yunshi and Chen, Weisheng and Cai, Yiqi and Zhou, Zhuxian and Zhou, Zhuha},
  journal={Submitted},
  year={2026}
}
```

---

## License

MIT License — see [LICENSE](LICENSE) for details.

## Contact

Zhuha Zhou — zhouzhuha@wmu.edu.cn — Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University
