# Supplementary Tables

**Manuscript**: *Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier*

---

**Table S1.** Classifier performance, per-class F1 scores, and weak-binder (WB) precision on the MHCflurry 2.2.1–labeled HLA-A\*02:01 test set (five-seed mean ± SD across seeds 0, 1, 42, 123, 2024; `ddof=1`; n = 519).

| Model | Parameters | Accuracy (%) | Bootstrap 95% CI (%) | NB F1 | WB F1 | SB F1 | WB prec. |
|------------------------------------|:----------:|:------------:|:--------------------:|:-----------:|:-----------:|:-----------:|:--------:|
| Deep FFN | 152,823 | **92.5 ± 1.0** | 90.7–94.2 | 0.972 ± 0.004 | 0.893 ± 0.013 | 0.917 ± 0.013 | 0.892 |
| LSTM | 23,939 | 91.0 ± 0.8 | 88.9–93.0 | 0.961 ± 0.005 | 0.873 ± 0.011 | 0.902 ± 0.008 | 0.858 |
| CNN | 1,053,863 | 90.8 ± 0.6 | 88.8–92.8 | 0.962 ± 0.004 | 0.870 ± 0.007 | 0.899 ± 0.013 | 0.861 |
| FFN (Nielsen) | 49,143 | 89.8 ± 1.1 | 87.6–92.0 | 0.963 ± 0.006 | 0.858 ± 0.016 | 0.881 ± 0.016 | 0.834 |
| ResNet (2-block) | 53,059 | 87.6 ± 1.3 | 85.4–89.7 | 0.953 ± 0.005 | 0.831 ± 0.015 | 0.855 ± 0.022 | 0.794 |
| Random Forest | — | 78.7 ± 0.8 | 75.4–81.9 | 0.923 ± 0.005 | 0.693 ± 0.015 | 0.766 ± 0.012 | 0.696 |
| MHCflurry 2.2.1 (labeler)<sup>†</sup> | — | 100.0 | — | — | — | — | — |
| NetMHCpan-4.1 (DTU web)<sup>†</sup> | — | 62.24 | — | — | — | — | — |
| NetMHCpan-4.1b (standalone BA / EL)<sup>†</sup> | — | 55.11 / 54.91 | — | — | — | — | — |

<sup>†</sup> Accuracy measures agreement with MHCflurry 2.2.1 test labels (158 NB, 181 WB, 180 SB). MHCflurry scores 100% as the labeler ceiling; NetMHCpan-4.1 web and standalone 4.1b disagreement quantifies cutpoint calibration and calibration-provenance sensitivity (§2.6). Weak-binder (WB) F1 is consistently the lowest class across all six architectures.

\newpage

**Table S2.** Deep FFN performance across label-source controls (five-seed mean ± SD, `ddof=1`).

| Label source | Accuracy (%) | Notes |
|--------------|:------------:|-------|
| MHCflurry 2.2.1 labels | 92.5 ± 1.0 | 5,190 peptides (4,671 train / 519 test), 5 seeds |
| Crystallographic PSSM | 82.6 ± 2.8 | Separate 15,000-peptide pool (1,152 balanced / 115 test), 5 seeds (CNN 84.7 ± 1.6%, RF 84.2 ± 1.1%) |
| Random (i.i.d. uniform) | 34.5 ± 1.7 | Chance-level null (expected 33.3%), 5 seeds |

---

**Table S3.** Unified five-fold stratified cross-validation accuracy across peptide-encoding strategies (n = 5,190; sample SD `ddof=1`).

| Encoding strategy | Dim | 5-fold CV accuracy (%) | Macro F1 | Paired t-test p vs BLOSUM62<sup>†</sup> |
|-------------------|:---:|:----------------------:|:--------:|:---------------------------:|
| BLOSUM62 (row-normalized) | 180 | **93.1 ± 0.6** | 0.932 | — |
| ESM-2 t12 per-position | 4,320 | 91.0 ± 0.6 | 0.911 | 0.002 |
| ESM-2 t12 per-position + L2 (1e-3) | 4,320 | 90.8 ± 1.4 | 0.908 | 0.024 |
| ESM-2 t33 (650M) per-position | 11,520 | 90.5 ± 0.7 | 0.906 | 0.001 |
| ESM-2 t6 per-position | 2,880 | 81.6 ± 0.7 | 0.817 | < 0.001 |
| ESM-2 t6 mean-pooled | 320 | 62.5 ± 0.8 | 0.623 | < 0.001 |

<sup>†</sup> Unadjusted two-sided paired fold-level t-tests across five CV folds (all five comparisons remain p ≤ 0.024 after Holm correction; note standard k-fold training-overlap caveat).

\newpage

**Table S4.** Five-allele generalization on curated canonical and unified non-canonical benchmarks at fixed threshold 0.95 (25 positives + 100 negatives per allele).

| Allele | Canonical sens. (95% CI) | Canonical spec. (95% CI) | Non-canon. per-allele sens. (95% CI) | Non-canon. per-allele spec. | Downsampled pan sens. | Weighted pan 5-seed sens. (mean ± SD) | Weighted pan spec. |
|--------------|:-------------------:|:-------------------:|:------------------------:|:----------------:|:----------------:|:-------------------------:|:--------------:|
| HLA-A\*02:01 | 1.00 (0.87–1.00) | 0.96 (0.90–0.98) | 1.00 (0.87–1.00) | 0.95 | 1.00 | 1.000 ± 0.000 | 0.95 |
| HLA-A\*01:01 | 1.00 (0.87–1.00) | 0.98 (0.93–0.99) | 0.72 (0.52–0.86) | 0.97 | 0.84 | 0.760 ± 0.069 | 0.98 |
| HLA-A\*03:01 | 1.00 (0.87–1.00) | 0.96 (0.90–0.98) | 0.96 (0.80–0.99) | 0.97 | 0.64 | 0.912 ± 0.034 | 0.98 |
| HLA-B\*07:02 | 1.00 (0.87–1.00) | 0.99 (0.95–1.00) | 0.56 (0.37–0.73) | 0.98 | 0.68 | 0.744 ± 0.046 | 0.98 |
| HLA-B\*44:03 | 1.00 (0.87–1.00) | 0.98 (0.93–0.99) | 0.16 (0.06–0.35) | 0.99 | 0.28 | 0.296 ± 0.046 | 0.99 |

<sup>†</sup> All columns evaluated at the single pre-specified threshold `P(SB) + P(WB) ≥ 0.95` (Wilson 95% CIs). Weighted pan uses leak-free inverse-allele-frequency loss weighting applied strictly inside the training fold after stratified splitting.

\newpage

**Table S5.** External validation on the HLA-A\*02:01 IEDB benchmark (42 verified epitopes; unified binder probability `P(SB) + P(WB) ≥ 0.5`).

| Model / Metric | Sensitivity (42 pos; 95% CI) | Specificity (20 homopolymers; 95% CI) | Specificity (20 IEDB neg; 95% CI) | Precision / F1 / ROC AUC<sup>†</sup> |
|----------------|:---:|:---:|:---:|:---:|
| Deep FFN (single-allele) | 97.6% (41/42; 87.7–99.6%) | 75.0% (15/20; 53.1–88.8%) | 85.0% (17/20; 64.0–94.8%) | 89.1% (41/46) / 0.932 / 0.974 |
| Deep FFN (per-allele A\*02:01) | 97.6% (41/42; 87.7–99.6%) | 80.0% (16/20; 58.4–91.9%) | 90.0% (18/20; 69.9–97.2%) | 91.1% (41/45) / 0.943 / — |
| NetMHCpan-4.1b (BA_Rank < 2%) | 85.7% (36/42; 72.2–93.3%) | 90.0% (18/20; 69.9–97.2%) | 100.0% (20/20; 83.9–100.0%) | — |
| NetMHCpan-4.1b (EL_Rank < 2%) | 90.5% (38/42; 77.9–96.2%) | 95.0% (19/20; 76.4–99.1%) | 100.0% (20/20; 83.9–100.0%) | — |
| Anchor rule (narrow p2/p9) | 78.6% (33/42; 64.1–88.3%) | 90.0% (18/20; 69.9–97.2%) | 80.0% (16/20; 58.4–91.9%) | — |

<sup>†</sup> Precision, F1, and ROC AUC computed on the 42 positives versus 20 homopolymers using the unified `P(SB) + P(WB)` score; exact McNemar vs Deep FFN on the 42 positives gave p = 0.063 (BA_Rank) and p = 0.250 (EL_Rank).

---

**Table S6.** Binder-altering cancer hotspot mutation events on HLA-A\*02:01 (`|ΔS| ≥ 0.20`, excluding `NB → NB` pairs).

| Mutation | WT peptide | Mutant peptide | Class transition | Effect | ΔS<sup>†</sup> |
|----------|------------|----------------|------------------|--------|-----:|
| KRAS G12V | YKLVVVGAG | YKLVVVGAV | NB → WB | CREATED | +0.50 |
| p53 R248W | MNRRPILTI | MNWRPILTI | NB → WB | CREATED | +0.43 |
| p53 R249S | NRRPILTII | NRSPILTII | NB → WB | CREATED | +0.30 |
| KRAS G12V | LVVVGAGGV | LVVVGAVGV | WB → SB | ENHANCED | +0.30 |
| KRAS G12D | LVVVGAGGV | LVVVGADGV | WB → SB | ENHANCED | +0.23 |
| KRAS G12C | LVVVGAGGV | LVVVGACGV | WB → SB | ENHANCED | +0.23 |
| KRAS G13D | GVGKSALTI | DVGKSALTI | WB → NB | DESTROYED | −0.35 |

<sup>†</sup> `S = P(SB) + 0.5·P(WB)` is the ordinal binding score; all 13 non-unchanged raw mutation windows (including `KRAS A146T`, `GIPFIETSA → GIPFIETST`, `NB → NB`, `ΔS = −0.23`) are provided in Supplementary Data (`mutation_scan_results.csv`).

\newpage

**Table S7.** Exploratory TCGA bulk-tumor immune-gene expression comparisons across cohorts with `n_mut ≥ 5` (38 finite gene–cohort tests; SKCM p53 R248W with `n_mut = 2` excluded).

| Mutation | TCGA cohort | Expression scale | `n_mut` / `n_wt` | Genes tested | Raw Mann–Whitney p range | BH-adjusted p (38 tests) |
|----------|-------------|------------------|:----------------:|:------------:|:------------------------:|:------------------------:|
| KRAS G12V | PAAD | `log2(RSEM + 1)` | 40 / 139 | 8 | 0.447–0.985 | 0.985 |
| KRAS G12V | LUAD | `log2(RSEM + 1)` | 20 / 497 | 8 | 0.393–0.923 | 0.985 |
| KRAS G12V | COADREAD | Microarray `log2` | 20 / 202 | 7 (no CD8A) | 0.166–0.961 | 0.985 |
| p53 R248W | ESCA | `log2(RSEM + 1)` | 7 / 178 | 8 | 0.123–0.964 | 0.985 |
| p53 R248W | COADREAD | Microarray `log2` | 7 / 215 | 7 (no CD8A) | 0.077–0.620 | 0.985 |

<sup>†</sup> Full 38-row gene-by-cohort table provided in `tcga_immune_test_results.csv` inside `supplementary_data.zip`. Cohorts are not stratified by patient HLA-A\*02:01 genotype.

\newpage

**Table S8.** Population-scale recognition of 25,601 verified mono-allelic, unmodified MS-eluted 9-mers (`Single allele present`, IEDB bulk archive) across predictors and decision thresholds under the unified five-allele motif definition.

| Allele | Total n (Canon / NC) | Deep FFN Canon @0.5 (95% CI) | Deep FFN NC @0.5 (95% CI) | Deep FFN NC 0.30→0.95 | MF 2.2.1 NC (<2%)<sup>‡</sup> | MF 2.5.37 NC (<2%)<sup>‡</sup> | NMP 4.1b NC (EL / BA) | NMP 4.2f NC (EL / BA) |
|--------|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| HLA-A\*02:01 | 10,494 (8,073 / 2,421) | 97.7% (97.4–98.0%) | 57.8% (55.9–59.8%) | 58.7→54.2% | 61.9% | 87.2% | 58.5% / 42.6% | 58.0% / 44.2% |
| HLA-A\*01:01 | 2,358 (1,639 / 719) | 99.1% (98.6–99.5%) | 38.5% (35.0–42.1%) | 41.5→26.0% | 62.9% | 66.9% | 55.2% / 43.7% | 55.2% / 47.1% |
| HLA-A\*03:01 | 3,251 (2,927 / 324) | 98.2% (97.6–98.6%) | 29.9% (25.2–35.1%) | 30.9→22.5% | 57.4% | 56.5% | 38.6% / 29.3% | 37.7% / 32.1% |
| HLA-B\*07:02 | 8,373 (5,732 / 2,641) | 99.8% (99.6–99.9%) | 36.3% (34.5–38.2%) | 39.8→19.5% | 85.6% | 89.8% | 55.6% / 38.2% | 47.5% / 37.9% |
| HLA-B\*44:03 | 1,125 (1,107 / 18) | 100.0% (99.7–100.0%) | 16.7% (5.8–39.2%) | 22.2→0.0% | 44.4% | 44.4% | 38.9% / 38.9% | 38.9% / 44.4% |

<sup>†</sup> Canonical recognition across the 0.30→0.95 sweep remained 95.4–100.0% across all five alleles (A\*02:01 98.0→96.3%, A\*01:01 99.2→97.7%, A\*03:01 98.6→95.4%, B\*07:02 99.9→99.7%, B\*44:03 100.0→99.9%). Excluding residual endogenous co-eluted cell-line backgrounds (`p2 = P` on A\*02:01, n = 651 [26.9% of NC]; C1R HLA-C\*04:01 p2 ∈ {F, Y} on B\*07:02, n = 864 [32.7% of NC]), genuine non-canonical recognition was: A\*02:01 (n = 1,770) Deep FFN 78.7%, NMP 4.1b EL 79.9% / BA 58.2%, NMP 4.2f EL 79.3% / BA 60.5%; B\*07:02 (n = 1,777) Deep FFN 51.5%, NMP 4.1b EL 66.7% / BA 56.8%, NMP 4.2f EL 65.1% / BA 56.3% (while NMP 4.2f reduced C1R p2 ∈ {F, Y} false positives from 32.6% to 11.3%).  
<sup>‡</sup> MF = MHCflurry `Class1AffinityPredictor` (`prediction_percentile < 2%`), which is co-trained on mono-allelic MS ligands (unlike NetMHCpan's pure-BA head), overlaps 56.1–100.0% of all 25,601 ligands (33.2–100.0% of NC ligands: A\*02:01 33.2%, A\*01:01 74.5%, A\*03:01 56.2%, B\*07:02 44.9% [including 263/864 p2 ∈ {F, Y} peptides], B\*44:03 100.0%) in MHCflurry 2.2.0's corpus, and uses a ~4-fold more permissive `< 2%` cutpoint than NetMHCpan (NMP, `< 2%` EL_Rank / BA_Rank); thus MF and NMP `< 2%` columns are not directly comparable on identical calibration scales.
