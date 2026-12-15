# Supplementary Tables

**Manuscript**: *The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization*

---

**Table S1.** Five-seed per-class F1 scores and weak-binder (WB) precision across all six architectures on the 519-peptide HLA-A\*02:01 test set (mean ± SD across seeds 0, 1, 42, 123, 2024; `ddof=1`).

| Model | Parameters | NB F1 | WB F1 | SB F1 | WB precision |
|-------|:----------:|:-----:|:-----:|:-----:|:------------:|
| Deep FFN | 152,823 | 0.972 ± 0.004 | 0.893 ± 0.013 | 0.917 ± 0.013 | 0.892 |
| LSTM | 23,939 | 0.961 ± 0.005 | 0.873 ± 0.011 | 0.902 ± 0.008 | 0.858 |
| CNN | 1,053,863 | 0.962 ± 0.004 | 0.870 ± 0.007 | 0.899 ± 0.013 | 0.861 |
| FFN (Nielsen) | 49,143 | 0.963 ± 0.006 | 0.858 ± 0.016 | 0.881 ± 0.016 | 0.834 |
| ResNet (2-block) | 53,059 | 0.953 ± 0.005 | 0.831 ± 0.015 | 0.855 ± 0.022 | 0.794 |
| Random Forest | — | 0.923 ± 0.005 | 0.693 ± 0.015 | 0.766 ± 0.012 | 0.696 |

<sup>†</sup> Weak-binder (WB) F1 is consistently the lowest class across all six architectures, matching the exact checkpoints evaluated in Table 2.

---

**Table S2.** Exploratory TCGA bulk-tumor immune-gene expression comparisons across cohorts with `n_mut ≥ 5` (38 finite gene–cohort tests; SKCM p53 R248W with `n_mut = 2` excluded).

| Mutation | TCGA cohort | Expression scale | `n_mut` / `n_wt` | Genes tested | Raw Mann–Whitney p range | BH-adjusted p (38 tests) |
|----------|-------------|------------------|:----------------:|:------------:|:------------------------:|:------------------------:|
| KRAS G12V | PAAD | `log2(RSEM + 1)` | 40 / 139 | 8 | 0.447–0.985 | 0.985 |
| KRAS G12V | LUAD | `log2(RSEM + 1)` | 20 / 497 | 8 | 0.393–0.923 | 0.985 |
| KRAS G12V | COADREAD | Microarray `log2` | 20 / 202 | 7 (no CD8A) | 0.166–0.961 | 0.985 |
| p53 R248W | ESCA | `log2(RSEM + 1)` | 7 / 178 | 8 | 0.123–0.964 | 0.985 |
| p53 R248W | COADREAD | Microarray `log2` | 7 / 215 | 7 (no CD8A) | 0.077–0.620 | 0.985 |

<sup>†</sup> Full 38-row gene-by-cohort table provided in `tcga_immune_test_results.csv` inside `supplementary_data.zip`. Cohorts are not stratified by patient HLA-A\*02:01 genotype.

---

**Table S3.** Population-scale recognition of 25,601 verified mono-allelic, unmodified MS-eluted 9-mers (`Single allele present`, IEDB bulk archive) across predictors and decision thresholds under the unified five-allele motif definition.

| Allele | Total n (Canon / NC) | Deep FFN Canon @0.5 (95% CI) | Deep FFN NC @0.5 (95% CI) | Deep FFN NC 0.30→0.95 | MF 2.2.1 NC (<2%)<sup>‡</sup> | MF 2.5.37 NC (<2%)<sup>‡</sup> | NMP 4.1b NC (EL / BA) | NMP 4.2f NC (EL / BA) |
|--------|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| HLA-A\*02:01 | 10,494 (8,073 / 2,421) | 97.7% (97.4–98.0%) | 57.8% (55.9–59.8%) | 58.7→54.2% | 61.9% | 87.2% | 58.5% / 42.6% | 58.0% / 44.2% |
| HLA-A\*01:01 | 2,358 (1,639 / 719) | 99.1% (98.6–99.5%) | 38.5% (35.0–42.1%) | 41.5→26.0% | 62.9% | 66.9% | 55.2% / 43.7% | 55.2% / 47.1% |
| HLA-A\*03:01 | 3,251 (2,927 / 324) | 98.2% (97.6–98.6%) | 29.9% (25.2–35.1%) | 30.9→22.5% | 57.4% | 56.5% | 38.6% / 29.3% | 37.7% / 32.1% |
| HLA-B\*07:02 | 8,373 (5,732 / 2,641) | 99.8% (99.6–99.9%) | 36.3% (34.5–38.2%) | 39.8→19.5% | 85.6% | 89.8% | 55.6% / 38.2% | 47.5% / 37.9% |
| HLA-B\*44:03 | 1,125 (1,107 / 18) | 100.0% (99.7–100.0%) | 16.7% (5.8–39.2%) | 22.2→0.0% | 44.4% | 44.4% | 38.9% / 38.9% | 38.9% / 44.4% |

<sup>†</sup> Canonical recognition across the 0.30→0.95 sweep remained 95.4–100.0% across all five alleles (A\*02:01 98.0→96.3%, A\*01:01 99.2→97.7%, A\*03:01 98.6→95.4%, B\*07:02 99.9→99.7%, B\*44:03 100.0→99.9%). Excluding residual endogenous co-eluted cell-line backgrounds (`p2 = P` on A\*02:01, n = 651 [26.9% of NC]; C1R HLA-C\*04:01 p2 ∈ {F, Y} on B\*07:02, n = 864 [32.7% of NC]), genuine non-canonical recognition was: A\*02:01 (n = 1,770) Deep FFN 78.7%, NMP 4.1b EL 79.9% / BA 58.2%, NMP 4.2f EL 79.3% / BA 60.5%; B\*07:02 (n = 1,777) Deep FFN 51.5%, NMP 4.1b EL 66.7% / BA 56.8%, NMP 4.2f EL 65.1% / BA 56.3% (while NMP 4.2f reduced C1R p2 ∈ {F, Y} false positives from 32.6% to 11.3%).  
<sup>‡</sup> MF = MHCflurry `Class1AffinityPredictor` (`prediction_percentile < 2%`), which is co-trained on mono-allelic MS ligands (unlike NetMHCpan's pure-BA head), overlaps 56.1–100.0% of all 25,601 ligands (33.2–100.0% of NC ligands: A\*02:01 33.2%, A\*01:01 74.5%, A\*03:01 56.2%, B\*07:02 44.9% [including 263/864 p2 ∈ {F, Y} peptides], B\*44:03 100.0%) in MHCflurry 2.2.0's corpus, and uses a ~4-fold more permissive `< 2%` cutpoint than NetMHCpan (NMP, `< 2%` EL_Rank / BA_Rank); thus MF and NMP `< 2%` columns are not directly comparable on identical calibration scales.
