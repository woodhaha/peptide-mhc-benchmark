# Online Resource 2: Supplementary Tables (Table S1–Table S7)

**Journal**: *Interdisciplinary Sciences: Computational Life Sciences*

**Manuscript**: *Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier*

---

**Table S1.** Classifier performance, per-class F1 scores, and weak-binder (WB) precision on the MHCflurry 2.2.1–labeled HLA-A\*02:01 test set (five-seed mean ± SD across seeds 0, 1, 42, 123, 2024; `ddof=1`; n = 519).

| Model | Parameters | Accuracy (%) | 5-Seed Bootstrap 95% CI (%)<sup>‡</sup> | NB F1 | WB F1 | SB F1 | WB prec. |
|------------------------------------|:----------:|:------------:|:--------------------:|:-----------:|:-----------:|:-----------:|:--------:|
| Deep FFN | 152,823 | **92.5 ± 1.0** | 90.7–94.2 | 0.972 ± 0.004 | 0.893 ± 0.013 | 0.917 ± 0.013 | 0.892 |
| LSTM (PyTorch) | 23,939 | 91.0 ± 0.8 | 88.9–93.0 | 0.961 ± 0.005 | 0.873 ± 0.011 | 0.902 ± 0.008 | 0.858 |
| CNN | 1,053,863 | 90.8 ± 0.6 | 88.8–92.8 | 0.962 ± 0.004 | 0.870 ± 0.007 | 0.899 ± 0.013 | 0.861 |
| FFN (Nielsen) | 49,143 | 89.8 ± 1.1 | 87.6–92.0 | 0.963 ± 0.006 | 0.858 ± 0.016 | 0.881 ± 0.016 | 0.834 |
| ResNet (2-block) | 53,059 | 87.6 ± 1.3 | 85.4–89.7 | 0.953 ± 0.005 | 0.831 ± 0.015 | 0.855 ± 0.022 | 0.794 |
| Random Forest | — | 78.7 ± 0.8 | 75.4–81.9 | 0.923 ± 0.005 | 0.693 ± 0.015 | 0.766 ± 0.012 | 0.696 |
| MHCflurry 2.2.1 (labeler)<sup>†</sup> | — | 100.0 | — | — | — | — | — |
| NetMHCpan-4.1 (DTU web)<sup>†</sup> | — | 62.24 | — | — | — | — | — |
| NetMHCpan-4.1b (standalone BA / EL)<sup>†</sup> | — | 55.11 / 54.91 | — | — | — | — | — |

<sup>†</sup> Accuracy measures agreement with MHCflurry 2.2.1 test labels (158 NB, 181 WB, 180 SB). MHCflurry scores 100% as the labeler ceiling; NetMHCpan-4.1 web and standalone 4.1b disagreement quantifies cutpoint calibration and calibration-provenance sensitivity (§2.6). Weak-binder (WB) F1 is consistently the lowest class across all six architectures.  
<sup>‡</sup> Peptide-level bootstrap (5,000 resamples) over five-seed-averaged per-peptide correctness (narrower than single-run binomial sampling CI by ~0.8–1.4 pp). On seed 42, exact McNemar tests across all 15 pairwise comparisons (Holm-adjusted) showed no statistically significant separation among the top four neural architectures (Deep FFN vs FFN raw p = 0.0078, all-15-pair p_holm ≥ 0.055; top-4 six-pair p_holm = 0.047).

\newpage

**Table S2.** Deep FFN performance across label-source controls (five-seed mean ± SD, `ddof=1`).

| Label source | Accuracy (%) | Notes |
|--------------|:------------:|-------|
| MHCflurry 2.2.1 labels | 92.5 ± 1.0 | 5,190 peptides (4,671 train / 519 test), 5 seeds |
| Heuristic HLA-A\*02:01 PSSM | 82.6 ± 2.8 | Deterministic heuristic motif matrix (`blosum_utils.py`), separate 15,000-peptide pool (1,152 balanced / 115 test), 5 seeds (CNN 84.7 ± 1.6%, RF 84.2 ± 1.1%) |
| Random (i.i.d. uniform) | 34.5 ± 1.7 | Chance-level null (expected 33.3%), 5 seeds |

---

**Table S3.** Five-fold stratified cross-validation accuracy across peptide-encoding strategies (n = 5,190; sample SD `ddof=1`) with Nadeau–Bengio (2003) overlap-corrected resampled t-tests.

| Encoding strategy | Dim | 5-fold CV accuracy (%) | Macro F1 | Naive paired t-test p | Nadeau–Bengio p_NB (Holm)<sup>†</sup> |
|-------------------|:---:|:----------------------:|:--------:|:---------------------:|:------------------------------------:|
| BLOSUM62 (row-normalized) | 180 | **93.1 ± 0.6** | 0.932 | — | — |
| ESM-2 t12 per-position | 4,320 | 91.0 ± 0.6 | 0.911 | 0.0016 | 0.0070 (0.0180) |
| ESM-2 t12 per-position + L2 (1e-3) | 4,320 | 90.8 ± 1.4 | 0.908 | 0.0238 | 0.0771 (0.0771) |
| ESM-2 t33 (650M) per-position | 11,520 | 90.5 ± 0.7 | 0.906 | 0.0013 | 0.0060 (0.0180) |
| ESM-2 t6 per-position | 2,880 | 81.6 ± 0.7 | 0.817 | < 0.0001 | < 0.0001 (0.0001) |
| ESM-2 t6 mean-pooled | 320 | 62.5 ± 0.8 | 0.623 | < 0.0001 | < 0.0001 (< 0.0001) |

<sup>†</sup> Nadeau–Bengio (2003) corrected resampled t-test (`Var_corr = (1/5 + 1/4)·s_d² = 0.45·s_d²`, df = 4, Holm-adjusted across the five comparisons vs BLOSUM62). BLOSUM62 used the four-hidden-layer Deep FFN (`180→360→180→90→45→3`, 152,823 params) whereas frozen ESM-2 embeddings used a three-hidden-layer MLP (`dim→256→128→64→3`; up to 2.99M params for `t33`); note also that the MHCflurry 2.2.1 teacher natively encodes peptides with BLOSUM62.

\newpage

**Table S4.** Five-allele generalization on curated canonical and unified non-canonical benchmarks at fixed threshold 0.95 (25 positives + 100 negatives per allele).

| Allele | Canonical sens. (95% CI) | Canonical spec. (95% CI) | Non-canon. per-allele sens. (95% CI) | Non-canon. per-allele spec. (UniProt)<sup>‡</sup> | Downsampled multi-allele sens. (1-seed) | Weighted multi-allele 5-seed sens. (mean ± SD) |
|--------------|:-------------------:|:-------------------:|:------------------------:|:----------------:|:----------------:|:-------------------------:|
| HLA-A\*02:01 | 1.00 (0.87–1.00) | 0.96 (0.90–0.98) | 1.00 (0.87–1.00) | 0.98 (0.93–0.99) | 1.00 | 1.000 ± 0.000 |
| HLA-A\*01:01 | 1.00 (0.87–1.00) | 0.98 (0.93–0.99) | 0.72 (0.52–0.86) | 0.97 (0.92–0.99) | 0.84 | 0.760 ± 0.069 |
| HLA-A\*03:01 | 1.00 (0.87–1.00) | 0.96 (0.90–0.98) | 0.96 (0.80–0.99) | 0.98 (0.93–0.99) | 0.64 | 0.912 ± 0.034 |
| HLA-B\*07:02 | 1.00 (0.87–1.00) | 0.99 (0.95–1.00) | 0.56 (0.37–0.73) | 0.97 (0.92–0.99) | 0.68 | 0.744 ± 0.046 |
| HLA-B\*44:03 | 1.00 (0.87–1.00) | 0.98 (0.93–0.99) | 0.16 (0.06–0.35) | 0.99 (0.95–1.00) | 0.28 | 0.296 ± 0.046 |

**Note:** All columns evaluated at the single pre-specified threshold `P(SB) + P(WB) ≥ 0.95` (Wilson 95% CIs). Weighted multi-allele uses 5-bit allele one-hot encoding with leak-free inverse-allele-frequency loss weighting applied strictly inside the training fold after stratified splitting (Downsampled multi-allele reflects a single seed). Of the 125 PMID-ranked non-canonical positives, 117 (93.6%; 25/25 on A\*02:01, A\*01:01, A\*03:01, B\*07:02; 17/25 on B\*44:03, 1/8 out-of-corpus recovered) overlap MHCflurry 2.2.0's June 2020 training corpus.  
<sup>‡</sup> Evaluated on 100 random 9-mers sampled from exact UniProtKB/Swiss-Prot human reference proteome (`UP000005640`) amino-acid frequencies (`seed 7`).

\newpage

**Table S5.** External validation on the HLA-A\*02:01 IEDB benchmark (42 verified epitopes vs 20 experimental HLA-A\*02:01 IEDB negatives and 20 synthetic homopolymers).

| Model / Cutpoint | Sensitivity (42 pos; 95% CI) | Specificity (20 IEDB neg; 95% CI) | Real-neg Precision / F1 / ROC AUC<sup>†</sup> | Specificity (20 homopolymers; 95% CI) |
|----------------|:---:|:---:|:---:|:---:|
| Deep FFN (single-allele, ≥0.5) | 97.6% (41/42; 87.7–99.6%) | 85.0% (17/20; 64.0–94.8%) | 93.2% / 0.954 / 0.967 | 75.0% (15/20; 53.1–88.8%) |
| Deep FFN (per-allele A\*02:01, ≥0.5) | 97.6% (41/42; 87.7–99.6%) | 90.0% (18/20; 69.9–97.2%) | 95.3% / 0.965 / 0.987 | 80.0% (16/20; 58.4–91.9%) |
| NetMHCpan-4.1b (BA_Rank < 2%) | 85.7% (36/42; 72.2–93.3%) | 100.0% (20/20; 83.9–100.0%) | 100.0% / 0.923 / — | 90.0% (18/20; 69.9–97.2%) |
| NetMHCpan-4.1b (EL_Rank < 2%) | 90.5% (38/42; 77.9–96.2%) | 100.0% (20/20; 83.9–100.0%) | 100.0% / 0.950 / — | 95.0% (19/20; 76.4–99.1%) |
| NetMHCpan-4.2f (BA_Rank < 2%) | 88.1% (37/42; 75.0–94.8%) | 95.0% (19/20; 76.4–99.1%) | 97.4% / 0.925 / — | 90.0% (18/20; 69.9–97.2%) |
| NetMHCpan-4.2f (EL_Rank < 2%) | 85.7% (36/42; 72.2–93.3%) | 100.0% (20/20; 83.9–100.0%) | 100.0% / 0.923 / — | 100.0% (20/20; 83.9–100.0%) |
| Anchor rule (narrow p2/p9) | 78.6% (33/42; 64.1–88.3%) | 80.0% (16/20; 58.4–91.9%) | 89.2% / 0.835 / — | 90.0% (18/20; 69.9–97.2%) |

<sup>†</sup> Primary Precision, F1, and ROC AUC are computed against the 20 experimentally measured HLA-A\*02:01 IEDB negatives (homopolymer-based single-allele Deep FFN Precision/F1/AUC = 89.1% / 0.932 / 0.974, inflated by 15 hydrophilic/charged homopolymers). Exact McNemar vs Deep FFN on the 42 positives gave p = 0.063 (4.1b BA_Rank) and p = 0.250 (4.1b EL_Rank).

---

**Table S6.** Cautionary cross-check of cancer hotspot mutation events on HLA-A\*02:01 (`|ΔS| ≥ 0.20` plus missed clinical benchmark p53 R175H `HMTEVVRHC`).

| Mutation | WT → Mutant 9-mer | Single-allele shift (ΔS)<sup>†</sup> | Per-allele A\*02:01 `P_bind` (WT → Mut) | Teacher MHCflurry 2.2.1 Mut (nM / %Rank) | Concordance verdict |
|----------|-------------------|--------------------------------------|:---------------------------------------:|:----------------------------------------:|---------------------|
| KRAS G12V | `LVVVGAGGV → LVVVGAVGV` | WB → SB (+0.30) | 0.448 → 0.998 | 235.7 nM (0.97%, WB) | Replicated binder gain |
| KRAS G12C | `LVVVGAGGV → LVVVGACGV` | WB → SB (+0.23) | 0.448 → 0.989 | 263.8 nM (1.02%, WB) | Replicated binder gain |
| KRAS G12D | `LVVVGAGGV → LVVVGADGV` | WB → SB (+0.23) | 0.448 → 0.954 | 727.0 nM (1.55%, WB) | Replicated binder gain |
| KRAS G12V | `YKLVVVGAG → YKLVVVGAV` | NB → WB (+0.50) | 0.000 → 0.018 | 10,039.3 nM (5.45%, NB) | Calibration false positive (p2=K) |
| p53 R248W | `MNRRPILTI → MNWRPILTI` | NB → WB (+0.43) | 0.001 → 0.003 | 2,279.5 nM (2.42%, NB) | Calibration false positive (p2=N) |
| p53 R249S | `NRRPILTII → NRSPILTII` | NB → WB (+0.30) | 0.000 → 0.004 | 15,565.0 nM (8.31%, NB) | Calibration false positive (p2=R) |
| KRAS G13D | `GVGKSALTI → DVGKSALTI` | WB → NB (−0.35) | 0.013 → 0.000 | WT 3,267.0 nM (2.85%, NB) | Calibration artifact (WT is NB) |
| *p53 R175H*<sup>‡</sup> | *`HMTEVVRRC → HMTEVVRHC`* | *WB → WB (+0.07)* | *0.012 → 0.055* | *1,386.3 nM (1.98%, WB)* | *Clinically validated neoantigen missed by \|ΔS\| ≥ 0.20* |

<sup>†</sup> `S = P(SB) + 0.5·P(WB)` is the single-allele ordinal binding score (trained on permissive MHCflurry 2.2.1 `%Rank < 2%`, ~1,411 nM on A\*02:01). All 144 evaluated 9-mer registers (including `KRAS A146T`, `NB → NB`, `ΔS = −0.23`) are provided in Online Resource 3 (`mutation_scan_results.csv`).  
<sup>‡</sup> Clinically validated HLA-A\*02:01 shared neoantigen (Hsiue et al., *Science* 2021; Malekzadeh et al., *Clin Cancer Res* 2020), driven by P8 T-cell receptor contact remodeling rather than large anchor-affinity gains.

\newpage

**Table S7.** Population-scale recognition of 25,601 verified mono-allelic, unmodified MS-eluted 9-mers (`Single allele present`, IEDB bulk archive) across predictors and decision thresholds under the unified five-allele motif definition.

| Allele | Total n (Canon / NC) | Deep FFN Canon @0.5 (95% CI) | Deep FFN NC @0.5 (95% CI) | Deep FFN NC 0.30→0.95<sup>†</sup> | MF 2.2.1 NC (<2%)<sup>‡</sup> | MF 2.5.37 NC (<2%)<sup>‡</sup> | NMP 4.1b NC (EL / BA) | NMP 4.2f NC (EL / BA) | BigMHC_EL NC (≥0.5 / @C95)<sup>§</sup> | MUNIS NC (≥0.5 / @C95)<sup>§</sup> |
|--------|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| HLA-A\*02:01 | 10,494 (8,073 / 2,421) | 97.7% (97.4–98.0%) | 57.8% (55.9–59.8%) | 58.7→54.2% | 61.9% | 87.2% | 58.5% / 42.6% | 58.0% / 44.2% | 34.2% / 54.9% | 90.9% / 67.7% |
| HLA-A\*01:01 | 2,358 (1,639 / 719) | 99.1% (98.6–99.5%) | 38.5% (35.0–42.1%) | 41.5→26.0% | 62.9% | 66.9% | 55.2% / 43.7% | 55.2% / 47.2% | 48.8% / 31.2% | 64.0% / 37.6% |
| HLA-A\*03:01 | 3,251 (2,927 / 324) | 98.2% (97.6–98.6%) | 29.9% (25.2–35.1%) | 30.9→22.5% | 57.4% | 56.5% | 38.6% / 29.3% | 37.7% / 32.1% | 44.1% / 50.9% | 67.6% / 47.2% |
| HLA-B\*07:02 | 8,373 (5,732 / 2,641) | 99.8% (99.6–99.9%) | 36.3% (34.5–38.2%) | 39.8→19.5% | 85.6% | 89.8% | 55.6% / 38.2% | 47.5% / 37.9% | 42.6% / 40.6% | 88.7% / 60.6% |
| HLA-B\*44:03 | 1,125 (1,107 / 18) | 100.0% (99.7–100.0%) | 16.7% (5.8–39.2%) | 22.2→0.0% | 44.4% | 44.4% | 38.9% / 38.9% | 38.9% / 44.4% | 50.0% / 16.7% | 66.7% / 5.6% |

<sup>†</sup> Canonical recognition across the 0.30→0.95 sweep remained 95.4–100.0% across all five alleles (A\*02:01 98.0→96.3%, A\*01:01 99.2→97.7%, A\*03:01 98.6→95.4%, B\*07:02 99.9→99.7%, B\*44:03 100.0→99.9%). Full five-allele endogenous/cross-allele decontamination: `p2 = P` accounted for 651/2,421 (26.9% of NC; 83.9% exact sequence overlap with B\*07:02) in A\*02:01, 148/719 (20.6% of NC; 93.2% overlap with B\*07:02; Deep FFN 0.0%) in A\*01:01, and 22/324 (6.8%) in A\*03:01; C1R HLA-C\*04:01 `p2 ∈ {F, Y}` accounted for 864/2,641 (32.7% of NC) in B\*07:02 (0% in B\*44:03). After excluding those signatures, genuine non-canonical recognition was: A\*02:01 (n = 1,770) Deep FFN 78.7%, NMP 4.2f EL 79.3% / BA 60.5%; A\*01:01 (n = 571) Deep FFN 48.5%, NMP 4.2f EL 68.5% / BA 59.2%; A\*03:01 (n = 302) Deep FFN 32.1%, NMP 4.2f EL 40.4% / BA 34.4%; B\*07:02 (n = 1,777) Deep FFN 51.5%, NMP 4.2f EL 65.1% / BA 56.3% (NMP 4.2f cut C1R `p2 ∈ {F, Y}` false positives from 32.6% to 11.3%).  
<sup>‡</sup> MF 2.2.1 (`Class1AffinityPredictor`, loading `models_class1_pan` release 2.2.0, trained 2020-06-10) overlaps 56.1–100.0% of all 25,601 ligands (33.2–100.0% of NC: A\*02:01 33.2%, A\*01:01 74.5%, A\*03:01 56.2%, B\*07:02 44.9%, B\*44:03 100.0%) and operates at a ~4-fold more permissive `< 2%` cutpoint than NetMHCpan (NMP). MF 2.5.37 loads `models_class1_pan` release 2.3.0 (trained 2026-09-28 on 767,884 allele–peptide pairs), whose exact corpus overlap jumps to **75.6–98.4% overall** and **49.4–96.7% of NC ligands** (A\*02:01 90.0%, A\*01:01 74.3%, A\*03:01 49.4%, B\*07:02 96.7%, B\*44:03 72.2%), explaining its +25.3 pp jump on A\*02:01 as corpus-expansion memorization.  
<sup>§</sup> BigMHC_EL (seven-model ensemble) and MUNIS (five-model no-flanks ensemble) are shown at their default sigmoid ≥ 0.5 threshold and at per-allele canonical-95 alignment (`@C95`: BigMHC_EL 0.18–0.78; MUNIS 0.80–0.96). MUNIS's high raw ≥ 0.5 non-canonical recall reflects memorized endogenous background (90.5% of A\*02:01 `p2 = P` and 94.0% of B\*07:02 C1R `p2 ∈ {F, Y}` called positive); after excluding those backgrounds, MUNIS `@C95` genuine non-canonical recall was 74.1% (A\*02:01) and 52.3% (B\*07:02); BigMHC_EL's low A\*02:01 canonical ≥ 0.5 rate (79.2%) reflects an uncalibrated probability scale rather than weaker binding.
