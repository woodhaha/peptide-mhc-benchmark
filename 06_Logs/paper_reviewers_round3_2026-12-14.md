# Round 3 Pre-Submission Four-Reviewer Audit — GPB

**Date**: 2026-12-14 / 2026-12-15  
**Target**: *Genomics, Proteomics & Bioinformatics* (GPB) Research Article

## Scoreboard (Round 3)

| Reviewer | Role | Round 1 | Round 2 | Round 3 | Verdict |
|---|---|---:|---:|---:|---|
| **R1** | Biostatistics & Design | 12M / 8m | — (429) | **1M / 4m** | Minor Revision |
| **R2** | Immunoinformatics Domain | 7M / 5m | — (429) | **2M / 4m** | Major Revision (targeted) |
| **R3** | Software & Data Auditor | 10M / 7m | 3M / 6m | **0M / 0m** | **Accept** |
| **R4** | Senior Editor & GPB Compliance | 11M / 10m | 2M / 6m | **0M / 0m** | **Accept** |

## Resolution of All 3 Remaining Major Issues & 8 Minor Issues

1. **R1 Major-1 / R2 Minor-1 (Table S2 p-ranges vs CSV)**: Synced all 5 rows of Table S2 in `gpb_submission/supplementary_tables.md` directly to `02_Data/cleaned/tcga_immune_test_results.csv` (`0.447–0.985`, `0.393–0.923`, `0.166–0.961`, `0.123–0.964`, `0.077–0.620`).
2. **R2 Major-1 (Figure S2A unified motif)**: Re-stratified all 6,224 shared 4-predictor IEDB positives in `scripts/recompute_s2a_matched.py` strictly under `is_canonical_unified` (`4,027` canonical / `2,197` non-canonical; Deep FFN `0.268`, MHCflurry 2.2.1 `0.384`, BigMHC `0.530`, MUNIS `0.585`). Regenerated `s2a_matched_alignment.json`, `FigureS2_gaps_offsets.pdf/.eps`, and synced §2.6, §4.6, Table 1, Figure S2 legend, and `README.md`.
3. **R2 Major-2 (C1R HLA-C\*04:01 contamination & MHCflurry MS co-training/overlap)**: Ran `scripts/audit_r1_r2_round3.py` → `02_Data/cleaned/ms_monoallelic_contaminant_audit.json`. Documented endogenous `p2 = P` (A\*02:01: 651/2,421 = 26.9% NC; excl. Deep FFN 78.7%, NMP 4.2f EL 79.3%) and C1R HLA-C\*04:01 `p2 ∈ {F,Y}` (B\*07:02: 864/2,641 = 32.7% NC; excl. Deep FFN 51.5%, NMP 4.2f EL 65.1%; NMP 4.2f rejected `p2 ∈ {F,Y}` noise from 32.6% → 11.3%), plus MHCflurry 2.2.0 MS co-training, 56.1–100.0% corpus overlap (33.2–100.0% NC, incl. 263/864 B\*07:02 `p2 ∈ {F,Y}`), and ~4-fold looser `<2%` cutpoint in §2.8, §3, Conclusion, Cover Letter, and Table S3.
4. **All 8 Minor + 3 Housekeeping Fixes**:
   - Table 2 column 3 renamed to `Peptide-level bootstrap 95% CI (%)` with paired-difference CIs disclosed in §2.1.
   - Explicit asymmetric Wilson 95% CIs reported in §2.8 (`B*44:03 16.7% [5.8–39.2%]`).
   - `"54 PMIDs"` updated to `"54 allele–PMID sets (4–22 PMIDs/allele)"` in §2.8, §4.5, and Table 1.
   - 519-peptide empirical alignment tie clarified (`≤ 9.6% / < 9.7%`); `ρ = 0.891 vs DTU web` clarified; Table 4 & Table 6 unadjusted p-value footnotes added; pan 5-seed test accuracy (`95.0 ± 0.2%`, n = 6,029) persisted to `06_Logs/pan_adjudication_clean.json`.
   - Temporal holdout canonical-motif share shifts documented in §2.5 & Table 6 footnote.
   - Table S3 headers tightened for clean PDF layout; `supplementary_data.zip` README typo fixed & `ms_monoallelic_contaminant_audit.json` included.

Proceeding to targeted **Round 4 final confirmation** by R1 & R2 to verify **0 Major across all 4 reviewers**.


## Round 4 Final Confirmation (2026-12-15)

| Reviewer | Role | Major | Minor | Verdict |
|---|---|---:|---:|---|
| **R1** | Biostatistics & Design | **0** | **0** | **Accept** |
| **R2** | Immunoinformatics Domain | **0** | **0** | **Accept** |
| **R3** | Software & Data Auditor | **0** | **0** | **Accept** |
| **R4** | Senior Editor & GPB Compliance | **0** | **0** | **Accept** |

**UNANIMOUS 4/4 ACCEPT — 0 Major, 0 Minor.** Submission package ready for GPB Editorial Manager upload.
