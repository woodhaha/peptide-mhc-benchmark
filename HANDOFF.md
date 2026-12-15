# HANDOFF — Peptide–MHC-I Benchmark (GPB Submission)

**Updated**: 2026-12-15 22:35 CST  
**Project root**: `F:\Researching\Peptide epitope`  
**Title**: *Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier*  
**Running head**: `Benchmark hygiene in peptide-MHC-I prediction` (45 chars)  
**Target journal**: *Genomics, Proteomics & Bioinformatics* (GPB), Research Article  
**Current status**: **Phase 16 finalized & locally committed** — 6 balanced multi-panel main figures (`Figure 1–6`), 3 zero-redundancy main tables (`Tables 1–3`, 0 inline Boxes), 4 supplementary figures (`Figure S1–S4`, 5-page PDF), 8 landscape supplementary tables (`Tables S1–S8`), 350 dpi LZW `graphical_abstract.tiff` with updated title, and 56-file `supplementary_data.zip` — all passing `audit_gpb_figures.py` (10/10 0 FAIL / 0 warn) and `peptide_audit.py` (AUDIT PASSED). Ready for GitHub push, Zenodo release, and GPB Editorial Manager upload.

---

## 1. Key Decisions & Verified State

- **Git baseline**: All Phase 15 & Phase 16 finalized submission deliverables are committed locally on `master` (not pushed to remote; obsolete pre-redesign figure backups remain untouched in untracked `04_Manuscript/figures_archive_*`).
- **Manuscript metrics**: Abstract **186 words** (≤200, 0 citations, 0 undefined abbreviations, no PLOS Author summary); main body §1–4 **5,895 words** (0 inline Boxes; comfortably under 6,000 limit); **44/44** AMA-11th references (first-cite `1..44`, `[31–33]` & `[38–41]` ranges, Lundegaard 2010, 38/44 DOIs); **Tables 1–3** at end of manuscript (`Table 1` 14-row data overview on 1 clean page, `Table 2` zero-contamination temporal holdout, `Table 3` benchmark-hygiene checklist); **Tables S1–S8** in landscape Supplementary Tables (incl. 8-column 5-allele generalization as `Table S4`).
- **Figures & QA**: All 10 GPB EPS figures (`Figure 1–6`, `Figure S1–S4`) + 10 matching local-preview PDFs in `gpb_submission/figures/` pass `C:\anaconda3\envs\smvt-md\python.exe scripts/audit_gpb_figures.py --column 146.6` with **10/10 | 0 FAIL | 0 warn** (`min_pt ≥ 6.02 pt`; Fig 3 `6.56 pt`, Fig 4 `6.94 pt`, Fig 5 `6.32 pt`, S2 `7.09 pt`, S3 `6.67 pt`, S4 `7.35 pt`); `graphical_abstract.tiff` verified 350 dpi LZW.
- **Sequence-level motif & target-design rules (`Figure 5`, `Figure S4`, `04_Manuscript/reports/sequence_motif_rules_report.md`)**:
  - **Figure 5** (promoted to main text; HLA-A\*02:01, 6,524 experimental affinities: `TP=3,084`, `FN=354`, `TN=2,737`, `FP=349`): Exp Pos / Pred Pos / Exp Neg (zoomed `0–0.85 bits`) SeqLogos with serif `I` & top-3 frequency callouts, 20×9 `log2(OR)` + DMS driver heatmap, `(P2, P9)` experimental positivity matrix (`(M,A)` 91.7%, `(L,A)` 88.5%, `(Q,V)` 79.1%), and 7-case LOPO attribution (`GILGFVFTL`, `SLLMWITQC`, `TLGIVCPIC`, `TCDGNTFTY`, FP trap `MLREQLDQV`, `KRAS G12V` `LVVVGAVGV` [S=1.00] vs WT `LVVVGAGGV` [S=0.45, `P7=G` −0.42]).
  - **Figure S4** (5-allele × 3-stratum SeqLogo atlas across 25,601 verified mono-allelic MS ligands): Canonical MS Pos vs Model-Recovered Non-Canon vs Model-Missed Non-Canon (exposes compensatory `P2=Q`/`P9=A`/`P3=R` motifs vs endogenous `P2=P` and C1R `HLA-C*04:01` `P2∈{F,Y}` backgrounds).
- **Core verified numbers (all symmetric NCBI BLOSUM62, zero-leakage)**:
  - **Table 2 (5-seed, n=519)**: Deep FFN 92.5±1.0%, LSTM 91.0±0.8%, CNN 90.8±0.6%, FFN (Nielsen) 89.8±1.1%, ResNet (53,059 params) 87.6±1.3%, RF 78.7±0.8%.
  - **Table 4 (unified 5-fold CV)**: BLOSUM62 93.1±0.6% vs ESM-2 t12 91.0±0.6% (`p=0.002`), t12+L2 90.8±1.4% (`p=0.024`), t33 650M 90.5±0.7% (`p=0.001`), t6 81.6±0.7%, t6 mean pool 62.5±0.8%.
  - **Table 5 (5 alleles, fixed 0.95)**: Canonical all 1.00 (spec 0.96–0.99); NC per-allele / 5-seed weighted pan (test acc 95.0±0.2%): A\*02:01 1.00/1.000, A\*01:01 0.72/0.760, A\*03:01 0.96/0.912, B\*07:02 0.56/0.744, B\*44:03 0.16/0.296.
  - **Table 6 (zero-contamination temporal holdout @0.95, 0/812 post-2022 overlap)**: A\*02:01 0.730→0.625 (`p=0.032`, drops in both canonical & NC strata); A\*01:01 0.605→0.503 (`p=0.043`); A\*03:01 0.815→0.790 (`p=0.616`); B\*07:02 0.720→0.815 (`p=0.033`); B\*44:03 0.955→0.316 (`n=19`, `p<0.001`).
  - **Table 7 (42 IEDB epitopes, unified `P(SB)+P(WB) ≥ 0.5`)**: Deep FFN 97.6% (41/42), AUC **0.974**, homopolymer spec 75.0%, IEDB neg spec 90.0%; NetMHCpan-4.1b BA 85.7% (`p=0.063`) / EL 90.5% (`p=0.250`).
  - **6,524 affinities**: Single-allele Deep FFN AUC **0.942**, per-allele A\*02:01 **0.945**, verified MHCflurry 2.2.1 **0.950**.
  - **Fig S2A (unified motif shared intersection, n=4,027 canon / 2,197 NC)**: Deep FFN 0.268, MHCflurry 2.2.1 0.384, BigMHC 0.530, MUNIS 0.585.
  - **Mono-allelic MS (25,601 unmodified 9-mers, 54 allele–PMID sets)**: Canon 97.7–100.0% vs raw NC Deep FFN 16.7–57.8% (excl. A\*02:01 `p2=P` [651] → 78.7%; excl. B\*07:02 C1R `HLA-C*04:01` `p2∈{F,Y}` [864] → 51.5%; NMP-4.2f rejects `p2∈{F,Y}` noise 32.6%→11.3%).
  - **Table 8 / TCGA**: 7 binder-altering hotspot events (excl. NB→NB KRAS A146T); exploratory TCGA kept with full caveats (38 finite tests, `n_mut ≥ 5`, log2 consistent, all BH `p=0.985`, no HLA-A\*02:01 genotyping).

---

## 2. Exact Deliverable Paths

- **Upload to GPB Editorial Manager** (`https://www.editorialmanager.com/gpb/`):
  - Main manuscript: `gpb_submission/manuscript_gpb.docx` & `gpb_submission/manuscript_gpb.pdf`
  - Cover letter: `gpb_submission/cover_letter_gpb.docx` & `gpb_submission/cover_letter_gpb.pdf`
  - Figures (10 EPS for upload + 10 preview PDFs): `gpb_submission/figures/Figure{1..6,S1..S4}_*.eps`
  - Graphical abstract: `gpb_submission/graphical_abstract.tiff`
  - Supplementary files: `gpb_submission/supplementary_figures.pdf` (5 pages: cover + S1–S4), `gpb_submission/supplementary_tables.docx` & `.pdf` (Tables S1–S8, landscape), `gpb_submission/supplementary_data.zip` (56 files, SHA-256 1:1 verified)
  - Sequence-rules report: `04_Manuscript/reports/sequence_motif_rules_report.md` & `02_Data/cleaned/sequence_motif_rules_summary.json`
- **Authoritative sources & tools**:
  - `06_Bioinformatics_Submission/manuscript_bioinformatics_v2.md` → `manuscript_plos_numbered.md`
  - `peptide_audit.py` + `audit_config.json` (standalone zero-private-path CLI)
  - `pmhcbenchmark/` + `pmhcbenchmark/data/pmhc_models.npz` (pure-NumPy CLI, zero Keras dependency)
  - Audit trails: `06_Logs/paper_reviewers_round{1,2,3}_2026-12-14.md`, `research-log.md`

---

## 3. Verification Commands (Next Session)

```powershell
Set-Location 'F:\Researching\Peptide epitope'
python peptide_audit.py check --config audit_config.json
python -m pmhcbenchmark GILGFVFTL,YKLVVVGAV --allele 'HLA-A*02:01'
C:\anaconda3\envs\smvt-md\python.exe scripts/audit_gpb_figures.py --column 146.6
```

---

## 4. Next Steps (Awaiting User Instruction)

1. **Optional**: Confirm whether to keep the fixed, caveated exploratory TCGA section (§2.7 / §4.7 / Fig S3B / Table S2) or delete it before submission.
2. **Git commit & push**: Stage and commit Phase 15 changes (excluding any temp files), sync clean public repo, and push to `github.com/woodhaha/peptide-mhc-benchmark`.
3. **Zenodo release**: Deposit updated submission snapshot under DOI `10.5281/zenodo.23615308` (incl. `pmhc_models.npz`, clean benchmarks, and `peptide_audit.py`).
4. **Submit to GPB Editorial Manager** using files in `gpb_submission/`.
