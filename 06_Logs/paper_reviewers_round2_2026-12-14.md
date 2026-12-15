# Round 2 Pre-Submission Four-Reviewer Audit — GPB

**Date**: 2026-12-14  
**Target**: *Genomics, Proteomics & Bioinformatics* (GPB) Research Article

## Scoreboard (Round 2)

| Reviewer | Role | Major | Minor | Verdict | Notes |
|---|---|---:|---:|---|---|
| R1 | Biostatistics & Design | — | — | 429 quota pause | Covered in full Round 3 |
| R2 | Immunoinformatics Domain | — | — | 429 quota pause | Covered in full Round 3 |
| R3 | Software & Data Auditor | **3** | **6** | Minor Revision | Full code, data, package & zip verification |
| R4 | Senior Editor & GPB Compliance | **2** | **6** | Minor Revision | Full DOCX/PDF/figure/ref/table verification |

## Summary of 5 Major Issues Caught & Action Plan

1. **R3 Major-1**: `03_Analysis/blosum_utils.py` L23 had residual asymmetric `BLOSUM62[M, A] = -2` (should be `-1`), causing 15 binary flips on `roc_6524_scores.csv` (AUC 0.9443 vs 0.9445). → Fixed + symmetry assertion added; recomputing 6,524 & CV.
2. **R3 Major-2**: `pmhcbenchmark` CLI (`pmhc-predict`) imported `keras` by default and `pmhcbenchmark/data/pmhc_models.npz` was missing. → Wired default inference to pure-NumPy `numpy_model.py`, placed weights in `pmhcbenchmark/data/pmhc_models.npz`, moved Keras/PyTorch to optional extras in `pyproject.toml`, verified pure-NumPy execution without Keras.
3. **R3 Major-3**: `supplementary_data.zip` scripts contained hardcoded local paths (`F:/...`, `/mnt/f/...`, conda paths) and lacked `blosum_utils.py`. → Replaced with dynamic `Path(__file__)` resolution, sanitized docstrings, packaged `blosum_utils.py` + `pmhcbenchmark/{predictor,numpy_model}.py`.
4. **R4 Major-1**: `manuscript_plos_numbered.md` & `manuscript_gpb.docx` retained 2 unconverted author-year citations (`Wang et al. (2026)` L93, `(Rammensee et al., 1995; ...)` L150) plus uncited `Nielsen et al.` at L39. → Fixed in source & `convert_refs_numbered.py` (with AMA consecutive-range collapsing `[30–32]`, `[37–40]`).
5. **R4 Major-2**: `Figure S4` printed `99.2` on `HLA-A*01:01` due to double-rounding (`1625/1639 = 99.146% -> 99.15% -> 99.2%`) contradicting Table S3 (`99.1%`), plus orphan `A` panel letter on single-panel Figure S4 and four 0.1-pp rounding slips in Table S3/L87 (`37.6% -> 37.7%`). → Fixed `fig_ms_eluted_recognition.py`, `audit_gpb_figures.py`, `supplementary_tables.md`, and manuscript L87.

All 12 Minor items from R3 & R4 (root `LICENSE`, `README.md` commands/stats, `Figure 1D` x-axis ticks without `150`, abbreviation expansions, `9–17 point` EL advantage, verified Crossref DOIs, `SUBMISSION_STEPS.md`, Zenodo phrasing, `random_label_results.json` key, `audit_config.json` `0.956`) resolved in the same pass before launching the complete 4-reviewer Round 3 audit.
