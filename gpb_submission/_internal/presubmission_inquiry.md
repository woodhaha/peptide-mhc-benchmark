# Presubmission Inquiry — GPB

> 投稿前试探编辑对「benchmark-hygiene 角度」是否视为 Wang 2026 的互补。
> 注（2026-12-11）：本草稿中的 tentative 标题已更新，现标题为 "The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization"。

**To**: editor@big.ac.cn（GPB 编辑部；EiC 于军 Jun Yu）
**From**: zhouzhuha@wmu.edu.cn（通讯作者 Zhuha Zhou）
**Subject**: Presubmission inquiry — benchmark-hygiene audit of peptide–MHC-I binding predictors

---

Dear Editor,

We are preparing a manuscript tentatively titled *"The Non-Canonical Frontier of Peptide–MHC-I Binding: A Five-Allele Benchmark-Hygiene Audit"* and would like to confirm its fit with *Genomics, Proteomics & Bioinformatics* before formal submission.

Your journal recently published *"Comprehensive Evaluation and Explainable Interpretation of Peptide-HLA Binding Prediction Tools"* (Wang et al., 2026), a large-scale evaluation of 17 predictors across 44 alleles. Our manuscript is complementary rather than overlapping. Instead of benchmarking many tools at breadth, we run a controlled re-analysis — six classifiers trained under a single protocol — to audit the benchmark itself: we quantify how label provenance (computational versus experimental labels), percentile-cutpoint placement, and temporal leakage between training and evaluation data manufacture false conclusions that horizontal comparisons would otherwise report as genuine findings. The study ships a reusable benchmark-hygiene checklist and an automated checker (`peptide_audit.py`) that any group can run against its own benchmark.

We would be grateful for your view on whether this hygiene-focused, controlled-comparison angle is within GPB's scope and of interest. Full code, trained models, feature matrices, and prediction results are available at github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (DOI: 10.5281/zenodo.23615308).

Thank you for your time.

Sincerely,

**Zhuha Zhou** (corresponding author)
Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Wenzhou, Zhejiang, China
zhouzhuha@wmu.edu.cn · ORCID: 0009-0005-1818-4789
