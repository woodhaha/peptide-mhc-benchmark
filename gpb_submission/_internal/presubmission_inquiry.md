# Presubmission Inquiry — GPB

> 投稿前试探编辑对「benchmark-hygiene 角度」是否视为 Wang 2026 的互补。
> 已于 2026-12-14 同步最新数据与 `peptide_audit.py` 独立 CLI 描述。

**To**: editor@big.ac.cn（GPB 编辑部；EiC 于军 Jun Yu）
**From**: zhouzhuha@wmu.edu.cn（通讯作者 Zhuha Zhou）
**Subject**: Presubmission inquiry — benchmark-hygiene audit of peptide–MHC-I binding predictors

---

Dear Editor,

We are preparing a manuscript titled *"The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization"* and would like to confirm its fit with *Genomics, Proteomics & Bioinformatics* before formal submission.

Your journal recently published *"Comprehensive Evaluation and Explainable Interpretation of Peptide-HLA Binding Prediction Tools"* (Wang et al., 2026), a large-scale horizontal evaluation of 17 predictors across 44 alleles. Our manuscript is complementary rather than overlapping. Instead of ranking many tools at breadth, we conduct a controlled student–teacher distillation and benchmark-hygiene audit across six classifiers and five HLA class I alleles: we quantify how computational label provenance, HLA-A\*02:01 percentile-cutpoint calibration, motif symmetry on 25,601 verified mono-allelic mass-spectrometry ligands, and zero-overlap temporal holdouts shape reported benchmark metrics. The study provides a structured benchmark-hygiene checklist (Box 1) implemented in a standalone Python CLI (`peptide_audit.py`) for random-label null testing, snapshot hashing, cutpoint alignment, and natural-prior reweighting.

We would be grateful for your view on whether this benchmark-hygiene audit angle fits GPB's scope. Full code, trained models, and frozen datasets are available at https://github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (DOI: 10.5281/zenodo.23615308).

Thank you for your time.

Sincerely,

**Zhuha Zhou** (corresponding author)  
Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Wenzhou 325000, Zhejiang, China  
zhouzhuha@wmu.edu.cn · ORCID: 0009-0005-1818-4789
