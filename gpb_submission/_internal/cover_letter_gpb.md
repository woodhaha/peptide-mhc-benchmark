# Cover Letter — Genomics, Proteomics & Bioinformatics (GPB)

**Date**: 2026-12-13

**To**: Editor-in-Chief, *Genomics, Proteomics & Bioinformatics*

**Manuscript type**: Research article

**Title**: The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization

**Authors**: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen, Yiqi Cai, Zhuxian Zhou, Zhuha Zhou

---

Dear Editor,

We are pleased to submit our manuscript, *"The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization"*, for consideration as a Research article in *Genomics, Proteomics & Bioinformatics*.

Accurate prediction of peptide–MHC-I binding underpins epitope discovery for vaccine and cancer-immunotherapy design, yet most predictors are trained on computationally labelled data, so reported benchmark accuracy can reproduce a labeler's decision boundary rather than true binding. We present a controlled benchmark of six classifiers, apply a top-performing one (the Deep FFN) across five common HLA class I alleles, and audit the benchmark itself. Three findings emerge. First, non-canonical binding — peptides that violate canonical anchor rules — is the task's genuinely hard edge: the trained model recovers curated non-canonical epitopes (sensitivity 0.88–1.0, with 4/5 recovery even on the subset absent from the labeler's training corpus) that a zero-parameter anchor rule misses, yet at population scale (67,646 eluted ligands) it still misses 15–66% of them — a deficit the models inherit from the labeler's own non-canonical blind spot, which the current MHCflurry 2.5.37 has only partly closed (59% vs 39% within its 2% cutoff on A\*02:01). Second, a temporal holdout bounds label circularity — on HLA-A\*02:01, sensitivity falls ~10 points on epitopes published after the labeler's training cutoff, consistent with partial rather than complete generalisation. Third, two high-fidelity predictors that rank peptides almost identically (Spearman ρ = 0.96) nevertheless agree on hard labels for only 62% of peptides under a class-balanced prior (96% under the natural prior), a ~4-fold percentile-cutpoint offset that largely vanishes on alignment — and persists in the current NetMHCpan-4.2 (alignment threshold ~12–14%), which we evaluated under an identical protocol and which also leaves the population-scale non-canonical deficit intact. We distil these lessons into a reusable benchmark-hygiene checklist.

We believe this work fits GPB's scope directly: the journal's remit explicitly includes *algorithm, tools, software, database, and benchmarking* contributions in bioinformatics, and recent GPB issues have featured systematic benchmarking studies (e.g., of generative protein models and Bayesian colocalization methods). While a comprehensive cross-allele evaluation of peptide–HLA tools recently appeared in GPB (Wang et al., 2026, *Genomics Proteomics Bioinformatics*), that study benchmarks many tools horizontally against shared labels and excludes training-overlap peptides, but does not quantify how label provenance, cutpoint placement, or temporal leakage distort the reported scores; our study is complementary rather than overlapping — we audit the benchmark itself, quantifying exactly those effects. Our study contributes (i) a peptide-MHC-specific benchmark-hygiene checklist, shipped with an automated checker (`peptide_audit.py`) that any group can run against its own benchmark to catch the same failure modes, (ii) the first systematic five-allele quantification of the non-canonical binding frontier, and (iii) a concrete demonstration that benchmark composition — a degenerate random-label null, stale checkpoints, and a pan-model collapse reversed by rebalancing — manufactures false conclusions, a failure mode relevant well beyond immunoinformatics.

All code, trained models, feature matrices, and prediction results are available at github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (DOI: 10.5281/zenodo.23615308). The authors declare no competing interests. This research received no specific grant funding. The study used only publicly available, de-identified data (IEDB and public protein databases); no human subjects, animals, or patient-derived samples were involved.

We confirm that this manuscript is original, is not under consideration elsewhere, and that all authors have approved the submission and agree to authorship.

Thank you for your consideration. We look forward to your response.

Sincerely,

**Zhuha Zhou** (corresponding author)  
Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Wenzhou, Zhejiang, China  
zhouzhuha@wmu.edu.cn · ORCID: 0009-0005-1818-4789

**Zhuxian Zhou** (co-corresponding author)  
Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, China  
zhouzx@zju.edu.cn · ORCID: 0000-0002-7104-9915
