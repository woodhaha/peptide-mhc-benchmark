# Cover Letter — *Interdisciplinary Sciences: Computational Life Sciences*

**Date**: December 31, 2026

**To**: Prof. Dongqing Wei and Prof. Peng Li, Co-Editors-in-Chief, *Interdisciplinary Sciences: Computational Life Sciences*

**Manuscript Type**: Original Research Article

**Title**: Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier

**Authors**: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen, Yiqi Cai, Zhuxian Zhou, Zhuha Zhou

---

Dear Professors Wei and Li,

We are pleased to submit our manuscript, *"Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier"*, for consideration as an Original Research Article in *Interdisciplinary Sciences: Computational Life Sciences*.

Accurate computational prediction of peptide–MHC class I (pMHC-I) binding is central to neoantigen prioritization, vaccine design, and precision immunotherapy, directly aligning with the journal's focus on computational life sciences and artificial intelligence for biomedical discovery. Yet because most pMHC-I models train and validate on computationally labeled or partially overlapping datasets, reported benchmark scores frequently track a labeler's decision boundary or calibration convention rather than genuine experimental binding.

In this study, we conduct a controlled student–teacher benchmark of six machine-learning architectures on HLA-A\*02:01, extend a top-performing deep feedforward network (Deep FFN) across five prevalent HLA class I alleles via leak-free multi-allele weighting, and systematically audit how benchmark design distorts performance conclusions. Our work delivers three quantitative findings alongside a reusable auditing toolkit:

1. **Non-canonical frontier, five-allele decontamination & corpus memorization at population scale**: Under a unified five-allele motif definition across 25,601 verified mono-allelic, unmodified mass-spectrometry-eluted 9-mer ligands (IEDB `Single allele present`), per-allele Deep FFN models recover 97.7–100.0% of canonical ligands but only 16.7–57.8% of raw non-canonical ligands. Auditing all five alleles across NetMHCpan-4.1b/4.2f, MHCflurry 2.2.1/2.5.37, MUNIS, and BigMHC_EL reveals pervasive B\*07:02-overlapping `p2 = P` carryover in both A\*02:01 (26.9% of non-canonical) and A\*01:01 (20.6%) alongside C1R HLA-C\*04:01 `p2 ∈ {F, Y}` background in B\*07:02 (32.7%); excluding those backgrounds still leaves a persistent 21–49% genuine non-canonical gap for Deep FFN (51.5–78.7% recall) and 21–35% for NetMHCpan-4.2f EL (65.1–79.3%) on A\*02:01 and B\*07:02 (plus 48.5% / 68.5% on A\*01:01). Moreover, MHCflurry 2.5.37's apparent jump on A\*02:01 (61.9% to 87.2%) tracks 90.0–96.7% `release 2.3.0` training-corpus overlap, directly illustrating corpus-expansion memorization.
2. **Zero-exact-overlap & homology-stratified temporal holdout**: Using exact earliest IEDB publication years across 6.47 million records and enforcing 0% exact overlap with MHCflurry 2.2.0's June 2020 corpus, unstratified A\*02:01 sensitivity declines by −10.5 pp (raw p = 0.032, Holm p = 0.129), expanding to −14.9 pp after filtering 13.2% Hamming ≤ 2 near-homologs, while motif-stratified Cochran–Mantel–Haenszel tests (0/5 significant), opposing MS-only (−19.3 pp) versus binding-only (+21.6 pp) trends (Breslow–Day p = 0.00035, Woolf p = 0.0005), and same-era pre-2021 controls prove that naive temporal splits conflate homology leakage with assay and motif drift.
3. **Cutpoint calibration offsets, encoding efficiency & cautionary translational scanning**: On HLA-A\*02:01, two highly concordant binding-affinity predictors (MHCflurry 2.2.1 and NetMHCpan-4.1; Spearman ρ = 0.956) agree on only 62.24% of balanced three-class hard labels (95.6% [95% CI 95.3–96.0%] under the uniform random-9-mer prior, κ = 0.539) and 73.4% binary at the 2% cutpoint owing to a ~4-fold calibration offset (restored to 96.1% upon alignment; persisting across standalone NetMHCpan-4.1b/4.2f where binary agreement rises from 65.3–71.9% to 94.8–97.7%). Under five-fold cross-validation with Nadeau–Bengio overlap-corrected t-tests, compact 180-dimensional BLOSUM62 encoding (93.1 ± 0.6%) matches or outperforms frozen ESM-2 embeddings up to 650M parameters (90.5 ± 0.7%, p_NB = 0.006), while cross-checking cancer hotspot mutation scans shows how uncalibrated permissive cutpoints create false alarms while missing TCR-contact neoantigens such as p53 R175H (`HMTEVVRHC`).

We distill these findings into a four-item peptide–MHC benchmark-hygiene checklist (Table 3) whose core empirical checks are implemented in a standalone, zero-private-dependency Python CLI (`peptide_audit.py`) together with the pure-NumPy inference package `pmhcbenchmark`.

All source code, trained weights, frozen IEDB snapshots, and evaluation tables are openly available at https://github.com/woodhaha/peptide-mhc-benchmark and permanently archived at Zenodo (concept DOI: https://doi.org/10.5281/zenodo.23615308; latest version DOI: https://doi.org/10.5281/zenodo.25272537). We elect the **traditional subscription publishing route** (non-open-access). The manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have read and approved the final manuscript and declare no competing interests. This work received no specific external funding and used exclusively publicly available, de-identified data.

Thank you for your time and consideration. We look forward to your editorial evaluation.

Sincerely,

**Zhuha Zhou** (Corresponding Author)  
Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Wenzhou 325000, Zhejiang, China  
Email: zhouzhuha@wmu.edu.cn | Tel: +86-13968864476 | ORCID: 0009-0005-1818-4789

**Zhuxian Zhou** (Co-Corresponding Author)  
Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, Zhejiang, China  
Email: zhouzx@zju.edu.cn | ORCID: 0000-0002-7104-9915
