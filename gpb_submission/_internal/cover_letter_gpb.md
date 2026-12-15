# Cover Letter — Genomics, Proteomics & Bioinformatics (GPB)

**Date**: 2026-12-14

**To**: Editor-in-Chief, *Genomics, Proteomics & Bioinformatics*

**Manuscript type**: Research article

**Title**: Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier

**Authors**: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen, Yiqi Cai, Zhuxian Zhou, Zhuha Zhou

---

Dear Editor,

We are pleased to submit our manuscript, *"Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier"*, for consideration as a Research article in *Genomics, Proteomics & Bioinformatics*.

Accurate prediction of peptide–MHC class I binding underpins epitope discovery for vaccine and cancer-immunotherapy design, yet most predictors train on computationally labeled data, allowing reported accuracy to reproduce a labeler's decision boundary rather than experimental binding. We conduct a controlled student–teacher benchmark of six classifiers on HLA-A\*02:01, extend a top-performing deep feedforward network (Deep FFN) across five common HLA class I alleles using leak-free pan-allele weighting, and audit how benchmark design distorts conclusions. Three findings emerge. First, under a single unified, symmetric five-allele motif definition on 25,601 verified mono-allelic, unmodified mass-spectrometry-eluted ligands, models recognize 97.7–100.0% of canonical ligands but only 16.7–57.8% of raw non-canonical ligands (51.5–78.7% after excluding endogenous `p2 = P` and C1R HLA-C\*04:01 p2 ∈ {F, Y} backgrounds on A\*02:01 and B\*07:02) — a deficit combining endogenous cell-line co-elution (better rejected by NetMHCpan-4.2f), teacher MS co-training/corpus overlap and cutpoint asymmetry, student–teacher anchor over-specialization, and persistent genuine non-canonical shortfalls across predictors. Second, a zero-contamination temporal holdout (exact earliest IEDB publication year and 0% overlap with MHCflurry 2.2.0's June 2020 training corpus) reveals sensitivity declines on unseen post-2022 epitopes across four of five alleles (~10 percentage points on assay- and motif-matched HLA-A\*02:01) while exposing how cross-era assay and motif-composition drift confound unstratified temporal splits. Third, on HLA-A\*02:01, two concordant binding-affinity predictors (Spearman ρ = 0.956) agree on only 62.24% of balanced three-class hard labels (95.6% under the natural random-9-mer prior) and 73.4% binary at the 2% cutpoint owing to a ~4-fold percentile-cutpoint offset that is largely eliminated on alignment (96.1%; persisting in NetMHCpan-4.2f at ~12–14% alignment).

We believe this work fits GPB's scope directly, as the journal publishes algorithm, software, and benchmarking contributions in bioinformatics. While a comprehensive horizontal evaluation of 17 peptide–HLA predictors across 44 alleles recently appeared in GPB (Wang et al., 2026), our study is complementary rather than overlapping: rather than ranking many tools across large experimental pools, we perform a controlled distillation and benchmark-hygiene audit isolating how label provenance, cutpoint calibration, motif symmetry, allele-balancing leakage, and temporal contamination distort reported metrics. Our study contributes (i) a structured peptide–MHC benchmark-hygiene checklist (Table 3) implemented in a standalone, zero-private-dependency Python CLI (`peptide_audit.py`) supporting random-label null testing, SHA-256 snapshot manifests, cutpoint-alignment and natural-prior auditing, and manuscript-consistency verification; (ii) a five-allele, verified mono-allelic quantification of the non-canonical binding frontier under unified symmetric motifs; and (iii) a transparent reconciliation of low-N student–teacher architecture parity with experimental-scale benchmarking.

All code, trained models, feature matrices, frozen IEDB snapshots, and prediction results are openly available at https://github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (DOI: 10.5281/zenodo.23615308; updated submission snapshot to be deposited concurrently with manuscript submission). The authors declare no competing interests. This research received no specific grant funding. Only publicly available, de-identified data were used; no human subjects, animals, or patient-derived samples were involved.

We confirm that this manuscript is original, is not under consideration elsewhere, and that all authors have approved the submission and agree to authorship.

Thank you for your consideration. We look forward to your response.

Sincerely,

**Zhuha Zhou** (corresponding author)  
Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Wenzhou 325000, Zhejiang, China  
zhouzhuha@wmu.edu.cn · ORCID: 0009-0005-1818-4789

**Zhuxian Zhou** (co-corresponding author)  
Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, Zhejiang, China  
zhouzx@zju.edu.cn · ORCID: 0000-0002-7104-9915
