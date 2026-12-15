# The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization

**Authors**: Xiaopeng Zhuang (庄晓鹏)^1^, Yunshi Huang (黄云石)^2^, Weisheng Chen (陈威盛)^1^, Yiqi Cai (蔡一奇)^1^, Zhuxian Zhou (周珠贤)^3,\*^, Zhuha Zhou (周珠哈)^1,\*^

**Running head**: Non-canonical frontier of peptide-MHC-I binding

**Keywords**: peptide-MHC; binding prediction; benchmark hygiene; immunoinformatics; HLA

**Affiliations**:  
^1^ Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, Wenzhou 325000, Zhejiang, China  
^2^ Department of General Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, Wenzhou 325000, Zhejiang, China  
^3^ Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, Zhejiang, China  
^\*^ Corresponding authors: Zhuxian Zhou (周珠贤), zhouzx@zju.edu.cn, ORCID: 0000-0002-7104-9915; Zhuha Zhou (周珠哈), zhouzhuha@wmu.edu.cn, ORCID: 0009-0005-1818-4789

**ORCIDs**: Xiaopeng Zhuang 0009-0003-4289-0734; Yunshi Huang 0009-0009-8852-1479; Weisheng Chen 0000-0002-5367-9446; Yiqi Cai 0000-0002-4014-6544; Zhuxian Zhou 0000-0002-7104-9915; Zhuha Zhou 0009-0005-1818-4789.

---

## Abstract

Peptide binding to major histocompatibility complex class I molecules underpins epitope discovery, yet most predictors train on computationally labeled data, allowing accuracy to track a labeler's decision boundary rather than experimental binding. We conduct a controlled student–teacher benchmark of six classifiers on human leukocyte antigen A\*02:01, extend a deep feedforward network across five common class I alleles, and audit how benchmark design distorts conclusions. Top neural architectures cluster within three percentage points, while compact physicochemical encoding outperforms protein language model embeddings under unified cross-validation. Under a symmetric five-allele motif definition, models recover 98–100% of canonical mono-allelic mass-spectrometry ligands (25,601 unmodified 9-mers) but only 17–58% of non-canonical ligands, reflecting both labeler blind spots and student–teacher loss. A zero-overlap temporal holdout reveals ~10-percentage-point declines on unseen post-2022 epitopes for assay- and motif-matched A\*02:01, whereas cross-era assay and motif-share drift confound unstratified comparisons. On A\*02:01, two concordant predictors (Spearman ρ = 0.956) agree on only 62% of balanced three-class hard labels (95.6% natural prior) and 73.4% binary at the 2% cutpoint owing to a ~4-fold calibration offset. We distill these findings into a benchmark-hygiene checklist and standalone auditing tool.

---

## 1 Introduction

Major histocompatibility complex class I (MHC-I) molecules present 8–11-mer peptides to CD8+ T cells, and accurate prediction of peptide–MHC-I binding underpins epitope discovery for vaccine design and cancer immunotherapy (Falk et al., 1991; Lundegaard et al., 2010). For human leukocyte antigen (HLA)-A\*02:01 — the most prevalent class I allele globally — binding is anchored primarily at position 2 (p2, hydrophobic: Leu/Met/Ile/Val) and position 9 (p9, C-terminal: Val/Leu) (Falk et al., 1991; Rammensee et al., 1995), while secondary anchor residues at p1, p3, and p7 modulate groove compatibility (Ruppert et al., 1993). Computational predictors have evolved from position-specific scoring matrices (PSSMs) to neural networks and pan-specific tools such as NetMHCpan (Reynisson et al., 2020; Nilsson et al., 2025), MHCflurry (O'Donnell et al., 2020), BigMHC (Albert et al., 2023), and MUNIS (Wohlwend et al., 2025), increasingly incorporating protein language model (PLM) embeddings (Rives et al., 2021).

Three methodological gaps remain. First, **non-canonical binding** — peptides that bind despite violating canonical anchor motifs via secondary-anchor energetic compensation, pocket plasticity, or water-mediated hydrogen-bond networks — remains unevenly defined and unquantified across alleles. Second, **training-label provenance and circularity** are seldom quantified: a recent preprint highlighted extensive recursive predictor-based allele deconvolution and candidate pre-filtering in Immune Epitope Database (IEDB) immunopeptidomics entries (Preibisch et al., 2026), and models trained on computational labels can track the labeler's boundary rather than experimental binding — a circularity noted qualitatively (Carri et al., 2023) but rarely bounded quantitatively. Third, **cutpoint sensitivity** means that two predictors with concordant continuous rankings still disagree sharply on hard labels wherever their percentile thresholds differ. General biological machine-learning (ML) leakage guidance (Bernett et al., 2024) has not been instantiated as peptide–MHC-specific empirical checks. Recent large-scale horizontal benchmarks evaluate many tools at breadth — 17 tools across 44 alleles (Wang et al., 2026) or 511,553 interactions across 143 alleles (Tadros et al., 2025) — and take valuable precautions such as removing training-overlap pairs (Wang et al., 2026) or retrieving original-study ligands (Tadros et al., 2025). Yet these breadth evaluations do not isolate how computational label provenance, cutpoint calibration, motif asymmetry, or temporal leakage distort reported scores.

Here we conduct a controlled student–teacher distillation benchmark on HLA-A\*02:01 alongside a five-allele generalization and benchmark-hygiene audit following established reporting criteria (Peters et al., 2018). We evaluate six classifier architectures, three label-source controls, and six encoding strategies under unified protocols; extend a top-performing deep feedforward network (Deep FFN) across five common HLA class I alleles using leak-free pan-allele weighting; quantify label circularity via a zero-overlap temporal holdout; decouple predictive ranking from percentile-cutpoint calibration against standalone NetMHCpan-4.1b and 4.2f; and measure the non-canonical frontier on 25,601 verified mono-allelic mass-spectrometry (MS)-eluted ligands.

## 2 Results

An overview of all datasets, sample sizes, and evaluation roles is summarized in Table 1. Sections 2.1–2.3 vary architecture, label source, and peptide encoding under a controlled HLA-A\*02:01 student–teacher setup, providing a clean baseline before multi-allele generalization (§2.4–2.5), external validation and cutpoint auditing (§2.6), translational scanning (§2.7), and population-scale mono-allelic MS testing (§2.8).

### 2.1 Architecture comparison under controlled student–teacher distillation

Labeling 100,000 uniform random 9-mers with MHCflurry 2.2.1 binding-affinity percentile rank against HLA-A\*02:01 yielded 1.7% strong binders (SB, rank < 0.5%), 5.1% weak binders (WB, 0.5% ≤ rank < 2.0%), and 93.2% non-binders (NB, rank ≥ 2.0%). Balancing by downsampling produced 5,190 peptides (1,730 per class), split 90/10 at random (seed 42) into training (n = 4,671) and held-out test (n = 519; 158 NB, 181 WB, 180 SB; 69.6% binders) sets. Across five training seeds (mean ± standard deviation [SD]; Table 2, Figure 1A), the top three neural architectures clustered within 1.7 percentage points with overlapping peptide-level bootstrap 95% confidence intervals (CIs): Deep FFN (92.5 ± 1.0%, 152,823 parameters), long short-term memory (LSTM; 91.0 ± 0.8%, 23,939 parameters), and convolutional neural network (CNN; 90.8 ± 0.6%, 1,053,863 parameters), followed closely by the compact FFN (Nielsen et al., 2003) (89.8 ± 1.1%, 49,143 parameters; top four within 2.7 percentage points). On seed 42, exact McNemar tests among the top three architectures were all non-significant after Holm correction across the six top-four pairs (Deep FFN vs LSTM: discordant pairs b = 20, c = 18, p_holm = 0.871, five-seed paired t-test p = 0.104, paired-difference bootstrap CI +0.04 to +3.16 pp; CNN vs Deep FFN: b = 15, c = 24, p_holm = 0.676, five-seed paired t-test p = 0.006, paired-difference CI −3.24 to −0.19 pp; CNN vs LSTM: b = 22, c = 29, p_holm = 0.802); only Deep FFN vs FFN (Nielsen) reached marginal Holm-adjusted McNemar significance (b = 36, c = 16, p_holm = 0.047, five-seed paired t-test p = 0.004). A two-residual-block ResNet (53,059 parameters) achieved 87.6 ± 1.3%, and Random Forest lagged at 78.7 ± 0.8%. Because Deep FFN ranked highest while maintaining compact inference cost, we selected it as the downstream workhorse.

Two external comparators frame this controlled test (Table 2): MHCflurry 2.2.1 achieves 100% agreement on its own labels (expected ceiling), whereas the independent reference NetMHCpan-4.1 agrees on only 62.24% (323/519; Technical University of Denmark [DTU] web-server calibration; standalone NetMHCpan-4.1b yields 55.11% for binding-affinity rank [BA_Rank] and 54.91% for eluted-ligand rank [EL_Rank]). The ~7.5-point gap between 100% and Deep FFN (92.5%) quantifies finite-sample student–teacher approximation error; the ~30-point gap to NetMHCpan-4.1 reflects percentile-cutpoint calibration (§2.6). Across all six architectures, WB was consistently the lowest-F1 class across five seeds (Table S1; WB F1 0.693–0.893); Deep FFN five-seed per-class F1 was NB 0.972 ± 0.004, WB 0.893 ± 0.013 (WB precision 0.892), and SB 0.917 ± 0.013 (Figure 1B).

Crucially, balanced-set accuracy overstates real-world discrimination: under the natural uniform random-9-mer class prior (1.7% SB, 5.1% WB, 93.2% NB), a trivial always-NB classifier attains 93.2% accuracy — exceeding every model's balanced accuracy — underscoring why natural-prior metrics should accompany balanced accuracy (Box 1 in Discussion).

### 2.2 Label-source controls

Label provenance strongly bounded learnability (Table 3, Figure 1C). Across five training seeds, Deep FFN achieved 92.5 ± 1.0% on MHCflurry 2.2.1 labels, 82.6 ± 2.8% on a deterministic crystallographic HLA-A\*02:01 PSSM (evaluated on a separate 15,000-peptide pool, 1,152 balanced / 115 test, where CNN reached 84.7 ± 1.6% and Random Forest 84.2 ± 1.1% — illustrating a label-by-architecture interaction rather than a strict head-to-head comparison), and chance accuracy on an independent and identically distributed (i.i.d.) random-label null (34.5 ± 1.7% vs 33.3% expected; all six architectures 32.4–35.1%, Figure S1A). Collapse to chance under i.i.d. random labels rules out evaluation leakage or degenerate-null artifacts in the training pipeline.

### 2.3 Unified cross-validation encoding comparison

Under an identical five-fold stratified cross-validation (CV) protocol across all 5,190 peptides (Table 4, Figure 1D), compact 180-dimensional row-normalized BLOSUM62 encoding achieved the highest accuracy (93.1 ± 0.6%, sample SD across folds; macro F1 0.932) and outperformed every Evolutionary Scale Modeling 2 (ESM-2) variant (paired fold-level two-sided t-test, all p ≤ 0.024). Mean-pooled ESM-2 t6 (320-dim) dropped to 62.5 ± 0.8% (p < 0.001), confirming that positional anchor information is indispensable. Per-position ESM-2 t6 (2,880-dim) reached 81.6 ± 0.7% (p < 0.001), whereas larger checkpoints narrowed but did not close the gap: ESM-2 t12 (4,320-dim) achieved 91.0 ± 0.6% (p = 0.002), ESM-2 t12 with L2 weight decay (1e-3) achieved 90.8 ± 1.4% (p = 0.024), and ESM-2 t33 (650M parameters, 11,520-dim; 64× BLOSUM62 dimensionality) achieved 90.5 ± 0.7% (p = 0.001). At single-allele training scales (~5,000 peptides), compact physicochemical encoding remains both more accurate and far more parameter-efficient than frozen PLM embeddings.

### 2.4 Five-allele generalization and leak-free pan-allele weighting

We extended the BLOSUM62 Deep FFN across five prevalent HLA class I alleles (HLA-A\*02:01, A\*01:01, A\*03:01, B\*07:02, and B\*44:03), training each per-allele model on 50,000 peptides (50% canonical-anchor-biased plus 50% uniform random) labeled by MHCflurry 2.2.1 fixed-affinity thresholds (balanced pool sizes n = 6,267–16,098; §4.4). Evaluated at a single pre-specified operating threshold of 0.95 (avoiding test-set threshold tuning), all five per-allele models recovered 25/25 (1.00; Wilson 95% CI 0.87–1.00) curated canonical IEDB epitopes with specificity 0.96–0.99 (F1 0.926–0.980; Table 5, Figure 2A).

Because canonical sensitivity can be matched by simple motif rules, we next evaluated 25 evidence-ranked (by unique PubMed IDs [PMIDs]) unmodified non-canonical IEDB positives plus 100 protein-background negatives per allele using a single unified, symmetric canonical motif definition across all five alleles (§4.5). At fixed threshold 0.95 (Table 5, Figure 2B), per-allele non-canonical sensitivity varied sharply by allele while specificity remained 0.95–0.99: HLA-A\*02:01 1.00 (CI 0.87–1.00), A\*03:01 0.96 (0.80–0.99), A\*01:01 0.72 (0.52–0.86), B\*07:02 0.56 (0.37–0.73), and B\*44:03 0.16 (0.06–0.35). Exact sequence matching against MHCflurry 2.2.0's June 2020 training corpus showed that 117 of the 125 high-evidence non-canonical epitopes (93.6%) appear in the labeler's corpus (25/25 for A\*02:01, A\*01:01, A\*03:01, and B\*07:02; 17/25 for B\*44:03, with 1/8 corpus-absent B\*44:03 peptides recovered at 0.95).

Comparing pan-specific one-hot architectures trained with strict pre-split stratification (§4.4) demonstrated how allele-composition choices shape non-canonical recall (Table 5, Figure S1B). Downsampling every allele's training fold to the smallest allele count (A\*01:01, n = 5,076) degraded A\*03:01 non-canonical sensitivity from 0.96 to 0.64. By contrast, retaining all alleles' training data with inverse-allele-frequency loss weighting across five seeds (mean test accuracy 95.0 ± 0.2%, zero duplicate leakage) achieved parity or outperformed per-allele models on four of five alleles (Table 5, Figure 2B): A\*02:01 1.000 ± 0.000, A\*01:01 0.760 ± 0.069, A\*03:01 0.912 ± 0.034, B\*07:02 0.744 ± 0.046 (+18.4 points above per-allele), and B\*44:03 0.296 ± 0.046 (+13.6 points above per-allele), at matched specificity 0.95–0.99.

### 2.5 Zero-contamination temporal holdout

To bound label-circularity inflation without in-corpus contamination, we extracted each `(allele, peptide)` pair's exact earliest IEDB publication year across the full IEDB bulk archive (6,466,499 rows) and excluded 100% of peptides present in MHCflurry 2.2.0's June 2020 training corpus (431,118 unique peptides) from the post-2022 unseen bin (§4.5). At fixed threshold 0.95 (Table 6, Figure 2C), sensitivity declined on unseen post-2022 epitopes relative to pre-2021 epitopes (61–81% in-corpus) across four of five alleles. On the two alleles with closely matched MS-elution vs binding assay composition across eras, sensitivity fell by ~10 percentage points: HLA-A\*02:01 from 0.730 (146/200; CI 0.665–0.787) to 0.625 (125/200; CI 0.556–0.689; Δ = −10.5 points, two-sided Fisher's exact p = 0.032) and HLA-A\*01:01 from 0.605 (121/200; CI 0.536–0.670) to 0.503 (97/193; CI 0.433–0.572; Δ = −10.2 points, p = 0.043). HLA-A\*03:01 showed a small non-significant decline (0.815 to 0.790; Δ = −2.5 points, p = 0.616), whereas HLA-B\*44:03 fell sharply from 0.955 (191/200) to 0.316 (6/19; CI 0.154–0.540; p < 0.001) alongside a major assay shift (187/200 pre-2021 MS-elution vs 16/19 post-2022 direct binding assays). Conversely, HLA-B\*07:02 increased from 0.720 to 0.815 (Δ = +9.5 points, p = 0.033; MS-elution share rose from 171/200 to 185/200). Stratifying the temporal bins by the unified canonical motif further showed that both assay mix and canonical-motif share shift across eras: on HLA-A\*02:01, sensitivity declined within both canonical (95.3% to 87.8%) and non-canonical (34.2% to 28.2%) strata (canonical share 63.5% vs 57.5%), whereas on HLA-A\*01:01 canonical sensitivity rose (87.8% to 93.0%) while non-canonical fell (23.5% to 15.9%) alongside a 12.9-point drop in canonical share (57.5% to 44.6%), and on HLA-B\*44:03 canonical sensitivity was 100.0% in both eras (189/189 vs 6/6) while canonical share plunged from 94.5% to 31.6%. Thus, temporal holdouts quantify ~10-point circularity inflation on assay- and motif-matched A\*02:01 while demonstrating that cross-era assay and motif-composition drift must be audited alongside publication dates.

### 2.6 External validation, cutpoint sensitivity, and cross-objective comparison

On the curated HLA-A\*02:01 IEDB benchmark (42 verified epitopes plus 20 synthetic single-residue homopolymer negatives), scoring with the unified binder probability `P(SB) + P(WB) ≥ 0.5` yielded 97.6% sensitivity (41/42; Wilson 95% CI 87.7–99.6%), 75.0% specificity on homopolymers (15/20; CI 53.1–88.8%), 89.1% precision (41/46), F1 0.932, and receiver-operating-characteristic area under the curve (ROC AUC) 0.974 (Table 7, Figure 3A–C). All five homopolymer false positives carried hydrophobic anchor-compatible residues (poly-L/I/V/M/F), while the remaining 15 hydrophilic/charged homopolymers were trivially separated — explaining why homopolymers depress specificity while simultaneously inflating ROC AUC; on 20 experimentally measured HLA-A\*02:01 IEDB negative peptides, specificity was 90.0% (18/20; CI 69.9–97.2%). The sole false negative, `TLGIVCPIC` (HPV16 E7), carries a non-canonical p9 cysteine; cysteine-containing peptides (including p9=C in `SLLMWITQC`) are systematically under-represented in MS-eluted training data due to oxidative modification and dimerization, compounding anchor non-canonicity. Standalone NetMHCpan-4.1b achieved 85.7% sensitivity at BA_Rank < 2% (36/42; CI 72.2–93.3%; exact McNemar vs Deep FFN: b = 5, c = 0, p = 0.063) and 90.5% at EL_Rank < 2% (38/42; CI 77.9–96.2%; b = 3, c = 0, p = 0.250), with higher specificity on both homopolymers (BA 90.0% [18/20]; EL 95.0% [19/20]) and experimental negatives (BA 100% [20/20]; EL 100% [20/20]; NetMHCpan-4.2f achieved EL 100% on both negative sets and BA 90%/95%). Under a narrow primary anchor rule (p2 ∈ {L,M,I,V} and p9 ∈ {V,L}), nine of the 42 epitopes violated the motif (four also violated the broadened §4.5 A\*02:01 motif: `YMLDLQPET`, `TLGIVCPIC`, `YLEPGPVTA`, `SLLMWITQC`); the zero-parameter rule missed all nine (sensitivity 78.6% [33/42], specificity 90.0% [18/20]), whereas Deep FFN recovered 8/9 (88.9%, CI 56.5–98.0%; 3/4 outside the broadened motif; Figure S1C).

To test whether non-canonical difficulty persists across predictor families when operating points are matched under the same unified five-allele motif, we aligned four predictors — Deep FFN, MHCflurry 2.2.1, MUNIS, and BigMHC — to an identical 0.950 canonical sensitivity on the exact shared intersection of 6,224 five-allele IEDB positives stratified strictly by the unified symmetric motif (4,027 canonical and 2,197 non-canonical; §4.6, Figure S2A). Sensitivity on non-canonical peptides plateaued at 0.268 (CI 0.249–0.286) for Deep FFN, 0.384 (0.364–0.404) for MHCflurry 2.2.1, 0.530 (0.509–0.551) for BigMHC, and 0.585 (0.565–0.606) for MUNIS — confirming that presentation-trained models (MUNIS, BigMHC) gain ~15–20 points over affinity-trained MHCflurry 2.2.1 yet still leave 41–47% of unified non-canonical positives undetected.

On the 519-peptide HLA-A\*02:01 test set, MHCflurry 2.2.1 and DTU web-server NetMHCpan-4.1 ranked peptides nearly identically (Spearman ρ = 0.956) yet agreed on only 62.24% (323/519; Cohen's κ = 0.44) of balanced three-class hard labels — NetMHCpan downgraded 72.9% (132/181) of MHCflurry WB to NB and 30.6% (55/180) of SB to WB. Prior-reweighting the confusion matrix to the natural random-9-mer prior (`0.932 × 1.000 + 0.051 × 0.254 + 0.017 × 0.661`) raised three-class agreement to 95.6% (vs 93.2% majority baseline). Sweeping a shared binary percentile threshold (Figure 4A), agreement dipped to 73.4% at the standard 2% cutpoint (69.6% vs 43.0% called binders), driven by a ~4-fold calibration offset (MHCflurry 2% ≈ NetMHCpan 8%; Figure 4B, Figure S2B); aligning NetMHCpan's cutpoint to 8% restored 96.1% agreement (empirical optimum 97.5% at ≤ 9.6% / < 9.7%). This calibration offset — a "free knob" in threshold-based rare-event benchmarks described in a recent preprint (Munim et al., 2026) — persisted in standalone NetMHCpan-4.2f (aligned threshold ~12–14%, restoring 94.8–97.5% agreement). Even comparing DTU web versus standalone NetMHCpan-4.1b BA_Rank (Spearman ρ = 1.000) shifted three-class agreement from 62.24% to 55.11% (standalone EL_Rank: 54.91%, ρ = 0.891 vs DTU web), showing that calibration provenance alone shifts hard-label agreement by 7 points. Across modeling objectives on the 519-peptide test set (Figure 5A), presentation predictors (MUNIS, BigMHC_EL) correlated tightly with each other (ρ = 0.90) but only moderately with binding-affinity predictors (|ρ| = 0.72–0.78), separating calibration offsets from objective differences.

On the 6,524-peptide quantitative IEDB HLA-A\*02:01 corpus (3,438 binders ≤ 500 nM; 3,086 non-binders ≥ 5,000 nM; 91.6% overlapping MHCflurry's training corpus), scoring with the verified symmetric BLOSUM62 encoder yielded ROC AUC 0.942 (bootstrap 95% CI 0.936–0.948; sensitivity 94.4%, specificity 74.7% at 0.5) for single-allele Deep FFN and AUC 0.945 (CI 0.939–0.950; 89.7% / 88.7%) for the fixed-nM per-allele A\*02:01 Deep FFN (Figure S3A). Directly scoring verified MHCflurry 2.2.1 yielded AUC 0.950 (CI 0.945–0.955), closely tracking standalone NetMHCpan-4.1b (0.937 EL_Rank / 0.960 BA_Rank).

### 2.7 Learned representations and translational scanning

Two-dimensional t-distributed stochastic neighbor embedding (t-SNE) of the Deep FFN 45-dimensional penultimate layer (Figure 5B) showed clear separation of SB and NB clusters with WB occupying the transitional boundary, and `input × gradient` attribution on 200 test peptides highlighted anchor positions p2 and p9 alongside secondary p3 contributions.

Scanning 10 therapeutic proteins (3,357 9-mer windows; Figure 6A) recovered 10/10 in-scope known HLA-A\*02:01 epitopes, including `GILGFVFTL` (influenza M1), `NLVPMVATV` (cytomegalovirus [CMV] pp65), `SLLMWITQC` (NY-ESO-1), and wild-type 9-mer MART-1 `AAGIGILTV` (whereas the clinical analog `ELAGIGILTV` is an anchor-modified A2L 10-mer outside 9-mer wild-type space). Across 16 cancer hotspot mutations (7 p53, 9 KRAS), 13 windows showed non-zero score shifts, of which 7 represented binder-creating, enhancing, or destroying events with ordinal score change `|ΔS| ≥ 0.20` (`S = P(SB) + 0.5·P(WB)`, excluding one `NB → NB` shift in KRAS A146T; Table 8, Figure 6B). Notably, p53 R248W (~3.5% of somatic TP53 mutations, International Agency for Research on Cancer [IARC]) created `MNWRPILTI` (`NB → WB`, ΔS = +0.43) via a D-pocket secondary-anchor P3 R→W substitution; KRAS G12V both enhanced a canonical-anchor epitope (`LVVVGAGGV → LVVVGAVGV`, `WB → SB`, ΔS = +0.30) and created a borderline `WB` 9-mer (`YKLVVVGAV`, ΔS = +0.50) despite a disfavored p2 lysine in the hydrophobic B-pocket; KRAS G12C and G12D enhanced `LVVVGAGGV` (`WB → SB`, ΔS = +0.23); KRAS G13D destroyed `GVGKSALTI` (`WB → NB`, ΔS = −0.35); and p53 R249S created `NRSPILTII` (`NB → WB`, ΔS = +0.30).

In exploratory The Cancer Genome Atlas (TCGA) bulk-tumor expression comparisons across five cohorts meeting `n_mut ≥ 5` (38 finite gene–cohort tests on consistent log2 expression scales; excluding skin cutaneous melanoma [SKCM] p53 R248W with `n_mut = 2`; Table S2, Figure S3B), HLA-A/B/C, B2M, TAP1/2, and CD8A/B expression did not differ significantly between mutant and wild-type tumors (minimum raw Wilcoxon p = 0.077; all Benjamini–Hochberg adjusted p = 0.985). Because TCGA cohorts were not stratified by patient HLA-A\*02:01 genotype (diluting any allele-specific signal across ≥ 50% non-carriers) and bulk expression reflects broader oncogenic programs, this null result is uninformative for A\*02:01 immunogenicity and reinforces that binding predictions require direct experimental validation.

### 2.8 Population-scale mono-allelic mass-spectrometry frontier

To quantify the non-canonical gap at population scale without multi-allelic deconvolution or post-translational modification (PTM) artifacts, we extracted 25,601 unique unmodified 9-mer ligands from verified mono-allelic (`Single allele present`) IEDB MS-elution studies across all five alleles (54 allele–PMID sets, 4–22 PMIDs/allele; 1,125–10,494 ligands/allele; §4.5). Using the same unified symmetric canonical motifs as Table 5, per-allele Deep FFN models (score ≥ 0.5) recognized **97.7–100.0%** of canonical ligands across all five alleles (Wilson 95% CIs within ±0.5%), but recognition dropped sharply on non-canonical ligands across **every allele** (Figure S4, Table S3): HLA-A\*02:01 57.8% (95% CI 55.9–59.8%, n = 2,421), A\*01:01 38.5% (35.0–42.1%, n = 719), B\*07:02 36.3% (34.5–38.2%, n = 2,641), A\*03:01 29.9% (25.2–35.1%, n = 324), and B\*44:03 16.7% (5.8–39.2%, n = 18). Sweeping the decision threshold from 0.30 to 0.95 shifted canonical recognition by ≤ 3.2 points (95.4–100.0%) while lowering non-canonical recognition across all alleles (A\*02:01 58.7→54.2%, A\*01:01 41.5→26.0%, A\*03:01 30.9→22.5%, B\*07:02 39.8→19.5%, B\*44:03 22.2→0.0%; Table S3), ruling out a simple cutpoint artifact.

Decomposing this deficit across endogenous cell-line contamination, teacher provenance, and independent predictors revealed four distinct mechanisms (Table S3). First, **residual endogenous cell-line co-elution inside `Single allele present` MS sets**: even in nominally mono-allelic studies, 651/2,421 (26.9% of non-canonical; 6.2% of all A\*02:01) A\*02:01 ligands carried `p2 = P` (recognized by Deep FFN 1.1%, NetMHCpan-4.2f EL 0.2%), and 864/2,641 (32.7% of non-canonical; 10.3% of all B\*07:02) B\*07:02 ligands carried p2 ∈ {F, Y} — the classic endogenous HLA-C\*04:01 background from C1R-B\*07:02 transfectants (NetMHCpan-4.1b BA 0.0%, Deep FFN 5.1%). Excluding those two endogenous signatures raised genuine non-canonical recognition substantially yet left a persistent 20–49% deficit: on A\*02:01 excluding `p2 = P` (n = 1,770), Deep FFN reached 78.7% and NetMHCpan-4.2f EL 79.3% (BA 60.5%); on B\*07:02 excluding p2 ∈ {F, Y} (n = 1,777), Deep FFN reached 51.5% and NetMHCpan-4.2f EL 65.1% (BA 56.3%). Second, **improved noise rejection versus apparent regression in NetMHCpan-4.2f**: standalone NetMHCpan-4.1b recognized 29.3–43.7% of raw non-canonical mono-allelic ligands by BA_Rank < 2% and 38.6–58.5% by EL_Rank < 2% (confirming a 9–17 point EL advantage over BA on four alleles), and upgrading to NetMHCpan-4.2f (Nilsson et al., 2025) lowered raw B\*07:02 EL recall (55.6% to 47.5%; overall EL 37.7–58.0%, BA 32.1–47.1%) primarily because NetMHCpan-4.2f rejected C1R HLA-C\*04:01 p2 ∈ {F, Y} noise far better (32.6% down to 11.3%) while maintaining 65.1% EL recall on non-contaminant B\*07:02 non-canonical ligands. Third, **teacher MS co-training, corpus overlap, and cutpoint asymmetry**: MHCflurry 2.2.1 (`Class1AffinityPredictor`, which is co-trained on mono-allelic MS ligands and overlaps 56.1–100.0% of all 25,601 ligands and 33.2–100.0% of non-canonical ligands — including 263/864 B\*07:02 p2 ∈ {F, Y} peptides — while operating at a ~4-fold looser `< 2%` threshold than NetMHCpan; §2.6) scored 44.4–85.6% of raw non-canonical ligands `< 2%` (rising to 44.4–89.8% in MHCflurry 2.5.37, notably A\*02:01 61.9% to 87.2% and B\*07:02 85.6% to 89.8%). Fourth, **student–teacher non-canonical approximation loss**: even on contaminant-free ligands, per-allele Deep FFN models trained on 50/50 anchor-biased synthetic pools trailed their MHCflurry 2.2.1 teacher specifically on non-canonical anchors (e.g., A\*01:01 38.5% vs 62.9%; A\*03:01 29.9% vs 57.4%).

## 3 Discussion

### Student–teacher distillation versus experimental-scale benchmarking

Our single-allele architecture and encoding comparisons (§2.1–2.3) should be interpreted explicitly as a **controlled student–teacher distillation audit** (~5,000 synthetic 9-mers labeled by MHCflurry 2.2.1) rather than a test of learning binding biophysics from hundreds of thousands of experimental ligands. In that low-N distillation regime, approximating a smooth teacher boundary makes architecture choice modest (top three neural models within 1.7 percentage points, Holm-adjusted McNemar p ≥ 0.676; top four within 2.7 percentage points) and allows compact 180-dimensional BLOSUM62 features to outperform frozen ESM-2 embeddings up to 650M parameters (93.1% vs 90.5% CV, p = 0.001). By contrast, a recent large-scale evaluation of 17 predictors horizontally on > 290,000 experimental peptides across 44 alleles in *Genomics, Proteomics & Bioinformatics* (Wang et al., 2026) observed clear gains for self-attention and eluted-ligand architectures. The two findings are complementary rather than contradictory: architectural complexity and domain-adapted PLMs (Mares et al., 2025) pay off at large experimental multi-allele scales, whereas at single-allele synthetic-label scales, label provenance, sampling composition, and cutpoint calibration dominate.

### Confirmatory baselines versus novel audit contributions

To separate established facts from new contributions, several results here are **confirmatory baselines**: p2/p9 anchor dominance on HLA-A\*02:01, lower F1 on the transitional WB class, modest cross-objective correlation between BA and EL predictors (|ρ| = 0.72–0.78), and qualitative threshold divergence between MHCflurry and NetMHCpan (Zhao and Sher, 2018; Paul et al., 2020). Our **novel quantitative audit contributions** are fourfold: (i) decomposing the ~30-point balanced-set disagreement between concordant BA predictors (ρ = 0.956) into an HLA-A\*02:01-specific ~4-fold percentile-cutpoint offset (96.1% restored on alignment; 95.6% under the natural prior; 7-point shift between web and standalone NetMHCpan-4.1b calibrations) that persists in NetMHCpan-4.2f; (ii) demonstrating that zero-contamination temporal holdouts bound label-circularity inflation at ~10 points on assay- and motif-matched A\*02:01 while exposing how cross-era assay and motif-composition drift confound unstratified temporal splits; (iii) showing under a unified symmetric five-allele motif definition on 25,601 verified mono-allelic PTM-free MS ligands that raw non-canonical deficits combine residual endogenous cell-line co-elution (e.g., C1R HLA-C\*04:01 p2 ∈ {F, Y} in B\*07:02, better rejected by NetMHCpan-4.2f), teacher corpus overlap and cutpoint asymmetry, student–teacher anchor over-specialization, and a persistent 20–49% genuine non-canonical gap; and (iv) providing a structured benchmark-hygiene checklist (Box 1) backed by a standalone auditing command-line interface (CLI; `peptide_audit.py`).

These pitfalls mirror broader leakage and evaluation-artifact failures across biological and general ML — from protein-LM pretraining leakage (Hermann et al., 2024) and reproducibility crises (Kapoor and Narayanan, 2023) to biomolecular benchmark contamination (Schuh et al., 2026), supervised leakage taxonomies (Sasse et al., 2025), test-set label errors (Northcutt et al., 2021), and intra-HLA shortcut correlations in immunogenicity models (Zhang et al., 2026) — motivating domain-specific safeguards alongside general biological-ML (Bernett et al., 2024) and clinical-AI (Collins et al., 2024) checklists.

**Box 1. Peptide–MHC benchmark-hygiene checklist (implemented in `peptide_audit.py`).**

| Item | Failure mode guarded | Concrete audit & reporting requirement |
|------|----------------------|----------------------------------------|
| **1. True i.i.d. random-label null** | Pipeline leakage or degenerate null controls | Evaluate every architecture on i.i.d. uniform random labels; verify test accuracy falls within the binomial 95% CI of chance (`1/K`; `peptide_audit.py null`). |
| **2. Frozen snapshots & leak-free splits** | Checkpoint drift, pre-split oversampling leakage, and single-seed variance | Freeze datasets, versions, and SHA-256 manifests (`peptide_audit.py snapshot`); stratify train/val/test splits strictly before loss weighting; report multi-seed mean ± SD (`ddof=1`) and paired CIs. |
| **3. Label provenance, BA/EL separation & cutpoint audit** | Mistaking cutpoint offsets or BA-vs-EL shifts for fidelity gaps | Disclose exact labeler version and training cutoff; report continuous rank correlation (Spearman ρ), BA vs EL separately, and cutpoint-aligned agreement (`peptide_audit.py cutpoint`). |
| **4. Realistic class priors & decontaminated temporal/motif tests** | Inflated balanced-set accuracy, corpus leakage, and asymmetric motifs | Report natural-prior agreement and positive predictive value (PPV) alongside balanced metrics; enforce 0% training-corpus overlap and exact earliest publication year in temporal holdouts; apply one symmetric motif rule across alleles. |

### The non-canonical frontier and calibration sensitivity

Even after correcting asymmetric motif definitions and restricting MS evaluation to verified mono-allelic, unmodified 9-mers, non-canonical binding remains the decisive bottleneck across all five alleles. Unlike cryptic or PTM-bearing peptides that fall outside unmodified 9-mer predictors altogether (Vo et al., 2025; Shapiro and Bassani-Sternberg, 2026), unmodified anchor-violating 9-mers lie inside model scope yet still trigger 42–83% false-negative rates for affinity-distilled models and 42–62% even for NetMHCpan-4.2f EL_Rank. Aligning four predictors at identical 0.950 canonical sensitivity on 2,197 shared unified non-canonical positives yields a persistent 0.27–0.59 plateau (Figure S2A). Recent transformer and PLM architectures improve canonical accuracy (Cheng et al., 2025; Xu et al., 2026; Li et al., 2026), yet systematic reviews caution that out-of-distribution generalization remains unresolved (Villanueva-Flores et al., 2025). Our cutpoint audit also underscores a broader calibration lesson highlighted in recent preprints (Munim et al., 2026; Sanz-Guerrero and von der Wense, 2026): hard-label agreement at fixed percentile thresholds conflates ranking fidelity with calibration scale, and the ~4-fold offset measured here is HLA-A\*02:01-specific and must be audited per allele.

### Translational implications

Translational neoepitope candidates identified by 9-mer binding scans require strict biological qualification. For p53 R248W (`MNWRPILTI`), the P3 R→W change improves HLA-A\*02:01 D-pocket secondary-anchor affinity (+0.43), whereas previously reported patient and murine T-cell responses to p53 R248W were restricted by HLA-A\*68:01 and HLA-DRB1 rather than HLA-A\*02:01 (Quandt et al., 2018; Malekzadeh et al., 2020), so A\*02:01 presentation of `MNWRPILTI` remains a testable hypothesis. For KRAS G12V, `LVVVGAVGV` (`WB → SB`) is a stronger canonical A\*02:01 binder than `YKLVVVGAV` (borderline `WB` penalized by p2-K in the hydrophobic B-pocket), while clinical T-cell receptor (TCR) therapies often target 10-mers or HLA-A\*03:01/A\*11:01 epitopes. For KRAS G12C (`LVVVGACGV`), potential synergy with covalent inhibitors (sotorasib/adagrasib) involves covalent drug–cysteine hapten adducts on Cys12 that unmodified sequence models cannot capture. More broadly, binding affinity does not establish immunogenicity: peptide–MHC kinetic stability better predicts T-cell reactivity (Harndahl et al., 2012; Backert and Kohlbacher, 2015; Jappe et al., 2020; Fasoulis et al., 2024), and peptide-exchange dynamics can enable low-affinity peptides to trigger strong responses (Mitlehner et al., 2026). Experimental validation (e.g., binding stability assays and IFN-γ ELISpot) is essential.

### Limitations

Several scope constraints apply. First, training labels come from computational MHCflurry 2.2.1 predictions rather than direct binding experiments, creating the circularity audited here: 40/42 A\*02:01 benchmark epitopes and 117/125 high-evidence non-canonical epitopes overlap MHCflurry 2.2.0's June 2020 training corpus, leaving indirect similarity-mediated leakage possible even when exact sequences are excluded. Second, our multi-allele per-allele models used fixed nM thresholds (`≤50 / 50–500 / >500 nM`) on 50/50 anchor-biased pools (explaining their higher specificity but greater non-canonical student–teacher gap compared with the uniform-random percentile-labeled A\*02:01 model); unifying multi-allele training to percentile ranks without anchor bias is an important next step. Third, the study covers five European-prevalent HLA-A/B alleles and unmodified 9-mers only, excluding 8-, 10-, and 11-mers, HLA-C alleles, non-European-prevalent alleles (e.g., A\*24:02, A\*11:01), and antigen-processing steps (proteasomal cleavage, TAP transport). Fourth, the ~4-fold cutpoint offset was measured on HLA-A\*02:01 and should be audited individually for other alleles; mono-allelic MS-eluted datasets still contain low levels of endogenous co-eluting background peptides; and TCGA bulk analyses lacked HLA-A\*02:01 genotype stratification.

### Conclusion

In controlled peptide–MHC-I student–teacher distillation, architecture choice had a modest effect (top three neural models 90.8–92.5%, Holm-adjusted McNemar p ≥ 0.676; top four 89.8–92.5%), while compact BLOSUM62 encoding outperformed ESM-2 embeddings up to 650M parameters under unified five-fold CV (93.1% vs 90.5%). Across five HLA class I alleles, non-canonical binding remains the core unsolved frontier: models recognize 98–100% of canonical verified mono-allelic MS ligands but only 17–58% of raw non-canonical ligands (51.5–78.7% after excluding endogenous `p2 = P` and C1R HLA-C\*04:01 p2 ∈ {F, Y} backgrounds on A\*02:01 and B\*07:02), reflecting endogenous co-elution, teacher corpus/cutpoint effects, student–teacher anchor bias, and persistent BA/EL shortfalls even in NetMHCpan-4.2f. Zero-contamination temporal holdouts bound circularity inflation at ~10 points on assay- and motif-matched A\*02:01 while highlighting cross-era assay and motif-composition drift, and an HLA-A\*02:01 ~4-fold percentile-cutpoint offset explains why concordant labelers (ρ = 0.956) agree on only 62% of balanced three-class hard labels. Box 1 and `peptide_audit.py` provide concrete, reusable safeguards for future immunoinformatics benchmarks.

## 4 Materials and methods

### 4.1 Core training data, label controls, and splits

A pool of 100,000 random 9-mers was sampled uniformly from the 20 standard amino acids (Table 1) and labeled with MHCflurry 2.2.1 (`Class1AffinityPredictor` `prediction_percentile`, June 2020 weights verified from download metadata) against HLA-A\*02:01 as SB (rank < 0.5%), WB (0.5% ≤ rank < 2.0%), or NB (rank ≥ 2.0%) (Reynisson et al., 2020). Downsampling to equal class counts yielded 5,190 peptides (1,730/class), partitioned by simple random 90/10 splitting (seed 42) into training (n = 4,671: 1,572 NB, 1,549 WB, 1,550 SB) and held-out test (n = 519: 158 NB, 181 WB, 180 SB; 69.6% binders) sets. Label-source controls comprised (i) a deterministic crystallographic HLA-A\*02:01 PSSM evaluated on a separate 15,000-peptide pool (balanced n = 1,152; 1,037 train / 115 test) across the same five seeds (`0, 1, 42, 123, 2024`) and (ii) i.i.d. random labels sampled uniformly from `{0, 1, 2}` on both training and test splits across the same five seeds.

### 4.2 Peptide encodings and unified cross-validation

Each 9-mer was encoded with row-wise min–max normalized symmetric BLOSUM62 (`[0, 1]` per amino acid; `BLOSUM62[W, H] = −2` verified symmetric across all scripts and `pmhcbenchmark`) (Henikoff and Henikoff, 1992) as a 9 × 20 matrix (180-dim flattened). Frozen ESM-2 embeddings (Lin et al., 2023) were extracted from `facebook/esm2_t6_8M_UR50D` (per-position 2,880-dim and mean-pooled 320-dim), `facebook/esm2_t12_35M_UR50D` (per-position 4,320-dim, evaluated without and with L2 weight decay `1e-3`), and `facebook/esm2_t33_650M_UR50D` (per-position 11,520-dim). All six encodings were compared under one identical five-fold stratified CV protocol (`StratifiedKFold(n_splits=5, shuffle=True, random_state=42)`, `256→128→64→3` head with BatchNormalization and Dropout `0.5/0.4/0.3` for ESM-2 and Deep FFN for BLOSUM62, Adam lr 0.001, batch size 50, 20% internal validation split, early stopping patience 10, learning-rate halving patience 5, sample SD `ddof=1`, and paired fold-level two-sided t-tests vs BLOSUM62).

### 4.3 Model architectures and scoring conventions

Six classifiers were benchmarked across five seeds (`0, 1, 42, 123, 2024`) on the 5,190-peptide dataset: (i) FFN (Nielsen et al., 2003), `180→180→90→3` (49,143 params); (ii) Deep FFN, `180→360→180→90→45→3` with BatchNormalization and Dropout `0.5/0.4/0.3` (152,823 params); (iii) CNN, `Conv2D(32, 3×3) + FFN` (1,053,863 params); (iv) `LSTM(64)→Dense(32)→3` (23,939 params); (v) two-residual-block ResNet, `180→128→128(skip)→64→64(skip)→3` with BatchNormalization and Dropout 0.3 (53,059 params); and (vi) Random Forest (100 trees). All neural models used sparse categorical cross-entropy, Adam (lr 0.001), up to 150 epochs, batch size 50, 20% validation split, early stopping (patience 10), and ReduceLROnPlateau (factor 0.5, patience 5). Uncertainty for Table 2 used paired peptide-level bootstrap (5,000 resamples across the 519 test peptides) alongside exact two-sided McNemar tests (Holm-adjusted across the six top-four pairs on seed 42) and five-seed paired t-tests.

Unless stated otherwise, binary binder calls and ROC scores use total binder probability `P(SB) + P(WB) ≥ 0.5` (with fixed threshold `≥ 0.95` in multi-allele and temporal analyses). For continuous mutation-effect ranking (Table 8, Figure 6B), we report the ordinal weighted score `S = P(SB) + 0.5·P(WB)` and retain binder-altering events with `|ΔS| ≥ 0.20` (excluding `NB → NB` pairs). Binomial proportions throughout report Wilson 95% CIs.

### 4.4 Multi-allele and leak-free pan-allele training

For each of the five alleles (HLA-A\*02:01, A\*01:01, A\*03:01, B\*07:02, B\*44:03), 50,000 candidate 9-mers (25,000 canonical-anchor-biased plus 25,000 uniform random; `MIX_RATIO = 0.5`, seed 42) were labeled with MHCflurry 2.2.1 affinity (`SB ≤ 50 nM`, `WB 50–500 nM`, `NB > 500 nM`; note that fixed nM thresholds were retained for multi-allele consistency with prior affinity conventions and audited against percentile labeling in §2.6) and balanced by downsampling to equal class counts (total balanced sizes: A\*02:01 13,125; A\*01:01 6,267; A\*03:01 12,639; B\*07:02 16,098; B\*44:03 12,141). Each allele was split into stratified 81% training / 9% validation / 10% test partitions (`random_state=42`) before training per-allele Deep FFN models (Dropout `0.4/0.4/0.3`, batch size 64, early stopping patience 15). Pan-specific models appended a 5-bit allele one-hot vector (185-dim) and performed all per-allele stratified splits strictly **before** balancing (eliminating any train/val/test duplicate leakage), comparing (i) training-fold downsampling to the smallest allele (`n = 5,076`), (ii) unweighted pooling, and (iii) inverse-allele-frequency `sample_weight` across five seeds (`0, 1, 42, 123, 2024`, batch size 256, per-seed initialization). Trained per-allele weights were exported to `pmhc_models.npz` for NumPy-only inference via the `pmhcbenchmark` package (`pmhc-predict`).

### 4.5 External benchmarks, unified motifs, temporal holdout, and mono-allelic MS ligands

External benchmarks comprised: (i) 42 IEDB-verified HLA-A\*02:01 epitopes (excluding seven candidates lacking positive A\*02:01 restriction upon IEDB verification) paired with 20 single-residue homopolymer negatives and 20 experimentally measured HLA-A\*02:01 IEDB negative peptides (`a0201_real_negatives.csv`); (ii) 6,524 unique HLA-A\*02:01 quantitative IEDB 9-mers (3,438 binders ≤ 500 nM, 3,086 non-binders ≥ 5,000 nM, excluding 500–5,000 nM; note that all quantitative `mhc_export` entries meeting those bounds were retained without assay-method restriction); and (iii) five per-allele curated canonical sets (25 epitopes + 100 diverse negatives: 40 random, 40 albumin windows, 20 homopolymers).

From the official IEDB bulk archive (`mhc_ligand_full.csv`, 6,466,499 rows, accessed 2026-12-14), we built three strictly unmodified (`Modified residues` and `Modifications` empty) 9-mer benchmarks using **one unified, symmetric, literature-grounded canonical motif definition** (Rammensee et al., 1995), empirically verified on mono-allelic elutions: A\*02:01 p2 ∈ {L,M,I,V,A,T} and p9 ∈ {L,V,I,M}; A\*01:01 (p2 ∈ {T,S} or p3 ∈ {D,E}) and p9 ∈ {Y,F}; A\*03:01 p2 ∈ {L,V,I,M,T,A,S} and p9 ∈ {K,R,Y,H}; B\*07:02 p2 = P and p9 ∈ {L,I,M,F,V}; B\*44:03 p2 ∈ {E,D} and p9 ∈ {F,W,Y,L,I,M,V}. First, **curated non-canonical benchmarks** selected the top 25 unmodified positives per allele (ranked by unique PMIDs, max single-residue count ≤ 3) violating the unified motif, paired with 100 human-proteome-frequency random negatives (`seed 7`). Second, the **zero-contamination temporal holdout** computed each `(allele, peptide)` pair's exact earliest publication year across all 6.47 million IEDB rows, excluded 100% of peptides present in MHCflurry 2.2.0's June 2020 training corpus (union of pan and combined `train_data.csv.bz2`, 431,118 unique peptides) from `post-2022 unseen`, sampled up to 200 peptides per bin (`seed 42`), and tracked MS-elution vs non-MS binding assay shares. Third, **verified mono-allelic MS-eluted sets** filtered strictly to `MHC Restriction Evidence Code == "Single allele present"`, `mass spectrom` assay methods, `Positive*` outcomes, and unmodified 9-mers (total 25,601 unique allele–peptide pairs across 54 allele–PMID sets, 4–22 PMIDs/allele).

### 4.6 Cross-predictor calibration, matched alignment, and standalone auditing tool

NetMHCpan comparisons used DTU web-server 4.1 (percentile rank) on the 519-peptide test set and local standalone builds 4.1b and 4.2f (identical 9-mer FASTA inputs, both `EL_Rank` and `BA_Rank`, academic license) across the 519-peptide, 42-epitope, 20-negative, 6,524-affinity, and 6,123 non-canonical mono-allelic MS sets. MHCflurry 2.5.37 (`Class1AffinityPredictor`) was compared against 2.2.1 on all 25,601 mono-allelic MS ligands. Cross-objective correlations (Figure 5A) evaluated MHCflurry 2.2.1, NetMHCpan-4.1, MUNIS, and BigMHC_EL on the 519-peptide A\*02:01 test set using absolute Spearman |ρ| (accounting for opposite rank-vs-probability sign conventions). For Figure S2A, all four predictors were intersected on the exact shared set of 6,224 five-allele IEDB positives and stratified strictly by the unified symmetric five-allele motif (4,027 canonical and 2,197 non-canonical), setting each predictor's threshold to its 5th-percentile (or 95th-percentile for nM affinity) canonical score so every predictor operated at exactly 0.950 canonical sensitivity. Box 1's empirical checks (random-label null binomial test, SHA-256 snapshot manifest, cross-predictor Spearman/cutpoint-alignment and natural-prior reweighting, and config-driven manuscript consistency verification) are implemented in the standalone, zero-private-dependency CLI `peptide_audit.py`.

### 4.7 Translational scanning, TCGA comparisons, and feature attribution

Ten therapeutic proteins (MART-1, gp100/PMEL, tyrosinase, NY-ESO-1, WT1, p53, KRAS, influenza M1, CMV pp65, SARS-CoV-2 spike receptor-binding domain [RBD]) were scanned with a 9-mer sliding window (stride 1; 3,357 windows), and 16 cancer hotspot mutations (7 p53, 9 KRAS) were scored by mutant-minus-wild-type ΔS. For exploratory TCGA context (cBioPortal), HLA-A/B/C, B2M, TAP1/2, and CD8A/B expression was compared between mutant and wild-type tumors across cohorts with `n_mut ≥ 5` (KRAS G12V: pancreatic adenocarcinoma [PAAD] `40/139`, lung adenocarcinoma [LUAD] `20/497`, colorectal adenocarcinoma [COADREAD] `20/202`; p53 R248W: esophageal carcinoma [ESCA] `7/178`, COADREAD `7/215`; SKCM p53 R248W `2/470` excluded) using two-sided Mann–Whitney U tests with Benjamini–Hochberg correction across all 38 finite gene–cohort comparisons (`log2(RSEM + 1)` difference for RNA-seq cohorts; direct difference for log2 microarray COADREAD; CD8A absent in COADREAD). Penultimate-layer representations (45-dim) were projected with t-SNE, and per-position feature importance was evaluated via `input × gradient` attribution on 200 random test peptides.

---

## Ethical statement

This study used only publicly available, de-identified data from the Immune Epitope Database (IEDB), public protein sequences, and TCGA via cBioPortal; no human subjects, animals, or identifiable patient-derived samples were involved, and no institutional ethics approval or informed consent was required.

## Code availability

All analysis, training, figure-generation, and auditing scripts — including the `pmhcbenchmark` Python package (`pmhc-predict` CLI and pure-NumPy weights `pmhcbenchmark/data/pmhc_models.npz`) and the standalone `peptide_audit.py` Box 1 benchmark-hygiene CLI — are openly available under the MIT License at https://github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (DOI: 10.5281/zenodo.23615308; updated submission snapshot to be deposited concurrently with manuscript submission).

## Data availability

All benchmark datasets, frozen IEDB snapshots (including the 25,601 verified mono-allelic MS-eluted ligands, zero-contamination temporal holdout, unified non-canonical sets, 6,524 experimental-affinity scores, and NetMHCpan-4.1b/4.2f comparison tables), trained model checkpoints, and Supplementary Tables S1–S3 are available in the GitHub repository (https://github.com/woodhaha/peptide-mhc-benchmark), Supplementary Data (`supplementary_data.zip`), and Zenodo archive.

## CRediT author statement

**Xiaopeng Zhuang**: Conceptualization, Methodology, Software, Data curation, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. **Yunshi Huang**: Conceptualization, Methodology, Software, Data curation, Formal analysis, Investigation, Writing – original draft, Writing – review & editing. **Weisheng Chen**: Conceptualization, Methodology, Formal analysis, Investigation, Writing – original draft, Writing – review & editing. **Yiqi Cai**: Data curation, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. **Zhuxian Zhou**: Validation, Supervision, Writing – review & editing. **Zhuha Zhou**: Conceptualization, Supervision, Project administration, Writing – review & editing.

## Competing interests

The authors have declared no competing interests.

## Funding

This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

## Acknowledgments

We thank the Immune Epitope Database (IEDB) team, the TCGA Research Network and cBioPortal team, and the Technical University of Denmark (DTU) Health Tech team for academic license access to standalone NetMHCpan-4.1b and NetMHCpan-4.2f.

## AI use disclosure

AI-assisted tools (Claude Code / Anthropic and Antigravity / Google DeepMind) were used during software refactoring, automated consistency checking, and English language editing. All scientific design, statistical verification, data interpretation, and final manuscript text were authored, independently verified against raw outputs, and approved by the human authors, who take full responsibility for all content. No AI tools are listed as authors.

---

## References

Albert BA, Yang Y, Shao XM, et al. Deep neural networks predict class I major histocompatibility complex epitope presentation and transfer learn neoepitope immunogenicity. Nat Mach Intell 2023;5:861-872. doi:10.1038/s42256-023-00694-6.
Backert L, Kohlbacher O. Immunoinformatics and epitope prediction in the age of genomic medicine. Genome Med 2015;7:119. doi:10.1186/s13073-015-0245-0.
Bernett J, Blumenthal DB, Grimm DG, et al. Guiding questions to avoid data leakage in biological machine learning applications. Nat Methods 2024;21:1444-1453. doi:10.1038/s41592-024-02362-y.
Carri I, Schwab E, Podaza E, et al. Beyond MHC binding: immunogenicity prediction tools to refine neoantigen selection in cancer patients. Explor Immunol 2023;3:82-103. doi:10.37349/ei.2023.00091.
Cheng X, Mei H, Chen P, et al. ESMpHLA: evolutionary scale model-based deep learning prediction of HLA class I binding peptides. HLA 2025;105:e70263. doi:10.1111/tan.70263.
Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ 2024;385:e078378. doi:10.1136/bmj-2023-078378.
Falk K, Rotzschke O, Stevanovic S, et al. Allele-specific motifs revealed by sequencing of self-peptides eluted from MHC molecules. Nature 1991;351:290-296. doi:10.1038/351290a0.
Fasoulis R, Rigo MM, Antunes DA, et al. Transfer learning improves pMHC kinetic stability and immunogenicity predictions. ImmunoInformatics 2024;13:100030. doi:10.1016/j.immuno.2023.100030.
Harndahl M, Rasmussen M, Roder G, et al. Peptide-MHC class I stability is a better predictor than peptide affinity of CTL immunogenicity. Eur J Immunol 2012;42:1405-1416. doi:10.1002/eji.201141774.
Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. Proc Natl Acad Sci USA 1992;89:10915-10919. doi:10.1073/pnas.89.22.10915.
Hermann L, Fiedler T, Nguyen HA, et al. Beware of data leakage from protein LLM pretraining. Proc Mach Learn Res 2024;261:106-116.
Jappe EC, Garde C, Ramarathinam SH, et al. Thermostability profiling of MHC-bound peptides: a new dimension in immunopeptidomics and aid for immunotherapy design. Nat Commun 2020;11:6305. doi:10.1038/s41467-020-20166-4.
Kapoor S, Narayanan A. Leakage and the reproducibility crisis in machine-learning-based science. Patterns 2023;4:100804. doi:10.1016/j.patter.2023.100804.
Li Q, Liu S, Yao M, et al. LKMHCpan: Transformer-optimized HLA-I pseudo-sequences enhance neoantigen prediction for immunotherapy. iScience 2026;29:118134.
Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science 2023;379:1123-1130. doi:10.1126/science.ade2574.
Lundegaard C, Hoof I, Lund O, et al. State of the art and challenges in sequence based T-cell epitope prediction. Immunome Res 2010;6(Suppl 2):S3. doi:10.1186/1745-7580-6-S2-S3.
Malekzadeh P, Yossef R, Cafri G, et al. Antigen experienced T cells from peripheral blood recognize p53 neoantigens. Clin Cancer Res 2020;26:1267-1276. doi:10.1158/1078-0432.CCR-19-1874.
Mares SE, Espinoza A, Ioannidis N. Continued domain-specific pre-training of protein language models for pMHC-I binding prediction. Proc Mach Learn Res 2025;311:304-325.
Mitlehner A, Pasos-Trejo AS, Becker M, et al. Dynamic states of an MHC class I molecule during peptide exchange. Nat Commun 2026;17:9697. doi:10.1038/s41467-026-77731-6.
Munim MH, Saiem BA, Sany A-A, Hashem T. A free knob: a sensitivity audit for calibration in threshold-based evaluation. arXiv 2026;2609.33457 (preprint).
Nielsen M, Lundegaard C, Worning P, et al. Reliable prediction of T-cell epitopes using neural networks with novel sequence representations. Protein Sci 2003;12:1007-1017. doi:10.1110/ps.0239403.
Nilsson JB, Greenbaum J, Peters B, Nielsen M. NetMHCpan-4.2: improved prediction of CD8+ epitopes by use of transfer learning and structural features. Front Immunol 2025;16:1616113. doi:10.3389/fimmu.2025.1616113.
Northcutt CG, Athalye A, Mueller J. Pervasive label errors in test sets destabilize machine learning benchmarks. Proc Conf Neural Inf Process Syst Datasets Benchmarks Track 2021;arXiv:2103.14749.
O'Donnell TJ, Rubinsteyn A, Laserson U. MHCflurry 2.0: improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. Cell Syst 2020;11:42-48. doi:10.1016/j.cels.2020.06.010.
Paul S, Croft NP, Purcell AW, et al. Benchmarking predictions of MHC class I restricted T cell epitopes in a comprehensively studied model system. PLoS Comput Biol 2020;16:e1007757. doi:10.1371/journal.pcbi.1007757.
Peters B, Brenner SE, Wang E, Slonim D, Kann MG. Putting benchmarks in their rightful place: The heart of computational biology. PLoS Comput Biol 2018;14:e1006494. doi:10.1371/journal.pcbi.1006494.
Preibisch G, Tyrolski M, Kucharski P, et al. Resolution of recursive data corruption to transform T-cell epitope discovery. bioRxiv 2026 (preprint). doi:10.64898/2026.03.30.710191.
Quandt J, Schlude C, Bartoschek M, et al. Long-peptide vaccination with driver gene mutations in p53 and Kras induces cancer mutation-specific effector as well as regulatory T cell responses. Oncoimmunology 2018;7:e1500671. doi:10.1080/2162402X.2018.1500671.
Rammensee HG, Friede T, Stevanovic S. MHC ligands and peptide motifs: first listing. Immunogenetics 1995;41:178-228. doi:10.1007/BF00172063.
Reynisson B, Alvarez B, Paul S, et al. NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. Nucleic Acids Res 2020;48:W449-W454. doi:10.1093/nar/gkaa379.
Rives A, Meier J, Sercu T, et al. Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. Proc Natl Acad Sci USA 2021;118:e2016239118. doi:10.1073/pnas.2016239118.
Ruppert J, Sidney J, Celis E, et al. Prominent role of secondary anchor residues in peptide binding to HLA-A2.1 molecules. Cell 1993;74:929-937. doi:10.1016/0092-8674(93)90472-3.
Sanz-Guerrero M, von der Wense K. Calibration as a first-class criterion in LLM evaluation. arXiv 2026;2609.26489 (preprint).
Sasse L, Nicolaisen-Sobesky E, Dukart J, et al. Overview of leakage scenarios in supervised machine learning. J Big Data 2025;12:135. doi:10.1186/s40537-025-01193-8.
Schuh MG, Daniluk A, Sieber SA. Auditing widely used biomolecular benchmarks reveals systematic data inconsistencies. Chem Sci 2026;17:17455-17467. doi:10.1039/d6sc01799a.
Shapiro IE, Bassani-Sternberg M. From prediction to precision: how immunopeptidomics advances neoantigen discovery. Trends Cancer 2026. doi:10.1016/j.trecan.2026.02.003.
Tadros DM, Racle J, Gfeller D. Predicting MHC-I ligands across alleles and species: how far can we go? Genome Med 2025;17:25. doi:10.1186/s13073-025-01450-8.
Villanueva-Flores F, Sanchez-Villamil JI, Garcia-Atutxa I. AI-driven epitope prediction: a systematic review, comparative analysis, and practical guide for vaccine development. npj Vaccines 2025;10:207. doi:10.1038/s41541-025-01258-y.
Vo TH, McNeela E, O'Donovan O, et al. Artificial intelligence and the evolving landscape of immunopeptidomics. Proteomics Clin Appl 2025. doi:10.1002/prca.70018.
Wang Y, Wu G, Liu X, et al. Comprehensive evaluation and explainable interpretation of peptide-HLA binding prediction tools. Genomics Proteomics Bioinformatics 2026. doi:10.1093/gpbjnl/qzag096.
Wohlwend J, Nathan A, Shalon N, et al. Deep learning enhances the prediction of HLA class I-presented CD8+ T cell epitopes in foreign pathogens. Nat Mach Intell 2025;7:232-243. doi:10.1038/s42256-024-00971-y.
Xu H, Ni Y, Chai Z, et al. TransBindpMHCI: a transformer-based model for pan-specific MHC-I peptide binding prediction. BMC Bioinformatics 2026;27:117. doi:10.1186/s12859-026-06423-1.
Zhang Z, Wei L, Wu W, Qi H, Wang X. Cross-task interpretability through unified modeling reveals a universal shortcut bias in neoantigen prediction. Cell Genomics 2026;6:101214. doi:10.1016/j.xgen.2026.101214.
Zhao W, Sher X. Systematically benchmarking peptide-MHC binding predictors: From synthetic to naturally processed epitopes. PLoS Comput Biol 2018;14:e1006457. doi:10.1371/journal.pcbi.1006457.

---

## Figure legends

**Figure 1.** Controlled student–teacher benchmark on HLA-A\*02:01. (A) Test accuracy across six classifier architectures on the 519-peptide MHCflurry-labeled test set (five-seed mean ± SD; † labeler evaluated on its own labels). (B) Five-seed per-class F1 for Deep FFN (mean ± SD; weak binders form the performance bottleneck). (C) Label-source controls (five-seed mean ± SD): MHCflurry 2.2.1 (92.5 ± 1.0%), PSSM on a separate 15,000-peptide pool (82.6 ± 2.8%), and i.i.d. random labels at chance (34.5 ± 1.7%). (D) Unified five-fold stratified CV accuracy across all six peptide-encoding strategies (mean ± SD; compact BLOSUM62 outperforms all ESM-2 checkpoints).

Alt text: Four bar charts labelled A to D showing (A) five-seed test accuracy with error bars for six classifiers plus the MHCflurry 2.2.1 ceiling, (B) five-seed per-class F1 scores for Deep FFN across strong, weak, and non-binders, (C) accuracy under three label sources, and (D) unified five-fold cross-validation accuracy with error bars across six peptide-encoding strategies.

**Figure 2.** Five-allele generalization and zero-contamination temporal holdout. (A) Curated canonical benchmark sensitivity and specificity (with Wilson 95% CIs) at fixed threshold 0.95 for all five per-allele Deep FFN models. (B) Unified non-canonical sensitivity at fixed threshold 0.95 comparing per-allele models (Wilson 95% CIs) against the leak-free inverse-frequency-weighted pan model (five-seed mean ± SD). (C) Zero-contamination temporal holdout: sensitivity at 0.95 on pre-2021 (largely in-corpus) versus post-2022 unseen (0% MHCflurry 2.2.0 overlap, exact earliest IEDB year) positives with Wilson 95% CIs; the smaller post-2022 B\*44:03 group (n = 19 vs n = 193–200 elsewhere) is hatched and annotated. The dashed line marks 0.90 sensitivity.

Alt text: Three grouped bar panels labelled A, B, and C across five HLA class I alleles: (A) canonical sensitivity (1.0) and specificity (0.96–0.99) at threshold 0.95; (B) non-canonical sensitivity with error bars comparing per-allele and five-seed weighted pan models; (C) temporal-holdout sensitivity with Wilson intervals comparing pre-2021 and zero-overlap post-2022 unseen epitopes, with the B\*44:03 post-2022 bar hatched and labelled n=19.

**Figure 3.** External validation on the 42-epitope HLA-A\*02:01 IEDB benchmark using unified binder probability `P(SB) + P(WB)`. (A) ROC curve (AUC 0.974) against 20 homopolymer negatives. (B) Confusion matrix at threshold 0.5 (TN = 15, FP = 5, FN = 1, TP = 41). (C) Per-epitope binder probabilities ordered by score and colored by outcome (TP blue, FN orange); the sole miss is `TLGIVCPIC`.

Alt text: Three panels labelled A, B, and C: (A) a receiver-operating-characteristic curve with area under the curve 0.974; (B) a two-by-two confusion matrix displaying TN 15, FP 5, FN 1, and TP 41; (C) a dot plot of per-epitope binder probabilities for 42 epitopes, 41 blue above the 0.5 threshold and one orange below it.

**Figure 4.** Cutpoint sensitivity on HLA-A\*02:01. (A) Binary binder agreement between MHCflurry 2.2.1 and DTU web NetMHCpan-4.1 across shared percentile-rank thresholds, dipping to 73.4% at the standard 2% cutpoint. (B) Agreement with MHCflurry's 2% binder call as NetMHCpan's threshold varies, revealing a ~4-fold calibration offset (MHCflurry 2% ≈ NetMHCpan 8%, restoring 96.1% agreement).

Alt text: Two line panels labelled A and B: (A) binary binder agreement versus shared percentile threshold dipping to 73.4% at 2%; (B) agreement curve against MHCflurry 2% peaking near 8–10% on NetMHCpan, illustrating the ~4-fold calibration offset.

**Figure 5.** Cross-objective correlations and learned representations. (A) Absolute Spearman rank-correlation matrix (|ρ|) among four predictors on the 519-peptide HLA-A\*02:01 test set: within-objective pairs correlate tightly (binding–binding 0.96; presentation–presentation 0.90), while cross-objective pairs correlate moderately (0.72–0.78). (B) t-SNE projection of the Deep FFN 45-dimensional penultimate layer colored by binding class (SB, WB, NB).

Alt text: Two panels labelled A and B: (A) a four-by-four heatmap of absolute Spearman rank correlations among MHCflurry, NetMHCpan, MUNIS, and BigMHC; (B) a two-dimensional t-SNE scatter plot of the Deep FFN penultimate representation colored by strong, weak, and non-binder classes.

**Figure 6.** Translational protein and cancer-mutation scanning on HLA-A\*02:01. (A) Predicted SB/WB/NB class proportions across 10 therapeutic proteins (3,357 9-mer windows). (B) Ordinal binding-score changes (`ΔS`, where `S = P(SB) + 0.5·P(WB)`) for the seven binder-altering hotspot mutation events meeting `|ΔS| ≥ 0.20` (excluding `NB → NB` transitions).

Alt text: Two panels labelled A and B: (A) horizontal stacked bars of strong, weak, and non-binder proportions across ten proteins; (B) diverging horizontal bars of ordinal score changes for seven binder-altering cancer hotspot mutation events colored by created, enhanced, or destroyed status.

**Figure S1.** Benchmark-hygiene controls. (A) Random-label null across six architectures: five-seed test accuracy on real versus i.i.d. random labels, where every architecture collapses to ~33% chance. (B) Leak-free pan-model replication scatter on unified non-canonical epitopes (@0.95): per-allele sensitivity (x-axis) versus downsampled pan (open orange circles) and five-seed inverse-frequency-weighted pan (blue triangles). (C) Non-canonical recovery on the 42-epitope benchmark: Deep FFN binder probability (`P(SB) + P(WB)`) for the nine epitopes violating the narrow primary A\*02:01 anchor rule (8/9 recovered; sole miss `TLGIVCPIC`, p9 = C).

Alt text: Three panels labelled A, B, and C: (A) grouped bars of test accuracy on real versus random labels for six architectures, with random bars at chance 33.3%; (B) a scatter plot comparing per-allele against downsampled and weighted pan sensitivity across five alleles with an identity diagonal; (C) horizontal bars of Deep FFN binder probability for nine anchor-violating epitopes, eight blue above 0.5 and one orange below 0.5.

**Figure S2.** Multi-predictor non-canonical plateau and calibration offset. (A) Matched four-predictor alignment on the exact shared intersection of 6,224 five-allele IEDB positives stratified by the unified symmetric motif (4,027 canonical, 2,197 non-canonical): at aligned 0.950 canonical sensitivity, non-canonical sensitivity plateaus at 0.268–0.585 (Wilson 95% CIs shown). (B) Rank–rank calibration curve (log–log median NetMHCpan rank vs MHCflurry rank on the 519-peptide A\*02:01 test set, Spearman ρ = 0.956), quantifying the ~4-fold offset above `y = x`.

Alt text: Two panels labelled A and B: (A) grouped bar chart with Wilson error bars showing canonical sensitivity fixed at 0.95 and unified non-canonical sensitivity between 0.27 and 0.59 across Deep FFN, MHCflurry 2.2.1, BigMHC, and MUNIS; (B) a log-log plot of median NetMHCpan versus MHCflurry percentile rank lying above the diagonal with guide lines at 2% and 8%.

**Figure S3.** Large-scale experimental affinity validation and exploratory TCGA immune-gene context. (A) ROC curves on 6,524 quantitative HLA-A\*02:01 IEDB peptides (3,438 binders ≤ 500 nM; 3,086 non-binders ≥ 5,000 nM): single-allele Deep FFN (AUC 0.942), per-allele A\*02:01 Deep FFN (AUC 0.945), and verified MHCflurry 2.2.1 (AUC 0.950). (B) Exploratory TCGA bulk-tumor `log2FC` heatmap across five cohorts (`n_mut ≥ 5`; 38 finite comparisons on consistent log2 scales; grey cells indicate missing CD8A in COADREAD; scale clipped at ±0.6, max `|log2FC| = 0.82`; all Benjamini–Hochberg adjusted p = 0.985).

Alt text: Two panels labelled A and B: (A) three receiver-operating-characteristic curves near the top-left corner for single-allele Deep FFN, per-allele Deep FFN, and MHCflurry 2.2.1 on 6,524 peptides; (B) a red-to-blue diverging heatmap of log2 fold-change across eight immune genes and five TCGA mutation–cancer cohorts with two grey cells for missing CD8A.

**Figure S4.** Population-scale recognition of verified mono-allelic mass-spectrometry-eluted ligands. Per-allele percentage of 25,601 unique unmodified 9-mer ligands (`Single allele present`, IEDB bulk archive) recognized by the MHCflurry-labeled per-allele Deep FFN (score ≥ 0.5) with Wilson 95% CIs, split by the unified canonical motif (blue, 97.7–100.0%) versus non-canonical motif (orange, 16.7–57.8%). Sample sizes (`n` total and `nc` non-canonical) are printed beneath each allele.

Alt text: Grouped bar chart with Wilson error bars across five HLA class I alleles comparing canonical (blue, 97.7 to 100.0%) and non-canonical (orange, 16.7 to 57.8%) recognition of verified mono-allelic mass-spectrometry-eluted ligands, with total and non-canonical sample sizes printed beneath each allele.

---

## Tables

**Table 1.** Overview of data sources, sample sizes, and roles in the study.

| Data source | Type / filtering | Size | Role |
|-------------|------------------|------|------|
| Synthetic 9-mer pool | Uniform random 20 amino acids | 100,000 | Core HLA-A\*02:01 label pool |
| Core balanced dataset | MHCflurry 2.2.1 percentile rank (SB/WB/NB) | 5,190 (4,671 train / 519 test) | Architecture, null, & encoding audit |
| Crystallographic PSSM pool | Separate uniform random 9-mer pool | 15,000 | Deterministic label-source control |
| Per-allele 5-allele pools | 50% anchor-biased + 50% random, MHCflurry 2.2.1 nM | 6,267–16,098 per allele | Per-allele & leak-free pan training |
| IEDB A\*02:01 epitope benchmark | 42 verified epitopes + 20 homopolymers + 20 IEDB neg | 42 pos + 40 neg | External A\*02:01 validation |
| Quantitative IEDB affinities | HLA-A\*02:01, ≤500 nM vs ≥5,000 nM | 6,524 (3,438 / 3,086) | Large-scale affinity ROC validation |
| Curated canonical 5-allele sets | Evidence-ranked IEDB positives + diverse negatives | (25 pos + 100 neg) × 5 | Multi-allele canonical benchmark |
| Curated non-canonical 5-allele sets | Top-25 PMID-ranked unmodified, unified motif + prot. neg | (25 pos + 100 neg) × 5 | Multi-allele non-canonical benchmark |
| Zero-contamination temporal holdout | Exhaustive IEDB min-year; 0% MHCflurry 2.2.0 in post-2022 | 1,000 pre-2021 + 812 post-2022 | Label-circularity & assay-drift audit |
| Verified mono-allelic MS ligands | IEDB `Single allele present`, unmodified 9-mers (54 allele–PMID sets) | 25,601 (1,125–10,494/allele) | Population-scale non-canonical frontier |
| Matched 4-predictor IEDB subset | Shared intersection across Deep FFN/MHCflurry/MUNIS/BigMHC (unified motif) | 4,027 canonical + 2,197 non-canonical | Threshold-aligned cross-predictor audit |
| Therapeutic proteins & mutations | 10 proteins (3,357 9-mers) + 16 p53/KRAS hotspots | 3,357 windows / 16 mutations | Translational scanning |
| Exploratory TCGA cohorts | cBioPortal bulk mRNA, `n_mut ≥ 5` (5 cohorts, 8 genes) | 38 finite comparisons | Exploratory immune-expression context |
| Independent comparators | NetMHCpan-4.1 web, 4.1b/4.2f standalone, MHCflurry 2.5.37, MUNIS, BigMHC | — | Cutpoint, BA/EL, & cross-objective audit |

**Table 2.** Classifier performance on the MHCflurry 2.2.1–labeled HLA-A\*02:01 test set (five-seed mean ± SD, n = 519).

| Model | Accuracy (%) | Peptide-level bootstrap 95% CI (%) | Parameters |
|-------|:------------:|:---------------------------:|:----------:|
| Deep FFN | **92.5 ± 1.0** | 90.7–94.2 | 152,823 |
| LSTM | 91.0 ± 0.8 | 88.9–93.0 | 23,939 |
| CNN | 90.8 ± 0.6 | 88.8–92.8 | 1,053,863 |
| FFN (Nielsen) | 89.8 ± 1.1 | 87.6–92.0 | 49,143 |
| ResNet (2-block) | 87.6 ± 1.3 | 85.4–89.7 | 53,059 |
| Random Forest | 78.7 ± 0.8 | 75.4–81.9 | — |
| MHCflurry 2.2.1 (labeler)<sup>†</sup> | 100.0 | — | — |
| NetMHCpan-4.1 (DTU web)<sup>†</sup> | 62.24 | — | — |
| NetMHCpan-4.1b (standalone BA / EL)<sup>†</sup> | 55.11 / 54.91 | — | — |

<sup>†</sup> Accuracy measures agreement with MHCflurry 2.2.1 test labels (158 NB, 181 WB, 180 SB). MHCflurry scores 100% as the labeler ceiling; NetMHCpan-4.1 web and standalone 4.1b disagreement quantifies cutpoint calibration and calibration-provenance sensitivity (§2.6).

**Table 3.** Deep FFN performance across label-source controls (five-seed mean ± SD, `ddof=1`).

| Label source | Accuracy (%) | Notes |
|--------------|:------------:|-------|
| MHCflurry 2.2.1 labels | 92.5 ± 1.0 | 5,190 peptides (4,671 train / 519 test), 5 seeds |
| Crystallographic PSSM | 82.6 ± 2.8 | Separate 15,000-peptide pool (1,152 balanced / 115 test), 5 seeds (CNN 84.7 ± 1.6%, RF 84.2 ± 1.1%) |
| Random (i.i.d. uniform) | 34.5 ± 1.7 | Chance-level null (expected 33.3%), 5 seeds |

**Table 4.** Unified five-fold stratified cross-validation accuracy across peptide-encoding strategies (n = 5,190; sample SD `ddof=1`).

| Encoding strategy | Dim | 5-fold CV accuracy (%) | Macro F1 | Paired t-test p vs BLOSUM62 |
|-------------------|:---:|:----------------------:|:--------:|:---------------------------:|
| BLOSUM62 (row-normalized) | 180 | **93.1 ± 0.6** | 0.932 | — |
| ESM-2 t12 per-position | 4,320 | 91.0 ± 0.6 | 0.911 | 0.002 |
| ESM-2 t12 per-position + L2 (1e-3) | 4,320 | 90.8 ± 1.4 | 0.908 | 0.024 |
| ESM-2 t33 (650M) per-position | 11,520 | 90.5 ± 0.7 | 0.906 | 0.001 |
| ESM-2 t6 per-position | 2,880 | 81.6 ± 0.7 | 0.817 | < 0.001 |
| ESM-2 t6 mean-pooled | 320 | 62.5 ± 0.8 | 0.623 | < 0.001 |

<sup>†</sup> Unadjusted two-sided paired fold-level t-tests across five CV folds (all five comparisons remain p ≤ 0.024 after Holm correction; note standard k-fold training-overlap caveat).

**Table 5.** Five-allele generalization on curated canonical and unified non-canonical benchmarks at fixed threshold 0.95 (25 positives + 100 negatives per allele).

| Allele | Canonical sens. (95% CI) | Canonical spec. (95% CI) | Non-canon. per-allele sens. (95% CI) | Non-canon. per-allele spec. | Downsampled pan sens. | Weighted pan 5-seed sens. (mean ± SD) | Weighted pan spec. |
|--------|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| HLA-A\*02:01 | 1.00 (0.87–1.00) | 0.96 (0.90–0.98) | 1.00 (0.87–1.00) | 0.95 | 1.00 | 1.000 ± 0.000 | 0.95 |
| HLA-A\*01:01 | 1.00 (0.87–1.00) | 0.98 (0.93–0.99) | 0.72 (0.52–0.86) | 0.97 | 0.84 | 0.760 ± 0.069 | 0.98 |
| HLA-A\*03:01 | 1.00 (0.87–1.00) | 0.96 (0.90–0.98) | 0.96 (0.80–0.99) | 0.97 | 0.64 | 0.912 ± 0.034 | 0.98 |
| HLA-B\*07:02 | 1.00 (0.87–1.00) | 0.99 (0.95–1.00) | 0.56 (0.37–0.73) | 0.98 | 0.68 | 0.744 ± 0.046 | 0.98 |
| HLA-B\*44:03 | 1.00 (0.87–1.00) | 0.98 (0.93–0.99) | 0.16 (0.06–0.35) | 0.99 | 0.28 | 0.296 ± 0.046 | 0.99 |

<sup>†</sup> All columns evaluated at the single pre-specified threshold `P(SB) + P(WB) ≥ 0.95` (Wilson 95% CIs). Weighted pan uses leak-free inverse-allele-frequency loss weighting applied strictly inside the training fold after stratified splitting.

**Table 6.** Zero-contamination temporal holdout at fixed threshold 0.95 (exact earliest IEDB year; 0% MHCflurry 2.2.0 corpus overlap in post-2022 unseen).

| Allele | pre-2021 sens. (hits/n; 95% CI) | post-2022 unseen sens. (hits/n; 95% CI) | Δ (pp) | Fisher p | MS share (pre / post) |
|--------|:---:|:---:|:---:|:---:|:---:|
| HLA-A\*02:01 | 0.730 (146/200; 0.665–0.787) | 0.625 (125/200; 0.556–0.689) | −10.5 | 0.032 | 160/200 vs 157/200 |
| HLA-A\*01:01 | 0.605 (121/200; 0.536–0.670) | 0.503 (97/193; 0.433–0.572) | −10.2 | 0.043 | 174/200 vs 173/193 |
| HLA-A\*03:01 | 0.815 (163/200; 0.755–0.863) | 0.790 (158/200; 0.728–0.841) | −2.5 | 0.616 | 130/200 vs 170/200 |
| HLA-B\*07:02 | 0.720 (144/200; 0.654–0.778) | 0.815 (163/200; 0.755–0.863) | +9.5 | 0.033 | 171/200 vs 185/200 |
| HLA-B\*44:03 | 0.955 (191/200; 0.917–0.976) | 0.316 (6/19; 0.154–0.540) | −63.9 | < 0.001 | 187/200 vs 3/19 |

<sup>†</sup> Unadjusted two-sided Fisher's exact test comparing pre-2021 versus post-2022 unseen bins; pre-2021 MHCflurry 2.2.0 corpus overlap was 61–81% (122–162/200), whereas post-2022 unseen overlap was strictly 0/812 (0.0%). Unified canonical-motif shares (pre-2021 vs post-2022 unseen): A\*02:01 63.5% vs 57.5%, A\*01:01 57.5% vs 44.6%, A\*03:01 85.5% vs 81.0%, B\*07:02 68.5% vs 75.5%, B\*44:03 94.5% vs 31.6%.

**Table 7.** External validation on the HLA-A\*02:01 IEDB benchmark (42 verified epitopes; unified binder probability `P(SB) + P(WB) ≥ 0.5`).

| Model / Metric | Sensitivity (42 pos; 95% CI) | Specificity (20 homopolymers; 95% CI) | Specificity (20 IEDB neg; 95% CI) | Precision / F1 / ROC AUC<sup>†</sup> |
|----------------|:---:|:---:|:---:|:---:|
| Deep FFN (single-allele) | 97.6% (41/42; 87.7–99.6%) | 75.0% (15/20; 53.1–88.8%) | 90.0% (18/20; 69.9–97.2%) | 89.1% (41/46) / 0.932 / 0.974 |
| NetMHCpan-4.1b (BA_Rank < 2%) | 85.7% (36/42; 72.2–93.3%) | 90.0% (18/20; 69.9–97.2%) | 100.0% (20/20; 83.9–100.0%) | — |
| NetMHCpan-4.1b (EL_Rank < 2%) | 90.5% (38/42; 77.9–96.2%) | 95.0% (19/20; 76.4–99.1%) | 100.0% (20/20; 83.9–100.0%) | — |
| Anchor rule (narrow p2/p9) | 78.6% (33/42; 64.1–88.3%) | 90.0% (18/20; 69.9–97.2%) | — | — |

<sup>†</sup> Precision, F1, and ROC AUC computed on the 42 positives versus 20 homopolymers using the unified `P(SB) + P(WB)` score; exact McNemar vs Deep FFN on the 42 positives gave p = 0.063 (BA_Rank) and p = 0.250 (EL_Rank).

**Table 8.** Binder-altering cancer hotspot mutation events on HLA-A\*02:01 (`|ΔS| ≥ 0.20`, excluding `NB → NB` pairs).

| Mutation | WT peptide | Mutant peptide | Class transition | Effect | ΔS<sup>†</sup> |
|----------|------------|----------------|------------------|--------|-----:|
| KRAS G12V | YKLVVVGAG | YKLVVVGAV | NB → WB | CREATED | +0.50 |
| p53 R248W | MNRRPILTI | MNWRPILTI | NB → WB | CREATED | +0.43 |
| p53 R249S | NRRPILTII | NRSPILTII | NB → WB | CREATED | +0.30 |
| KRAS G12V | LVVVGAGGV | LVVVGAVGV | WB → SB | ENHANCED | +0.30 |
| KRAS G12D | LVVVGAGGV | LVVVGADGV | WB → SB | ENHANCED | +0.23 |
| KRAS G12C | LVVVGAGGV | LVVVGACGV | WB → SB | ENHANCED | +0.23 |
| KRAS G13D | GVGKSALTI | DVGKSALTI | WB → NB | DESTROYED | −0.35 |

<sup>†</sup> `S = P(SB) + 0.5·P(WB)` is the ordinal binding score; all 13 non-unchanged raw mutation windows (including `KRAS A146T`, `GIPFIETSA → GIPFIETST`, `NB → NB`, `ΔS = −0.23`) are provided in Supplementary Data (`mutation_scan_results.csv`).
