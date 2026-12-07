# The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization

**Authors**: Xiaopeng Zhuang (庄晓鹏)<sup>2</sup>, Yunshi Huang (黄云石)<sup>1</sup>, Weisheng Chen (陈威盛)<sup>2</sup>, Yiqi Cai (蔡一奇)<sup>2</sup>, Zhuxian Zhou (周珠贤)<sup>3</sup>\*, Zhuha Zhou (周珠哈)<sup>2</sup>\*

**Word count**: ~5,500 (main text) | **Tables**: 8 (+ S1) | **Figures**: 6 (+ S1–S4)

**Running head**: Non-canonical frontier of peptide-MHC-I binding

**Keywords**: peptide-MHC; binding prediction; benchmark; immunoinformatics; HLA

**Affiliations**:  
<sup>1</sup> Department of General Surgery, The First Affiliated Hospital of Wenzhou Medical University, Wenzhou, China  
<sup>2</sup> Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, 325000 Wenzhou, Zhejiang, China  
<sup>3</sup> Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, China  
<sup>*</sup> Corresponding authors: Zhuxian Zhou (周珠贤), zhouzx@zju.edu.cn, ORCID: 0000-0002-7104-9915; Zhuha Zhou (周珠哈), zhouzhuha@wmu.edu.cn, ORCID: 0009-0005-1818-4789

**ORCIDs**: Yunshi Huang 0009-0009-8852-1479; Weisheng Chen 0000-0002-5367-9446; Yiqi Cai 0000-0002-4014-6544; Xiaopeng Zhuang 0009-0003-4289-0734; Zhuxian Zhou 0000-0002-7104-9915; Zhuha Zhou 0009-0005-1818-4789.  

---

## Abstract

Peptide-MHC-I binding predictors are routinely trained on computationally labelled data, so benchmark accuracy can reproduce a labeler's decision boundary rather than true binding. We present a controlled benchmark of six classifiers, apply a top-performing one (the Deep FFN) across five HLA class I alleles, and trace how benchmark composition manufactures false conclusions. Non-canonical binding — peptides that violate canonical anchor rules — is recovered by the trained models on curated benchmark epitopes (sensitivity 0.88–1.0), which a zero-parameter anchor rule misses; at population scale, across 67,646 mass-spectrometry-eluted ligands, the same models recognise only 34–85% of non-canonical ligands, marking this as the task's genuinely hard edge. A temporal holdout bounds label circularity — on HLA-A\*02:01 epitopes published after the labeler's training cutoff, sensitivity falls from 0.915 to 0.81, still far above chance, consistent with partial rather than complete generalisation. Two high-fidelity predictors that rank peptides almost identically (Spearman ρ = 0.96) nevertheless agree on three-class hard labels for only 62% of peptides under a class-balanced prior (96% under the natural prior); at the standard 2% cutpoint their binary agreement is 73.4%, reflecting a ~4-fold percentile-cutpoint offset that largely vanishes on alignment. A benchmark-hygiene checklist distils these countermeasures. Code, models, and data are available at github.com/woodhaha/peptide-mhc-benchmark.

## Author summary

Predicting which peptides bind to MHC class I molecules — the first step in T-cell immune recognition — underpins cancer-vaccine and immunotherapy design. Many machine-learning tools now make these predictions, but it is hard to tell whether a tool's reported accuracy reflects genuine biological insight or merely the quirks of how it was trained and evaluated. We benchmarked six classifiers, applied a top-performing one (the Deep FFN) across five common HLA class I alleles, and audited the benchmark itself. Three findings emerged. First, the genuinely difficult frontier is non-canonical binding — peptides that violate the classic anchor-position rules. Simple motif rules miss them entirely; the trained model recovers curated non-canonical epitopes, yet at population scale (67,646 eluted ligands) it still misses 15–66% of them. Second, part of a benchmark's apparent accuracy can be label circularity: on epitopes published after the labeler's training cutoff, sensitivity drops roughly ten points, though it remains far above chance, consistent with the model generalising rather than purely memorising. Third, benchmark scores are highly sensitive to where the "binder" threshold is drawn — two leading predictors with near-identical rankings give the same hard label to only 62% of peptides under a class-balanced prior (96% under the natural prior). We distil these lessons into a reusable benchmark-hygiene checklist so that others can avoid reporting evaluation artifacts as biological findings.

---

## 1 Introduction

MHC class I molecules present 8–11-mer peptides to CD8+ T cells, and accurate prediction of peptide–MHC-I binding underpins epitope discovery for vaccine design and cancer immunotherapy (Falk et al., 1991; Lundegaard et al., 2011). For HLA-A\*02:01 — the most prevalent class I allele globally — binding is dominated by two primary anchor positions: position 2 (p2, hydrophobic: Leu/Met/Ile/Val) and position 9 (p9, C-terminal, Val/Leu preferred) (Ruppert et al., 1993; Rammensee et al., 1995). Computational predictors have evolved from position-specific scoring matrices to neural networks and pan-specific tools such as NetMHCpan (Reynisson et al., 2020), MHCflurry (O'Donnell et al., 2020), BigMHC (Albert et al., 2023), and MUNIS (Wohlwend et al., 2025), increasingly using protein language model embeddings (Rives et al., 2021).

Several gaps remain. First, the hardest problem in peptide-MHC-I prediction is arguably **non-canonical binding** — peptides that violate the canonical anchor-position rules — for which current predictors remain under-powered, and whose behaviour across alleles has not been systematically quantified. Second, the impact of **training-label provenance** is seldom measured: because >55% of IEDB entries are computationally rather than experimentally labelled (Preibisch et al., 2026), a predictor's apparent accuracy can track the decision boundary of whichever labeler trained it rather than true binding, a circularity that is rarely separated from genuine generalization. Third, **cutpoint sensitivity** means two labelers that agree on peptide ranking may still disagree on hard labels wherever their percentile thresholds differ. General guidance on avoiding data leakage (Bernett et al., 2024) has not been instantiated as a peptide-MHC-specific set of tripwires, and head-to-head architecture comparisons under fully controlled conditions are uncommon. Recent large-scale evaluations benchmark many peptide-HLA predictors at breadth — 17 tools across 44 alleles (Wang et al., 2026) — yet such horizontal comparisons rarely audit the benchmark itself: whether label provenance, cutpoint placement, or temporal leakage between training and evaluation data distorts the rankings they report. Controlled, hygiene-focused comparisons that isolate these artifacts remain rare.

To isolate the effects of architecture choice, label quality, and encoding, we present a controlled benchmark on HLA-A\*02:01, generalise a top-performing classifier (the Deep FFN) across five common HLA class I alleles, confirm that random labels fall to chance, evaluate ESM-2 embeddings against BLOSUM62, and characterise the non-canonical binding frontier with a zero-parameter anchor-rule baseline. We quantify label circularity with a temporal holdout — epitopes published after the labeler's training cutoff — and quantify cutpoint sensitivity against an independent state-of-the-art predictor. We report this as a benchmark following established benchmark-reporting criteria (Peters et al., 2018).

## 2 Methods

**Table 1.** Overview of data sources and their role in the study.

| Source | Type | Size | Role |
|--------|------|------|------|
| Synthetic 9-mer pool | Random peptides (uniform 20 amino acids) | 100,000 | Training data |
| MHCflurry 2.2.1 labels | Computational (percentile rank vs HLA-A\*02:01) | 5,190 (balanced) | Training labels |
| IEDB verified epitopes | Experimental (binding/T-cell assay) | 42 positive + 20 negative | Held-out validation |
| IEDB binding affinities | Experimental (IC50, direct binding) | 6,524 | Independent validation |
| NetMHCpan-4.1b | Independent predictor (DTU standalone) | — | State-of-the-art comparator |
| MUNIS / BigMHC | Presentation predictors | — | Cross-objective comparison |
| Per-allele IEDB benchmarks | Curated, evidence-ranked epitopes | 25 × 5 alleles | Multi-allele generalization |
| Temporal IEDB positives | Experimental, binned by publication date | ≤200 per bin × 2 bins × 5 alleles | Label-circularity control |

### 2.1 Training data and labels

100,000 random 9-mer peptides were generated by uniform sampling of the 20 standard amino acids (Table 1). Each was labelled with MHCflurry 2.2.1 against HLA-A\*02:01 and assigned to Strong Binder (SB, percentile rank <0.5%), Weak Binder (WB, 0.5%≤rank<2.0%), or Non-Binder (NB, rank ≥2.0%) following the netMHCpan convention (Reynisson et al., 2020); "percentile rank" is MHCflurry's affinity percentile (`prediction_percentile` from Class1AffinityPredictor), not its presentation score. The resulting distribution (1.7% SB, 5.1% WB, 93.2% NB) was balanced by downsampling to 1,730 per class (n=5,190), partitioned 90/10 into training (n=4,671) and held-out test (n=519) sets with stratified sampling (seed 42). Two comparator labelling strategies were implemented: a PSSM encoding crystallographic A\*02:01 anchor preferences, and random synthetic labels as a baseline control. A held-out benchmark of 42 experimentally validated IEDB epitopes (HLA-A\*02:01-restricted, with positive binding/T-cell assay evidence, re-verified against the IEDB on 2026-10-23) was curated from the IEDB (query-api.iedb.org); the 20 negative controls are synthetic single-residue homopolymers (one unique amino acid each, covering all 20 standard residues), not IEDB entries; label-corpus overlap was determined by sequence-identity match against the IEDB entries in MHCflurry's training corpus.

### 2.2 Peptide encoding

Each 9-mer was encoded with the BLOSUM62 matrix (Henikoff and Henikoff, 1992), min–max normalized, producing a 9×20 matrix flattened to 180 dimensions for fully connected networks. ESM-2 embeddings (Lin et al., 2023) were extracted at t6 (2,880-dim per-peptide; 320 per position × 9) and t12 (4,320-dim; 480 per position × 9) depths — the two smallest ESM-2 checkpoints (8M and 35M parameters); a mean-pooled t6 variant (320-dim) served as an ablation control destroying positional information.

### 2.3 Model architectures

Six classifiers were implemented: (i) FFN (Nielsen et al., 2003): 180→180→90→3, 49K params; (ii) Deep FFN: 180→360→180→90→45→3 with batch normalisation and dropout, 152K params; (iii) CNN: Conv2D(32,3×3) + FFN body, 1.05M params; (iv) LSTM(64)→dense(32)→3, 24K params; (v) ResNet-style stem + 3 residual blocks, 325K params; (vi) Random Forest (100 trees). For ESM-2 embeddings an FFN classifier with a 256→128→64 stack was trained. All networks used cross-entropy loss with Adam or RMSprop (lr 0.001), 150 epochs, batch size 50, 20% internal validation split, early stopping (patience 10), and learning-rate reduction on plateau. Five-fold stratified cross-validation was performed for the FFN. The held-out test set (519 peptides) was disjoint from training and used for all reported metrics. All models were trained and evaluated on a single CPU (TensorFlow 2.x on native Windows, without GPU acceleration); confidence intervals are reported wherever sample sizes permit. Unless otherwise stated, a peptide is classified as a binder when the summed strong- plus weak-binder probability P(SB)+P(WB) exceeds 0.5; the 0.95 threshold used in the multi-allele and temporal analyses is a stricter cut on this same summed probability.

### 2.4 Protein scanning, mutation analysis, and structure

Ten therapeutically relevant proteins (MART-1, gp100, tyrosinase, NY-ESO-1, WT1, p53, KRAS, influenza M1, CMV pp65, SARS-CoV-2 spike RBD) were scanned with a sliding 9-mer window (stride 1; 3,357 windows). Sixteen recurrent hotspot mutations (7 p53, 9 KRAS) were analyzed by comparing wild-type and mutant binding scores; mutations were classified as Created/Enhanced/Destroyed/Unchanged. The KRAS G12V neoepitope YKLVVVGAV carries a non-canonical lysine at P2. To test whether these neoepitope-creating mutations associate with altered immune infiltration in real tumours, we compared HLA-A/B/C, B2M, TAP1/2 and CD8A/B expression between mutant and wild-type tumours in TCGA via cBioPortal, for p53 R248W (SKCM, COADREAD, ESCA) and KRAS G12V (PAAD, LUAD, COADREAD). Expression of HLA-A/B/C, B2M, TAP1/2, and CD8A/B was compared between mutant and wild-type tumours per gene per cohort with a two-sided Wilcoxon rank-sum test, and p-values were corrected across all gene–cohort comparisons by the Benjamini–Hochberg procedure (44 gene–cohort comparisons with finite log2FC, of 48 possible; four were excluded for missing or insufficient data).

### 2.5 Feature extraction

Learned features were extracted from the penultimate dense layer via truncated models. Hierarchical clustering (Ward's method, Euclidean distance) was applied to representations of top epitope candidates; feature–binding-score correlation was assessed by Pearson's r with a 1,000-iteration permutation test to control for chance correlations. t-SNE visualisation of the 45-dimensional penultimate layer was used to inspect class separation, and integrated gradients identified position-specific anchor contributions.

### 2.6 Multi-allele and pan-specific models

For the five-allele extension (§3.4), a Deep FFN with the same BLOSUM62 architecture was trained separately per allele on 50,000 uniformly random 9-mers, labelled with MHCflurry 2.2.1 affinity (Strong Binder ≤50 nM; Weak Binder 50–500 nM; Non-Binder >500 nM) and balanced by downsampling to the smallest class. Each per-allele benchmark comprised 25 evidence-ranked, mass-spectrometry-validated IEDB epitopes plus ~100 diverse negative peptides (random 9-mers, protein-scan windows, and single-residue homopolymers; fixed seed 42). Per-allele anchor motifs (p2/p3 and p9 residue sets, listed in §3.4) partition the MS-eluted ligand sets into canonical and non-canonical groups. A pan-specific variant appended a 5-bit allele one-hot vector to the 180-dimensional BLOSUM62 input (185-dim total); its initial non-canonical collapse was reversed by rebalancing the training data (§3.4).

## 3 Results

The results are organised to isolate the failure mode of interest. Sections 3.1–3.3 vary the three variables that could confound a benchmark — architecture, label source, and encoding — and show that each has only a small effect at this data scale. This controlled setup is what allows §3.6 to attribute the large label-agreement gap between two high-fidelity predictors to percentile-cutpoint placement rather than to architecture choice, label quality, or feature encoding.

### 3.1 Training data and architecture comparison

MHCflurry labelling of 100,000 random 9-mers yielded 1.7% SB, 5.1% WB, 93.2% NB; after balancing, 5,190 peptides (1,730/class). Across five training seeds, the CNN achieved the highest accuracy (91.5% ± 0.8%; Table 2, Figure 1A), modestly ahead of the Deep FFN (90.6% ± 1.2%), the FFN (89.8% ± 1.1%), and the LSTM (89.7% ± 0.9%) — the top four architectures within ~2 percentage points, a range within the combined seed-plus-binomial uncertainty (n=519; 95% CI CNN [0.886, 0.943] vs Deep FFN [0.872, 0.940]); paired McNemar tests on the fixed test set confirm the top four are not significantly different (all pairwise p ≥ 0.65; underpowered for differences below ~2%) — while ResNet (87.6% ± 1.8%) and Random Forest (79.7% ± 0.4%) were clearly worse. Because no significant difference was detected among the top four architectures (all pairwise McNemar p ≥ 0.65; underpowered), we used the Deep FFN as the reference workhorse for all downstream analyses; its numerical gap to the CNN (90.6% vs 91.5%) was within seed-to-seed variability. Two external predictors frame this comparison (Table 2): MHCflurry 2.2.1 itself scores 100% on the labels it produced — an expected ceiling, not evidence of superiority — while the independent state-of-the-art predictor NetMHCpan-4.1, which was not trained on these labels, agrees with them on only 62.24% (323/519). The 8.5-point gap between the labeler (100%) and the best finite-sample approximation (91.5% for the CNN) is approximation error from finite samples; the far larger ~29-point gap to NetMHCpan (62.24%) reflects primarily cutpoint placement rather than label fidelity (see §3.6 and Discussion). The WB class was consistently the most difficult (F1 0.702–0.882; Table S1); for the Deep FFN, per-class F1 was NB 0.96, WB 0.87, SB 0.90 (Figure 1C), with the weak-binder class limited primarily by precision (0.85).

**Table S1.** Per-class F1 across architectures (single-seed, representative).

| Model | NB F1 | WB F1 | SB F1 |
|-------|:-----:|:-----:|:-----:|
| CNN | 0.968 | 0.872 | 0.902 |
| Deep FFN | 0.962 | 0.873 | 0.900 |
| FFN (Nielsen) | 0.968 | 0.866 | 0.886 |
| LSTM | 0.965 | 0.872 | 0.904 |
| ResNet | 0.964 | 0.882 | 0.903 |
| Random Forest | 0.925 | 0.702 | 0.775 |

† Weak-binder (WB) F1 is consistently the lowest class, limited primarily by precision (0.84–0.88), reflecting the model's difficulty separating the intermediate binder class.

These class-balanced accuracies overstate real-world utility: under the uniform-random-peptide prior (1.7% SB, 5.1% WB, 93.2% NB), a trivial always-non-binder classifier reaches 93.2% accuracy, above every model's balanced accuracy, so natural-prior precision/PPV should be reported (Box 1, item 4).

**Table 2.** Model performance on the MHCflurry-labelled test set (mean ± SD across five training seeds, n=519).

| Model | Accuracy (%) | Parameters |
|-------|:-----------:|:----------:|
| CNN | **91.5 ± 0.8** | 1,053,863 |
| Deep FFN | 90.6 ± 1.2 | 152,823 |
| FFN (Nielsen) | 89.8 ± 1.1 | 49,143 |
| LSTM | 89.7 ± 0.9 | 23,939 |
| ResNet | 87.6 ± 1.8 | 324,931 |
| Random Forest | 79.7 ± 0.4 | -- |
| MHCflurry 2.2.1 (labeler) | 100 | — |
| NetMHCpan-4.1 (independent SOTA) | 62.24 | — |

† Accuracy is agreement with the MHCflurry test labels (n=519). MHCflurry scores 100% because it produced the labels — an expected ceiling, not evidence of superiority. NetMHCpan-4.1, which was not trained on these labels, agrees with them on only 62.24%, quantifying cutpoint sensitivity (see Discussion).

The modest spread among the top four architectures reflects the positional nature of peptide–MHC binding: anchor positions p2/p9 dominate, so architectures that preserve positional information perform comparably. ResNet and the Random Forest were clearly worse, consistent with the absence of translation invariance in a 9×20 encoding and, for the Random Forest, the high dimensionality of the BLOSUM62 encoding.

### 3.2 Label-source controls

Label source, not architecture, sets the practical ceiling of what a model can learn (Table 3, Figure 1B). Training on MHCflurry labels reached 90.6% accuracy, whereas a deterministic PSSM label source reached 82.6% (on a separate 15,000-peptide pool, so not a clean head-to-head comparison) and an i.i.d. random-label null fell to chance (34.5 ± 1.7%, close to the 33.3% expected for three balanced classes; every architecture collapsed to 32–35% on random labels, Figure S1B). The random-label result confirms the models learn genuine signal rather than noise; the PSSM–MHCflurry gap, though confounded by pool size, suggests MHCflurry's labels are at least as learnable as a hand-crafted scoring matrix.

**Table 3.** Deep FFN performance across label sources (accuracy, mean ± SD across five seeds where noted).

| Label source | Accuracy (%) | Notes |
|-------------|:-----------:|-------|
| DFFN on MHCflurry labels | 90.6 ± 1.2 | 5,190 peptides, 5 seeds |
| PSSM (biophysics) | 82.6 | separate 15,000-peptide pool, single seed |
| Random (i.i.d.) | 34.5 ± 1.7 | chance-level null, 5 seeds |

### 3.3 Encoding

On the Deep FFN (the architecture used for the encoding comparisons), BLOSUM62 generalized stably under cross-validation (92.1 ± 0.4%; per-fold 92.0/92.6/91.7/92.4/91.8%). ESM-2 t6 per-position embeddings scored 93.3% on a single split but collapsed to 82.2 ± 1.0% under CV — the 2,880-dimensional features overfit the 4,671-sample training set (Table 4, Figure 1D). Mean-pooled t6 embeddings collapsed to 65.9%, confirming that positional information is essential. The t12 variant (4,320-dim) overfit less severely (90.9–91.5%), outperforming t6 under CV though still below BLOSUM62. The single-split 93.3% result reflects a favourable partition rather than a genuine encoding advantage at this training scale. ESM-2's representational advantage materialises only at large scale: the 650M checkpoint (11,520-dim per-peptide) reached 92.4 ± 0.5% under CV, matching BLOSUM62 (92.1 ± 0.4%) but at 64× the input dimensionality. At the data scale typical of single-allele studies, compact biologically motivated encodings such as BLOSUM62 remain the more cost-effective choice, while the small ESM-2 checkpoints overfit.

**Table 4.** Classification accuracy by encoding strategy.

| Encoding | Dim | Accuracy (%) | Notes |
|----------|:---:|:-----------:|-------|
| BLOSUM62 | 180 | 92.1 ± 0.4 (CV) | Stable CV generalisation |
| ESM-2 t6 mean pool | 320 | 65.9 | Positional info destroyed |
| ESM-2 t12 per-pos | 4,320 | 90.9 | Overfitting |
| ESM-2 t12 + L2 | 4,320 | 91.5 | Partially mitigated |
| ESM-2 t6 per-pos | 2,880 | 93.3 (82.2 ± 1.0 CV) | Single-split optimistic |
| ESM-2 t33 (650M) per-pos | 11,520 | 92.4 ± 0.5 (CV) | Matches BLOSUM62 at 64× dim |

### 3.4 Multi-allele generalization and non-canonical robustness

The Deep FFN + BLOSUM62 recipe generalises across five common HLA class I alleles (A\*02:01, A\*01:01, A\*03:01, B\*07:02, B\*44:03). On curated per-allele benchmarks of 25 evidence-ranked, mass-spectrometry-validated epitopes plus 100 negatives, all five per-allele models recover every canonical binder (sensitivity 25/25) with specificity 0.97–0.99 (F1 0.94–0.98; Table 5, Figure 2A). Because this canonical sensitivity is partly circular (the per-allele models are trained on uniformly random 9-mers whose MHCflurry-derived affinity labels themselves encode the canonical motif), we also tested the models against IEDB positives that violate each allele's canonical anchor motif (25 per allele, frozen 2026-11-24). The per-allele canonical anchor motifs are A\*02:01 p2∈{L,M,I,V,A,T}/p9∈{L,V,I,M}; A\*01:01 p3∈{D,E}/p9∈{Y,F}; A\*03:01 p2∈{L,V,I,M}/p9∈{K,R}; B\*07:02 p2∈{P}/p9∈{L,I,M,F}; and B\*44:03 p2∈{E,D}/p9∈{F,W,Y,L}. Per-allele models retain 0.88–1.0 sensitivity on these non-canonical binders (Table 5, Figure 2B), consistent with — but not excluding — indirect memorisation via the MHCflurry labeler (see Limitations). A pan-specific model (allele encoded as a one-hot input) initially collapsed on non-canonical binders (sensitivity 0.56–0.76), but a rebalanced pan model recovers parity with the per-allele models across five seeds (mean 0.86–1.0; Table 5, Figure S1A) — the collapse was a training-composition artifact rather than an inherent limitation of pan architectures, and is itself a further instance of benchmark composition manufacturing a false conclusion.

**Table 5.** Multi-allele generalization (25 epitopes + 100 negatives per allele).

| Allele | Canonical sens. | Canonical spec. | Non-canonical sens. (per-allele) | Rebalanced pan sens. (5-seed mean) |
|--------|:---:|:---:|:---:|:---:|
| HLA-A\*02:01 | 1.0 | 0.97 | 0.96 | 0.97 |
| HLA-A\*01:01 | 1.0 | 0.99 | 0.88 | 0.86 |
| HLA-A\*03:01 | 1.0 | 0.97 | 1.0 | 1.0 |
| HLA-B\*07:02 | 1.0 | 0.97 | 0.96 | 0.97 |
| HLA-B\*44:03 | 1.0 | 0.99 | 0.96 | 1.0 |

† Non-canonical sensitivity is at a fixed threshold of 0.95 on 25 non-canonical binders per allele (frozen IEDB query, 2026-11-24). Canonical sensitivity is 1.0 (25/25) at every {0.90, 0.95, 0.97, 0.99} grid threshold, so it is threshold-independent; canonical specificity (and the F1 quoted in the text) is taken at the per-allele grid threshold that maximises F1 — a slightly optimistic choice, since a fixed 0.95 would change specificity by at most a few points.

To quantify this non-canonical shortfall at population scale rather than on a 25-epitope sample, we scored each allele's own per-allele MHCflurry-labelled Deep FFN against 67,646 unique 9-mer ligands eluted by mass spectrometry from mono-allelic cell lines and deposited in the IEDB (4,392–37,107 per allele; frozen 2026-11-26). These ligands are experimentally presented and therefore lie outside the model's synthetic, MHCflurry-labelled training set, so this probe is only partly independent of the label circularity quantified below, because MHCflurry's training data are drawn from the IEDB, including MS-elution-derived entries. We report the recognition rate — the fraction of eluted ligands scoring above the 0.5 binder threshold used throughout — as a sensitivity read-out rather than a full ROC, because a matched negative set of experimentally confirmed non-presented 9-mers does not exist at this scale. Across all five alleles the model recognised 92–100% of ligands carrying the canonical anchor motif but only 34–85% of ligands violating it (Figure S4; Wilson 95% CIs ±0.4–1.4% at these sample sizes), with the largest deficit on HLA-A\*02:01 (94.6% versus 34.1%). This deficit is robust to the operating threshold: across 0.30–0.95 the non-canonical recognition rate shifts only from 35% to 29% on A\*02:01 and from 86% to 78% on A\*03:01, while canonical recognition stays 92–100%, so the gap is not an artifact of the 0.5 cutpoint. The gap is allele-dependent: A\*02:01 and A\*01:01 miss roughly six-in-ten experimentally presented non-canonical peptides, whereas A\*03:01, B\*07:02 and B\*44:03 show a more modest ~15-point deficit. The non-canonical frontier is therefore a population-scale property of these trained models' recognition, not a curatorial artifact of the small benchmark.

### 3.5 Temporal holdout: separating generalization from label circularity

To separate genuine generalization from label circularity, we scored the per-allele models on IEDB positives published after the labeler's training cutoff (assumed to be ~2021 for MHCflurry 2.x). On HLA-A\*02:01, sensitivity at a fixed 0.95 threshold falls from 0.915 on pre-2021 epitopes to 0.81 on post-2022 epitopes unseen by the labeler (Table 6, Figure 2C) — a ~10-point gap that bounds the in-corpus inflation of the 42-epitope benchmark reported below, while remaining far above chance. The gap is allele-dependent: A\*03:01 shows no drop (0.905 vs 0.905), while B\*07:02 and A\*01:01 score higher on post-2022 epitopes (0.895→0.97 and 0.755→0.875). Because only one of five alleles shows a drop, the temporal gap cannot be attributed to label circularity alone and may instead reflect assay- or curation-drift between the two time bins. B\*44:03 nominally falls from 0.995 to 0.40, but that post-2022 group contains only 5 epitopes whereas every other group contains 200; the bar is therefore shown hatched without an interval in Figure 2C and is not interpreted as a drop — it is the same small-denominator artifact the rest of this audit is about.

**Table 6.** Temporal holdout — sensitivity at a fixed 0.95 threshold on pre-2021 (in-corpus) vs post-2022 (unseen) IEDB positives.

| Allele | pre-2021 sens. | post-2022 sens. | n (post-2022) |
|--------|:---:|:---:|:---:|
| HLA-A\*02:01 | 0.915 | 0.81 | 200 |
| HLA-A\*01:01 | 0.755 | 0.875 | 200 |
| HLA-A\*03:01 | 0.905 | 0.905 | 200 |
| HLA-B\*07:02 | 0.895 | 0.97 | 200 |
| HLA-B\*44:03 | 0.995 | 0.40 | 5 |

### 3.6 Benchmark validation and translation

The Deep FFN achieved 97.6% sensitivity (41/42; Wilson 95% CI 87.7–99.6%), 75.0% specificity (15/20; Clopper–Pearson 95% CI 50.9–91.3%), ROC AUC 0.970 against the 42 IEDB positives and 20 single-residue homopolymer negatives — an easy, spectrum-biased negative set that overstates discrimination (Table 8, Figure 3). Of the original 49 A\*02:01-restricted epitopes, one (`ILRGSVAHK`) was removed on re-curation for allele mis-attribution (HLA-A\*03:01, previously mis-attributed to B\*08:01), leaving 48. IEDB re-verification (query-api.iedb.org, accessed 2026-10-23) then excluded six further peptides lacking A\*02:01 restriction — `LLFDRFENL` and `LLHHAFDSL` (no IEDB records), `YVKQNTLKL` (HLA-B\*07:02), `QYDPVAALF` and `CMTWNQMNL` (HLA-A\*24:02), and `VIYQYMDDL` (no positive A\*02:01 record) — giving the final 42-epitope benchmark. The single remaining false negative, `TLGIVCPIC` (HPV16 E7), carries a non-canonical p9 anchor (C). An independent predictor, NetMHCpan-4.1b (DTU standalone, run locally), achieved 85.7% sensitivity (36/42 by binding-affinity rank <2%; the eluted-ligand rank gives 38/42 = 90.5%; Wilson 95% CI 72.1–93.3% for the 36/42 figure) on the corrected 42-epitope set, statistically indistinguishable from the Deep FFN (41/42 = 97.6%; exact McNemar p = 0.0625, five discordant pairs) — though with only five discordant pairs this comparison is underpowered and does not detect a difference; a non-inferiority claim would require a pre-specified margin. NetMHCpan's pan-specific training on MS-elution-based labels makes this an indicative rather than clean comparison; the more direct evidence of cutpoint sensitivity is the 62.24% label agreement (323/519 test peptides) reported in the Discussion. To contextualise the benchmark, we include a zero-parameter anchor-checker baseline (a rule classifying any 9-mer as a binder iff p2∈{L,M,I,V} and p9∈{V,L} — the primary A\*02:01 anchors, narrower than the extended motif used in §3.4): it achieves sensitivity 0.786 (33/42) and specificity 0.900 (18/20), below the trained model (0.976), because nine genuine binders carry non-canonical p2/p9 anchors. The trained model recovers eight of these nine (Clopper–Pearson 95% CI 51.8–99.7%; Figure S1C) — the single residual miss, `TLGIVCPIC` (p9 = C), defines the hard non-canonical tail — suggesting — on a sample of only nine peptides, too small for strong inference — that part of the informative signal may lie beyond the anchor motif. The five false positives were single-residue homopolymers, four with canonical anchors (M/I/V/L) and one (poly-F) with non-canonical anchors — biologically implausible binders whose low sequence complexity the classifier fails to penalise. A domain-knowledge filter (≤2 unique amino acids → non-binder) removed all five, but we report 75.0% as the primary, unfiltered specificity to avoid post-hoc inflation. As a secondary negative set, 20 experimentally measured A\*02:01 negatives (IEDB qualitative_measure = Negative) yielded 90.0% specificity (18/20), confirming that the homopolymer set is a conservative lower bound on realistic specificity. To characterise the labels independently of the labeler's own decision boundary, we additionally scored the Deep FFN against a large label-independent set of experimentally measured affinities (IEDB binding-affinity corpus, accessed 2026-08-02) — 3,438 unique 9-mers with measured IC50 <500 nM and 3,086 with IC50 >5,000 nM (the 500–5,000 nM grey zone was excluded to yield unambiguous binders and non-binders), restricted to direct binding assays (competitive fluorescence/radioactivity) and excluding MS-elution-derived, predictor-dependent entries. The MHCflurry-trained Deep FFN recognised 94.4% of the experimental binders and rejected 74.5% of the non-binders (threshold 0.5; ROC AUC 0.942; Figure S3A); the rebalanced per-allele model reached 89.8% sensitivity and 89.1% specificity (AUC 0.945). To characterise the labelers directly, we scored MHCflurry 2.2.1 itself on the 6,524 affinities (AUC 0.950) alongside NetMHCpan-4.1b (0.937 EL-rank, 0.960 BA-rank) — both high, though 91.6% of these peptides appear in MHCflurry's training corpus, so these values are largely in-corpus. The two predictors also rank peptides almost identically (Spearman ρ = 0.96), yet their hard labels agree on only 62.24% of the 519 test peptides (Cohen's κ = 0.44). The disagreement is asymmetric — NetMHCpan downgrades MHCflurry's weak binders to non-binders (73% of WB) and strong to weak (30%) — and largely vanishes under the natural class prior (96% agreement, versus a 93.2% majority-class baseline), localising the 62% figure to the balanced prior rather than label definition or fidelity. To quantify this cutpoint sensitivity, we varied the percentile-rank threshold and recomputed the two predictors' binary binder agreement (Figure 4). Agreement is non-monotonic, dipping to 73.4% at the standard 2% threshold, where MHCflurry calls 69.6% of the balanced test set binders versus 43.0% for NetMHCpan. The two rank distributions are offset roughly four-fold — MHCflurry's top-2% threshold corresponds to NetMHCpan's top-8% (Figure S2B) — and aligning the cutpoints recovers 96.1% agreement. The predictors thus share predictive skill but differ in calibration (where the binder threshold is drawn), a decoupling recently formalised as a 'free knob' in threshold-based evaluation (Munim et al., 2026). These two effects are independent: the 62% three-class agreement reflects the balanced prior, whereas the 73% binary agreement at 2% reflects the cutpoint offset; correcting either effect separately restores ~96% agreement. This pattern generalises across objectives (Figure 5A): two presentation predictors — MUNIS and BigMHC, which add antigen processing to binding — correlate with each other at ρ = 0.90 but with the two binding predictors at only |ρ| ≈ 0.72–0.78, below the binding predictors' mutual 0.96. Cutpoint sensitivity is therefore specific to predictors sharing a binding-affinity objective, while cross-objective disagreement reflects a genuinely different task. Protein scanning of 10 proteins (3,357 9-mer windows) recovered all ten in-scope known epitopes (100%; Figure 6), including immunodominant `GILGFVFTL` (M1), `NLVPMVATV` (pp65), and `SLLMWITQC` (NY-ESO-1); the MART-1 clinical variant `ELAGIGILTV` is a 10-mer A27L anchor-modified peptide absent from the wild-type MART-1 sequence, and therefore lies outside the 9-mer scanning space. Mutation scanning of 16 hotspot mutations identified 8 epitope-altering events (Table 7, Figure 6). p53 R248W was predicted to create the neoepitope `MNWRPILTI` (the R→W substitution at P3 alters a solvent-exposed, TCR-facing position, so any immunogenicity would arise from creating a non-self sequence rather than improved MHC binding, a mechanism our binding-only model cannot directly assess); KRAS G12V was predicted to create `YKLVVVGAV` via G→V at p9 creating a canonical C-terminal anchor. p53 R248W is among the most frequent TP53 missense mutations across cancers (~3.5% of somatic TP53 mutations, IARC), and mutation-specific T-cell responses have been documented in patients and in HLA-A2/DRB1-transgenic mice (Malekzadeh et al., 2020; Quandt et al., 2018); KRAS G12C and G12D each enhanced an existing epitope (WB→SB), the former suggesting synergy with pharmacological G12C inhibition. KRAS G13D destroyed an existing epitope (WB→NB), whereas KRAS A146T weakened a predicted epitope and p53 R249S instead created a neoepitope (NB→WB); only G13D therefore clearly supports an immune-evasion mechanism. Consistent with binding prediction alone not establishing immunogenicity, TCGA expression of HLA-A/B/C, B2M, TAP1/2 and CD8A/B did not differ significantly between mutant and wild-type tumours for either mutation (no raw p < 0.05 across the 44 tested gene–cohort comparisons, hence none survived Benjamini–Hochberg correction; Figure S3B), indicating these hotspot mutations do not associate with bulk immune-infiltration changes in the analysed cohorts, though the available sample sizes cannot exclude a moderate effect.

**Table 7.** Epitope-altering cancer hotspot mutations.

| Mutation | WT peptide | Mutant peptide | Effect | Δ score |
|----------|-----------|----------------|--------|:-----:|
| p53 R248W | MNRRPILTI | MNWRPILTI | CREATED | +0.43 |
| KRAS G12V | YKLVVVGAG | YKLVVVGAV | CREATED | +0.50 |
| KRAS G12V | LVVVGAGGV | LVVVGAVGV | ENHANCED | +0.30 |
| KRAS G12C | LVVVGAGGV | LVVVGACGV | ENHANCED | +0.23 |
| KRAS G12D | LVVVGAGGV | LVVVGADGV | ENHANCED | +0.23 |
| KRAS G13D | GVGKSALTI | DVGKSALTI | DESTROYED | −0.35 |
| KRAS A146T | GIPFIETSA | GIPFIETST | WEAKENED | −0.23 |
| p53 R249S | NRRPILTII | NRSPILTII | CREATED | +0.30 |

**Table 8.** IEDB benchmark performance.

| Metric | Value |
|--------|:-----:|
| Sensitivity | 97.6% (41/42) |
| NetMHCpan-4.1b sensitivity | 85.7% (36/42) |
| Specificity | 75.0% (15/20) |
| Precision | 89.1% |
| F1 | 0.932 |
| ROC AUC | 0.970 |

*NetMHCpan-4.1b standalone (DTU academic license, run locally under WSL2).

### 3.7 Learned feature representations

For interpretability, we extracted the Deep FFN penultimate dense layer (Figure 5B). t-SNE showed partial class separation, with strong binders forming a distinct cluster and weak binders a transition zone; integrated gradients attributed position-specific anchor contributions (p9 dominated strong binders, p2/p3 weak binders). Because these features are the penultimate layer of a model trained to predict binding, their correlation with the binding score is expected and is reported for completeness rather than as an independent finding.

## 4 Discussion

### Methodological warnings

Three apparent findings in this project dissolved under controlled re-analysis, each illustrating how benchmark composition can manufacture false conclusions. First, a claimed 'label quality dominates architecture' result collapsed once the degenerate random-label null (which performed at chance, ~33%) was removed — the realistic label effect is smaller than the architecture range. Second, a reported 'simple architecture beats complex ones' ranking was an artifact of stale model checkpoints: re-training with fixed seeds showed a CNN instead ranked above the Deep FFN (91.5% vs 90.6%, higher in four of five seeds). Third, a pan-specific model's apparent collapse on non-canonical binders was an artifact of imbalanced training: rebalancing the training data restored parity with per-allele models (§3.4). We recommend that peptide-MHC benchmarks report multi-seed estimates with confidence intervals, protein-background negatives, frozen data snapshots, and a state-of-the-art comparator such as NetMHCpan, to avoid these failure modes. The same failure modes recur beyond peptide-MHC: data leakage from protein language-model pretraining distorts downstream task performance whenever train/test splits are not pretraining-aware (Hermann et al., 2024), and leakage is now recognised as a field-wide reproducibility problem affecting hundreds of papers across seventeen fields (Kapoor and Narayanan, 2023). Dedicated guidance now exists for avoiding leakage in biological machine learning (Bernett et al., 2024) and for reporting clinical prediction models (Collins et al., 2024); a recent audit of biomolecular benchmarks found cross-split contamination and label conflicts pervasive across the field (Schuh et al., 2026); a systematic overview now catalogues the leakage scenarios that most commonly inflate supervised-learning benchmarks (Sasse et al., 2025); and label errors in test sets have been shown to destabilise machine-learning benchmarks more broadly (Northcutt et al., 2021). Box 1 instantiates these general principles for peptide-MHC benchmarking specifically.

**Box 1. Benchmark hygiene recommendations.** The three artifacts translate into reusable practices for immunoinformatics and machine-learning benchmarks: (1) use a true i.i.d. random-label null (chance ≈ 33% for three balanced classes) rather than a degenerate control; (2) freeze data snapshots, model checkpoints, and label versions, and report multi-seed mean ± SD with confidence intervals; (3) report label provenance and, alongside hard labels, the continuous-score rank correlation with an independent state-of-the-art comparator (NetMHCpan), to separate cutpoint sensitivity from fidelity; (4) report performance under a realistic class prior (e.g. proteome-scan prevalence), not only a class-balanced prior, since a class-balanced benchmark overstates real-world utility. Each failure mode reproduced a false conclusion that was caught only by controlled re-analysis.

Architecture choice has a small and statistically inconclusive effect on peptide-MHC binding prediction. Across five seeds, a CNN (91.5%) ranked above a Deep FFN (90.6%) by ~0.9 percentage points (higher in four of five seeds; a small margin within seed-to-seed variability), while a Random Forest was clearly worse (79.7%), for a maximum inter-architecture range of ~12 percentage points. The top four architectures fell within ~2 percentage points, indicating that data quality and the decision boundary matter more than architectural complexity for this task. Random-label controls performed at chance (~33%), confirming that the observed performance reflects genuine signal rather than noise overfitting.

A PSSM-derived label source yielded lower accuracy than MHCflurry labels (82.6% vs 90.6%, though on a separate peptide pool and so not a clean comparison). This does not support the hypothesis that deterministic biophysical labels are inherently superior to ML-derived labels; rather, it suggests that MHCflurry's labels are at least as learnable as a simple PSSM. We emphasise that training on any computational label — including MHCflurry — re-deposits predictor bias into downstream models, and recommend that benchmarks report label provenance and the WB-class F1 as a standard diagnostic.

An independent predictor, NetMHCpan-4.1, agreed with the MHCflurry labels on only 62.24% (323/519) of the held-out test peptides, versus 90.6% for a model trained on those labels. This ~28-point gap could reflect low label fidelity, low rank agreement, or different cutpoints. Scoring NetMHCpan on the same 6,524 measured affinities gives 0.937 AUC (§3.6), and its ranks correlate with MHCflurry's at Spearman ρ = 0.96, so neither fidelity nor ranking explains the gap; it localises to the placement of percentile cutpoints (NetMHCpan systematically downgrading weak binders).

Two predictors (MHCflurry and NetMHCpan) rank peptides almost identically (Spearman ρ = 0.96) and share a high AUC on experimental affinities (~0.95), yet agree on only 62% of hard labels under a class-balanced prior (96% under the natural prior). This separation of predictive skill (ranking, AUC) from calibration (where the binder threshold is drawn) is a general property of threshold-based evaluation, recently formalised as a 'free knob' in model benchmarking (Munim et al., 2026); two models with equal predictive skill can disagree substantially at any fixed threshold (Sanz-Guerrero and von der Wense, 2026). The two labelers' near-identical ranking is consistent with prior systematic benchmarking (Paul et al., 2020; Zhao and Sher, 2018); the contribution here is quantifying that hard-label agreement is nonetheless only 62%, and localising that gap to percentile-cutpoint placement rather than label fidelity or definition. Benchmarks that report accuracy against a single computational labeler therefore measure that labeler's specific cutpoints, and overstate generalisation whenever labelers draw different thresholds. The countermeasures in Box 1 are allele-agnostic practices — a random-label null, multi-seed reporting, a rank-correlation comparator, and natural-prior reporting apply to any allele — whereas the ~4-fold offset we quantify is an A\*02:01-specific instantiation; whether other alleles show a smaller or larger offset is precisely what a per-allele balanced benchmark is designed to answer.

BLOSUM62 proved more robust than ESM-2 at single-allele scales: the 2,880-dimensional per-position embeddings overfit the 4,671-sample training set, and the single-split 93.3% reflects a favourable partition rather than a genuine advantage. Under cross-validation the deeper 12-layer ESM-2 model (90.9–91.5%) outperformed the shallower 6-layer model's per-position embeddings (82.2%), whose higher single-split accuracy (93.3%) reflected a favourable partition; a PSSM label source (82.6%) underperformed MHCflurry labels. The language-model route may still be viable with continued pre-training on HLA-associated peptides (Mares et al., 2025).

The non-canonical tail — where a zero-parameter anchor rule fails but the trained model still recovers eight of nine such binders — is distinct from the separate challenge of cryptic (non-coding and fusion-derived) and post-translationally modified peptides, which lie outside a 9-mer unmodified binding model and which we do not address (Vo et al., 2025); immunopeptidomics reviews now recognise non-canonical reading frames and atypical anchors as a key frontier for neoantigen discovery (Shapiro and Bassani-Sternberg, 2026). A new wave of transformer- and PLM-based predictors continues to improve canonical prediction (Xu et al., 2026; Cheng et al., 2025; Li et al., 2026), but whether any of them lifts the non-canonical plateau remains to be seen. Aligning four predictors (the Deep FFN, MHCflurry, MUNIS, BigMHC) to equal canonical sensitivity (0.95) reveals a persistent non-canonical gap: their sensitivity on non-canonical (Type B) binders spans 0.45–0.65, well below the canonical ceiling (Figure S2A). This Type B set is uncurated and distinct from the 25 evidence-ranked epitopes per allele in Table 5, so the two sensitivities are not directly comparable. Recent systematic reviews of AI-driven epitope prediction confirm this rapid tool proliferation while cautioning that generalisation beyond the training distribution remains a central, largely unaddressed challenge (Villanueva-Flores et al., 2025).

### Translational implications

p53 R248W, which created `MNWRPILTI`, is among the most frequent TP53 missense mutations (~3.5% of somatic mutations, IARC); its vaccine potential requires experimental confirmation (IFN-γ ELISpot). KRAS G12C, which enhanced an existing epitope (WB→SB), is targeted by sotorasib and adagrasib; whether this predicted enhancement would translate into increased immunogenicity under G12C inhibition is a testable hypothesis that requires experimental confirmation. We note that binding prediction alone does not establish immunogenicity: peptide–MHC stability predicts immunogenicity better than affinity (Harndahl et al., 2012; Backert and Kohlbacher, 2015), and high-throughput thermostability profiling now quantifies this at immunopeptidome scale (Jappe et al., 2020; Fasoulis et al., 2024). Single-molecule studies of the peptide-exchange pathway further show that peptides of relatively low affinity can nonetheless elicit strong T-cell responses (Mitlehner et al., 2026), underscoring that affinity is an incomplete proxy for immunogenicity.

### Limitations

Training labels are MHCflurry-derived rather than experimental affinities, so our benchmark is itself subject to the label circularity we describe, and we quantify this in two ways. First, 40 of the 42 A\*02:01-verified IEDB epitopes overlap MHCflurry's training corpus, leaving only the two non-overlapping epitopes (`YILEETSVM`, `YLQPRTFLL`) — both correctly classified — as direct evidence of generalisation beyond the training distribution. An analogous labeler-overlap check for the 125 frozen non-canonical epitopes (§3.4) was not performed; because these are also IEDB positives, the high per-allele non-canonical sensitivity (0.88–1.0) may partly reflect indirect memorisation mediated by the MHCflurry labeler rather than independent generalisation, and should be interpreted accordingly. Second, a temporal holdout (§3.5) — which assumes, without independent verification, that MHCflurry 2.x's training data predate ~2021 — shows sensitivity on presumed-unseen post-2022 epitopes falls ~10 points relative to in-corpus pre-2021 epitopes (0.915→0.81 on A\*02:01), so the 42-epitope sensitivity (97.6%, measured at the 0.5 threshold) is best read as an in-corpus upper bound, while the temporal holdout (0.915→0.81, both at the 0.95 threshold) bounds the in-corpus inflation at ~10 points independent of this threshold difference. The cutpoint-sensitivity quantification (the ~4-fold offset) is specific to the A\*02:01 benchmark. The multi-allele extension (§3.4) generalises the recipe across five alleles but uses only 25 epitopes per allele, so per-allele sensitivity estimates carry wide confidence intervals. The rebalanced pan-specific model reaches parity across five training seeds, and this parity is genuine rather than circular: none of the 125 frozen non-canonical epitopes appear in the pan model's training data (synthetically generated 9-mers, MHCflurry-labelled), so the initial pan collapse reflects imbalanced training alone rather than memorisation of the evaluation epitopes. All translational predictions and the cancer neoepitope candidates require experimental confirmation (e.g., IFN-γ ELISpot or tetramer staining). Antigen-processing steps (proteasomal cleavage, TAP transport) are not modelled.

## 5 Conclusion

Architecture mattered little: the top four architectures fell within ~2 percentage points (CNN 91.5% vs Deep FFN 90.6%, a small margin within seed-to-seed variability), with ResNet (87.6%) also below the top four and the Random Forest lagging clearly (79.7%). Random-label controls confirmed chance-level performance, ruling out noise overfitting. Canonical binding is largely captured by the anchor motif, but across five HLA class I alleles the trained per-allele models recover curated non-canonical binders (sensitivity 0.88–1.0) that a zero-parameter anchor rule misses, though at population scale (67,646 eluted ligands) they still miss 15–66% of non-canonical ligands; a temporal holdout on A\*02:01 shows sensitivity falls from 0.915 to 0.81 on epitopes unseen by the labeler, consistent with partial rather than complete generalisation. Beyond peptide-MHC, the artifacts we corrected — a degenerate null, stale checkpoints, and a pan-specific collapse that vanished on rebalancing — illustrate a general benchmark-composition failure mode that reproduces false conclusions across machine-learning benchmarks. Benchmark hygiene reveals that two high-fidelity labelers, near-identical in ranking (ρ = 0.96), still agree on only 62% of three-class hard labels under a class-balanced prior (96% under the natural prior); their binary agreement at the 2% cutpoint is 73.4%, tracing to a ~4-fold percentile-cutpoint offset, and aligning the cutpoints restores agreement. The Box 1 checklist distils these lessons into a reusable safeguard for other benchmarks. Experimental validation of the non-canonical tail is the decisive next step.

## Figure legends

**Figure 1.** Controlled benchmark setup. (A) Model performance across six architectures on the MHCflurry-labelled test set (accuracy, 5-seed mean ± SD; † labeler evaluated on its own training distribution). (B) Label-source controls: MHCflurry (90.6%), PSSM (82.6%), random labels at chance (~33%). (C) Per-class F1 for the Deep FFN (weak-binder class is the primary locus of performance variation). (D) Encoding comparison: BLOSUM62 versus ESM-2 embeddings.

Alt text: Four bar charts showing (A) accuracy of six classifiers, (B) accuracy under three label sources, (C) per-class F1 scores for the Deep FFN, and (D) accuracy across five peptide-encoding strategies.

**Figure 2.** Multi-allele generalization and temporal holdout. (A) Canonical benchmark sensitivity and specificity for the five per-allele models. (B) Non-canonical binder sensitivity at a fixed 0.95 threshold — per-allele models versus a rebalanced pan-specific model (five-seed mean), showing the pan model reaches parity. (C) Temporal holdout: sensitivity at 0.95 on pre-2021 (in-corpus) versus post-2022 (unseen by the labeler) IEDB positives. Error bars are Wilson intervals; the post-2022 B\*44:03 group contains only 5 epitopes (every other group, 200), so that bar is hatched, labelled "n=5" and carries no interval. The dashed horizontal line marks the 0.90 sensitivity threshold.

Alt text: Three bar panels labelled A, B and C across five HLA alleles: (A) canonical sensitivity and specificity, both near 1.0; (B) non-canonical sensitivity for per-allele versus pan-specific models, mostly between 0.75 and 1.0; (C) temporal-holdout sensitivity comparing pre-2021 and post-2022 epitopes, where the final post-2022 bar is much lower, hatched diagonally and annotated n=5.

**Figure 3.** IEDB benchmark on the corrected 42-epitope set. (A) ROC curve (AUC 0.970) against 20 homopolymer negatives. (B) Confusion matrix at the 0.5 threshold (TN/FP/FN/TP counts). (C) Per-epitope binding scores for the 42 verified A\*02:01 positives, ordered by score and coloured by outcome (TP green, FN red); the single FN is `TLGIVCPIC`.

Alt text: Three panels labelled A, B and C: (A) a receiver-operating-characteristic curve with area under the curve 0.970; (B) a two-by-two confusion matrix with counts printed in each cell; (C) a dot plot of per-epitope binding scores for 42 epitopes, most points green (correctly identified) and one red (missed).

**Figure 4.** Cutpoint sensitivity (the calibration "free knob"). (A) Binary binder agreement between MHCflurry and NetMHCpan as a function of a shared percentile-rank threshold; agreement dips at the standard 2% cutpoint. (B) Agreement with MHCflurry's 2% binder call as NetMHCpan's threshold is varied, showing an ~4-fold calibration offset (MHCflurry 2% ≈ NetMHCpan 8%).

Alt text: Two panels labelled A and B: (A) binary binder agreement between two predictors as a function of a shared percentile threshold, dipping to 73.4% at the standard 2% cutpoint; (B) the ~4-fold rank-rank calibration offset between MHCflurry and NetMHCpan cutpoints.

**Figure 5.** Model interpretation. (A) Cross-predictor rank-correlation matrix (|Spearman ρ|): predictors sharing an objective correlate highly (binding–binding 0.96; presentation–presentation 0.90), whereas cross-objective correlation is moderate (0.72–0.78), reflecting the additional antigen-processing component of presentation predictors. (B) t-SNE of the Deep FFN 45-dimensional penultimate-layer representation, coloured by binding class (SB/WB/NB).

Alt text: Two panels: (A) correlation matrix of absolute Spearman rank coefficients among four peptide-MHC-I predictors, and (B) t-SNE projection of the Deep FFN penultimate-layer representation coloured by binding class.

**Figure 6.** Translational scanning. (A) Protein epitope scanning: SB/WB/NB distribution across 10 proteins and top epitope candidates. (B) Cancer hotspot mutation analysis: delta scores and wild-type/mutant pairs for 8 epitope-altering events (7 distinct mutations).

Alt text: Two panels: (A) stacked bars of predicted binding class across ten therapeutically relevant proteins, and (B) binding-score changes for eight epitope-altering events (seven hotspot mutations).

**Figure S1.** Benchmark-composition controls. (A) Pan-model replication scatter: non-canonical sensitivity at a fixed 0.95 threshold, per-allele models (x-axis) versus pan-specific models (y-axis) across the five alleles; the naive one-hot pan model collapses below the identity line, while the rebalanced pan model (five-seed mean) recovers parity — the third benchmark-composition artifact, corrected by rebalancing. (B) Random-label null across architectures: five-seed test accuracy on real versus i.i.d. random labels; every architecture collapses to ~33% (chance) on random labels while reaching 80–91% on real labels. (C) Non-canonical recovery: Deep FFN binding scores for the nine A\*02:01-verified binders whose p2/p9 violate the canonical motif; a zero-parameter anchor rule misses all nine, whereas the trained model recovers eight (the single miss, `TLGIVCPIC`, p9 = C, defines the hard non-canonical tail).

Alt text: Three panels labelled A, B and C: (A) a scatter plot of non-canonical sensitivity, per-allele models on the horizontal axis against pan-specific models on the vertical axis, with five allele points and a diagonal identity line — the naive pan model falls below the line and the rebalanced pan model sits on it; (B) grouped bars of test accuracy on real labels versus random labels for six architectures, the random-label bars collapsing to about 33%; (C) a horizontal bar plot of binding scores for nine non-canonical epitopes, eight coloured as recovered and one coloured as missed.

**Figure S2.** Quantified gaps and offsets. (A) Non-canonical gap across predictors: sensitivity at an aligned canonical sensitivity of 0.95 for four predictors; canonical binders are recovered near the ceiling (0.95), while non-canonical (Type B) binders plateau at 0.45–0.65. (B) Rank-rank calibration offset: median NetMHCpan percentile rank against MHCflurry percentile rank (log-log, 519 test peptides, Spearman ρ = 0.956); the curve above y = x quantifies the ~4-fold cutpoint offset (MHCflurry 2% ≈ NetMHCpan 8%).

Alt text: Two panels labelled A and B: (A) grouped bar chart comparing canonical and non-canonical sensitivity for four predictors — the canonical bars all reach 0.95 while the non-canonical bars are much lower, between 0.45 and 0.65, each labelled with its value; (B) a log-log line-and-marker plot of median NetMHCpan percentile rank against MHCflurry percentile rank, the curve lying above the dashed diagonal, with dotted guide lines at 2% and 8% marking the calibration offset.

**Figure S3.** External validation and translation. (A) Independent validation ROC on the 6,524 experimentally measured binding affinities (3,438 binders, 3,086 non-binders); Deep FFN (AUC 0.942) and MHCflurry 2.x (AUC 0.95) track closely; NetMHCpan-4.1b scores (0.937 EL-rank / 0.960 BA-rank) are from the same 6,524-affinity set (§3.6). (B) TCGA immune-infiltration context: HLA-A/B/C, B2M, TAP1/2 and CD8A/B log2 fold-change in p53 R248W and KRAS G12V mutant versus wild-type tumours; no comparison reached significance after correction (adjusted p 0.984–0.985 for all 44 comparisons with finite log2FC; no raw p < 0.05). The diverging colour scale is clipped at ±0.6 log2FC, and six of the 44 comparisons with finite log2FC fall outside that range (maximum absolute log2FC 2.10), so those cells appear saturated; blank cells denote comparisons without log2FC values.

Alt text: Two panels labelled A and B: (A) two receiver-operating-characteristic curves for the Deep FFN and MHCflurry 2.x on 6,524 experimentally measured affinities, both hugging the top-left corner above a dashed diagonal; (B) a red-to-blue diverging heatmap of log2 fold-change in immune-infiltration scores, genes along the vertical axis and cancer type per mutation group along the horizontal axis, with a colour bar running from -0.6 to +0.6; most cells are pale, close to the neutral centre, six cells are fully saturated red or blue because their values lie beyond the clipped scale, and some cells are blank where no value was computed.

**Figure S4.** Recognition of mass-spectrometry-eluted ligands at scale. Per-allele percentage of unique 9-mer ligands eluted by mass spectrometry (mono-allelic cell lines, IEDB, frozen 2026-11-26) recognised by the MHCflurry-labelled Deep FFN (score ≥ 0.5), split by whether the ligand carries the allele's canonical anchor motif (blue) or violates it (orange); n denotes the number of unique ligands per allele (67,646 in total). The dashed line at 90% marks the approximate canonical-recognition ceiling, and the gap between the blue and orange bars quantifies the non-canonical frontier at population scale.

Alt text: Grouped bar chart across five HLA alleles, each with two bars — canonical anchor (blue) and non-canonical anchor (orange) — showing the percentage of mass-spectrometry-eluted ligands recognised by the model. The canonical bars are all near 90 to 100 percent, while the non-canonical bars range from about 34 percent for A\*02:01 and 42 percent for A\*01:01 to about 85 percent for A\*03:01, B\*07:02 and B\*44:03. Each allele is labelled with its sample size, ranging from about 4,400 to 37,100 ligands.

## Data and code availability

All code, trained models, feature matrices, prediction results, and the experimental-label benchmark (`experimental_label_scores.json`: 6,524 peptides — 3,438 binders with measured IC50 <500 nM and 3,086 non-binders with IC50 >5,000 nM) are available at github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (DOI: 10.5281/zenodo.23615308). The mass-spectrometry-eluted ligand sets (67,646 unique 9-mers across five alleles, `02_Data/cleaned/ms_eluted_*.csv`) and the scripts that fetch, score, and plot them (`scripts/fetch_ms_eluted_ligands.py`, `scripts/analyze_ms_eluted.py`, `scripts/fig_ms_eluted_recognition.py`) are included in the same GitHub repository (the Zenodo archive holds the core code, models, and data as of the 2026-10-26 snapshot; the MS ligand sets and the frozen multi-allele and temporal snapshots are distributed on GitHub). The Deep FFN is distributed as the `pmhcbenchmark` Python package, with a `pmhc-predict` command-line tool and a Windows GUI (`pmhc_gui.py`, packaged via the `pmhc_predict.spec` PyInstaller spec); exported weights (`pmhc_models.npz`) enable tensorflow-free inference. The benchmark-hygiene analysis — the single-allele A\*02:01 benchmark together with the five-allele generalization (§3.4) and the temporal holdout (§3.5) — constitutes the complete study. A manuscript-consistency checker (`peptide_audit.py` with `audit_config.json`) automates the reference-order, factual-tripwire, and figure-inventory checks used in this audit.

## Author contributions

Conceptualization: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen, Zhuha Zhou. Methodology: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen. Formal analysis: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen, Yiqi Cai. Investigation: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen, Yiqi Cai. Validation: Zhuxian Zhou. Writing – original draft: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen, Yiqi Cai. Writing – review & editing: all authors. Supervision: Zhuxian Zhou, Zhuha Zhou.

## Competing interests

The authors declare no competing interests.

## Funding

This research did not receive specific grant funding.

## Ethics statement

This study used only publicly available, de-identified data from the Immune Epitope Database (IEDB) and public protein databases; no human subjects, animals, or patient-derived samples were involved, and no ethics approval or informed consent was required.

## AI use disclosure

AI-assisted tools (Claude Code, Anthropic) were used for code development and manuscript editing. All scientific content, interpretations, and conclusions were authored and approved by the human authors, who take full responsibility for the manuscript's content. No AI tools were listed as authors.

## References

Albert BA, Yang Y, Shao XM, et al. Deep neural networks predict class I major histocompatibility complex epitope presentation and transfer learn neoepitope immunogenicity. Nat Mach Intell 2023;5:861-872.
Backert L, Kohlbacher O. Immunoinformatics and epitope prediction in the age of genomic medicine. Genome Med 2015;7:119.
Bernett J, Blumenthal DB, Grimm DG, et al. Guiding questions to avoid data leakage in biological machine learning applications. Nat Methods 2024. doi:10.1038/s41592-024-02362-y.
Cheng X, Mei H, Chen P, Wu H, Liu R, Lei Y, Wang P. ESMpHLA: evolutionary scale model-based deep learning prediction of HLA class I binding peptides. HLA 2025;105:e70263.
Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ 2024;385:e078378.
Falk K, Rotzschke O, Stevanovic S, et al. Allele-specific motifs revealed by sequencing of self-peptides eluted from MHC molecules. Nature 1991;351:290-296.
Fasoulis R, Rigo MM, Antunes DA, et al. Transfer learning improves pMHC kinetic stability and immunogenicity predictions. ImmunoInformatics 2024. doi:10.1016/j.immuno.2023.100030.
Harndahl M, Rasmussen M, Roder G, et al. Peptide-MHC class I stability is a better predictor than peptide affinity of CTL immunogenicity. Eur J Immunol 2012;42:1405-1416.
Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. Proc Natl Acad Sci USA 1992;89:10915-10919.
Hermann L, Fiedler T, Nguyen HA, et al. Beware of data leakage from protein LLM pretraining. Proc Mach Learn Res 2024;261:106-116.
Jappe EC, Garde C, Ramarathinam SH, et al. Thermostability profiling of MHC-bound peptides: a new dimension in immunopeptidomics and aid for immunotherapy design. Nat Commun 2020. doi:10.1038/s41467-020-20166-4.
Kapoor S, Narayanan A. Leakage and the reproducibility crisis in machine-learning-based science. Patterns 2023;4:100804.
Li Q, Liu S, Yao M, et al. LKMHCpan: Transformer-optimized HLA-I pseudo-sequences enhance neoantigen prediction for immunotherapy. iScience 2026;29:118134.
Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science 2023;379:1123-1130.
Lundegaard C, Hoof I, Lund O, et al. State of the art and challenges in sequence based T-cell epitope prediction. Immunome Res 2011;6(Suppl 2):S3.
Malekzadeh P, Yossef R, Cafri G, et al. Antigen experienced T cells from peripheral blood recognize p53 neoantigens. Clin Cancer Res 2020. doi:10.1158/1078-0432.CCR-19-1874.
Mares SE, Espinoza A, Ioannidis N. Continued domain-specific pre-training of protein language models for pMHC-I binding prediction. Proc Mach Learn Res 2025;311:304-325.
Mitlehner A, Pasos-Trejo AS, Becker M, et al. Dynamic states of an MHC class I molecule during peptide exchange. Nat Commun 2026;17:9697.
Munim MH, Saiem BA, Sany A-A, Hashem T. A free knob: a sensitivity audit for calibration in threshold-based evaluation. arXiv 2026;2609.33457.
Nielsen M, Lundegaard C, Worning P, et al. Reliable prediction of T-cell epitopes using neural networks with novel sequence representations. Protein Sci 2003;12:1007-1017.
Northcutt CG, Athalye A, Mueller J. Pervasive label errors in test sets destabilize machine learning benchmarks. Proc Conf Neural Inf Process Syst Datasets Benchmarks Track 2021.
O'Donnell TJ, Rubinsteyn A, Laserson U. MHCflurry 2.0: improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. Cell Syst 2020;11:42-48.
Paul S, Croft NP, Purcell AW, Tscharke DC, Sette A, Nielsen M, Peters B. Benchmarking predictions of MHC class I restricted T cell epitopes in a comprehensively studied model system. PLoS Comput Biol 2020;16:e1007757.
Peters B, Brenner SE, Wang E, Slonim D, Kann MG. Putting benchmarks in their rightful place: The heart of computational biology. PLoS Comput Biol 2018;14:e1006494.
Preibisch G, Tyrolski M, Kucharski P, et al. Resolution of recursive data corruption to transform T-cell epitope discovery. openRxiv 2026.
Quandt J, Schlude C, Bartoschek M, et al. Long-peptide vaccination with driver gene mutations in p53 and Kras induces cancer mutation-specific effector as well as regulatory T cell responses. Oncoimmunology 2018;7:e1500671.
Rammensee HG, Friede T, Stevanovic S. MHC ligands and peptide motifs: first listing. Immunogenetics 1995;41:178-228.
Reynisson B, Alvarez B, Paul S, et al. NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. Nucleic Acids Res 2020;48:W449-W454.
Rives A, Meier J, Sercu T, et al. Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. Proc Natl Acad Sci USA 2021;118:e2016239118.
Ruppert J, Sidney J, Celis E, et al. Prominent role of secondary anchor residues in peptide binding to HLA-A2.1 molecules. Cell 1993;74:929-937.
Sanz-Guerrero M, von der Wense K. Calibration as a first-class criterion in LLM evaluation. arXiv 2026;2609.26489.
Sasse L, Nicolaisen-Sobesky E, Dukart J, et al. Overview of leakage scenarios in supervised machine learning. J Big Data 2025;12:135.
Schuh MG, Daniluk A, Sieber SA. Auditing widely used biomolecular benchmarks reveals systematic data inconsistencies. Chem Sci 2026;17:17455-17467.
Shapiro IE, Bassani-Sternberg M. From prediction to precision: how immunopeptidomics advances neoantigen discovery. Trends Cancer 2026. doi:10.1016/j.trecan.2026.02.003.
Villanueva-Flores F, Sanchez-Villamil JI, Garcia-Atutxa I. AI-driven epitope prediction: a systematic review, comparative analysis, and practical guide for vaccine development. npj Vaccines 2025;10:207.
Vo TH, McNeela E, O'Donovan O, et al. Artificial intelligence and the evolving landscape of immunopeptidomics. Proteomics Clin Appl 2025. doi:10.1002/prca.70018.
Wang Y, Wu G, Liu X, et al. Comprehensive evaluation and explainable interpretation of peptide-HLA binding prediction tools. Genomics Proteomics Bioinformatics 2026. doi:10.1093/gpbjnl/qzag096.
Wohlwend J, Nathan A, Barzilay R, et al. Deep learning enhances the prediction of HLA class I-presented CD8+ T cell epitopes in foreign pathogens. Nat Mach Intell 2025. doi:10.1038/s42256-024-00971-y.
Xu H, Ni Y, Chai Z, Cui X, Lei X, Liu L, Shan J, Qian C. TransBindpMHCI: a transformer-based model for pan-specific MHC-I peptide binding prediction. BMC Bioinformatics 2026;27:117.
Zhao W, Sher X. Systematically benchmarking peptide-MHC binding predictors: From synthetic to naturally processed epitopes. PLoS Comput Biol 2018;14:e1006457.
