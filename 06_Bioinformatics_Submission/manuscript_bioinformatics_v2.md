# The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization

**Authors**: Xiaopeng Zhuang (庄晓鹏)<sup>2</sup>, Yunshi Huang (黄云石)<sup>1</sup>, Weisheng Chen (陈威盛)<sup>2</sup>, Yiqi Cai (蔡一奇)<sup>2</sup>, Zhuxian Zhou (周珠贤)<sup>3</sup>\*, Zhuha Zhou (周珠哈)<sup>2</sup>\*

**Word count**: ~3,900 (main text prose; ~4,600 incl. tables) | **Tables**: 8 (+ S1) | **Figures**: 6 (+ S1–S4)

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

Peptide-MHC class I binding predictors are routinely trained on computationally labelled data, so benchmark accuracy can reproduce a labeler's decision boundary rather than true binding. We benchmark six classifiers under controlled conditions, extend a top-performing deep feedforward network across five HLA class I alleles, and trace how benchmark composition manufactures false conclusions. Trained models recover curated non-canonical epitopes violating canonical anchor rules (sensitivity 0.88–1.0; 4/5 recovery outside the labeler's training corpus) that a zero-parameter anchor rule misses; yet across 67,646 mass-spectrometry-eluted ligands, they recognise only 34–85% of non-canonical ligands, marking the task's hard edge. A temporal holdout bounds label circularity: on HLA-A\*02:01 epitopes published after the labeler's training cutoff, sensitivity falls from 0.915 to 0.81, consistent with partial generalisation. Two high-fidelity predictors with near-identical rankings (Spearman ρ = 0.96) agree on three-class hard labels for only 62% of peptides under a class-balanced prior (96% under the natural prior) and 73.4% binary at the 2% cutpoint, reflecting a ~4-fold percentile-cutpoint offset that vanishes on alignment. A benchmark-hygiene checklist distils these countermeasures. Code, models, and data: github.com/woodhaha/peptide-mhc-benchmark.

## Author summary

Predicting which peptides bind to MHC class I molecules — the first step in T-cell immune recognition — underpins cancer-vaccine and immunotherapy design. Many machine-learning tools now make these predictions, but it is hard to tell whether a tool's reported accuracy reflects genuine biological insight or merely the quirks of how it was trained and evaluated. We benchmarked six classifiers, applied a top-performing one (the Deep FFN) across five common HLA class I alleles, and audited the benchmark itself. Three findings emerged. First, the genuinely difficult frontier is non-canonical binding — peptides that violate the classic anchor-position rules. Simple motif rules miss them entirely; the trained model recovers curated non-canonical epitopes, yet at population scale (67,646 eluted ligands) it still misses 15–66% of them. Second, part of a benchmark's apparent accuracy can be label circularity: on epitopes published after the labeler's training cutoff, sensitivity drops roughly ten points, though it remains far above chance, consistent with the model generalising rather than purely memorising. Third, benchmark scores are highly sensitive to where the "binder" threshold is drawn — two leading predictors with near-identical rankings give the same hard label to only 62% of peptides under a class-balanced prior (96% under the natural prior). We distil these lessons into a reusable benchmark-hygiene checklist so that others can avoid reporting evaluation artifacts as biological findings.

---

## 1 Introduction

MHC class I molecules present 8–11-mer peptides to CD8+ T cells, and accurate prediction of peptide–MHC-I binding underpins epitope discovery for vaccine design and cancer immunotherapy (Falk et al., 1991; Lundegaard et al., 2011). For HLA-A\*02:01 — the most prevalent class I allele globally — binding is dominated by two primary anchor positions: position 2 (p2, hydrophobic: Leu/Met/Ile/Val) and position 9 (p9, C-terminal, Val/Leu preferred) (Ruppert et al., 1993; Rammensee et al., 1995). Computational predictors have evolved from position-specific scoring matrices to neural networks and pan-specific tools such as NetMHCpan (Reynisson et al., 2020), MHCflurry (O'Donnell et al., 2020), BigMHC (Albert et al., 2023), and MUNIS (Wohlwend et al., 2025), increasingly using protein language model embeddings (Rives et al., 2021).

Several gaps remain. First, **non-canonical binding** — peptides violating canonical anchor rules — remains under-powered and unquantified across alleles. Second, **training-label provenance** is seldom measured: because >55% of IEDB entries are computationally labelled (Preibisch et al., 2026), reported accuracy can track the training labeler's decision boundary rather than true binding — a circularity noted qualitatively (Carri et al., 2023) but rarely separated from genuine generalisation. Third, **cutpoint sensitivity** means two labelers with concordant rankings still disagree on hard labels wherever their percentile thresholds differ. General data-leakage guidance (Bernett et al., 2024) has not been instantiated as peptide-MHC-specific tripwires, and controlled head-to-head architecture comparisons remain uncommon. Recent large-scale benchmarks evaluate predictors at breadth — 17 tools across 44 alleles (Wang et al., 2026), or 511,553 interactions across 143 alleles (Tadros et al., 2025) — and take hygiene precautions: Wang et al. remove peptide–HLA pairs present in any predictor's training set, and Tadros et al. retrieve original-study ligands to avoid predictor-filtered data. Yet these horizontal evaluations control training overlap without quantifying how label provenance, cutpoint placement, or temporal leakage distort reported scores.

To isolate architecture, label quality, and encoding, we run a controlled HLA-A\*02:01 benchmark, extend a top-performing classifier (Deep FFN) across five HLA class I alleles, verify that random labels fall to chance, compare ESM-2 embeddings against BLOSUM62, and characterise the non-canonical frontier against a zero-parameter anchor rule. We quantify label circularity via a temporal holdout (epitopes published after the labeler's training cutoff) and cutpoint sensitivity against an independent reference predictor (NetMHCpan-4.1), following established benchmark-reporting criteria (Peters et al., 2018).

## 2 Methods

**Table 1.** Overview of data sources and their role in the study.

| Source | Type | Size | Role |
|--------|------|------|------|
| Synthetic 9-mer pool | Random peptides (uniform 20 amino acids) | 100,000 | Training data |
| MHCflurry 2.2.1 labels | Computational (percentile rank vs HLA-A\*02:01) | 5,190 (balanced) | Training labels |
| IEDB verified epitopes | Experimental (binding/T-cell assay) | 42 positive + 20 negative | Held-out validation |
| IEDB binding affinities | Experimental (IC50, direct binding) | 6,524 | Independent validation |
| NetMHCpan-4.1b / 4.2f | Independent predictor (DTU standalone) | — | Independent reference comparator |
| MUNIS / BigMHC | Presentation predictors | — | Cross-objective comparison |
| Per-allele IEDB benchmarks | Curated, evidence-ranked epitopes | 25 × 5 alleles | Multi-allele generalization |
| Temporal IEDB positives | Experimental, binned by publication date | ≤200 per bin × 2 bins × 5 alleles | Label-circularity control |

### 2.1 Training data and labels

100,000 random 9-mer peptides were sampled uniformly from the 20 standard amino acids (Table 1) and labelled with MHCflurry 2.2.1 (`prediction_percentile` from Class1AffinityPredictor, not its presentation score) against HLA-A\*02:01 as Strong Binder (SB, rank <0.5%), Weak Binder (WB, 0.5%≤rank<2.0%), or Non-Binder (NB, rank ≥2.0%) following the netMHCpan convention (Reynisson et al., 2020). The resulting pool (1.7% SB, 5.1% WB, 93.2% NB) was balanced by downsampling to 1,730 per class (n=5,190) and split 90/10 stratified (seed 42) into training (n=4,671) and held-out test (n=519) sets. Comparator label sources were a crystallographic A\*02:01 PSSM and i.i.d. random labels. External validation used 42 experimentally validated HLA-A\*02:01 IEDB epitopes (re-verified 2026-10-23 via query-api.iedb.org) plus 20 synthetic single-residue homopolymer negatives (one per standard amino acid); label-corpus overlap was assessed by exact sequence match against MHCflurry's IEDB training corpus.

### 2.2 Peptide encoding

Each 9-mer was encoded with min–max normalized BLOSUM62 (Henikoff and Henikoff, 1992) as a 9×20 matrix (flattened to 180 dimensions for fully connected networks). ESM-2 embeddings (Lin et al., 2023) were extracted at t6 (8M params, 2,880-dim: 320×9) and t12 (35M params, 4,320-dim: 480×9), alongside a mean-pooled t6 ablation (320-dim) removing positional information.

### 2.3 Model architectures

Six classifiers were trained: (i) FFN (Nielsen et al., 2003), 180→180→90→3 (49K params); (ii) Deep FFN, 180→360→180→90→45→3 with batch normalisation and dropout (152K params); (iii) CNN, Conv2D(32,3×3) + FFN body (1.05M params); (iv) LSTM(64)→dense(32)→3 (24K params); (v) ResNet-style stem + 3 residual blocks (325K params); and (vi) Random Forest (100 trees). ESM-2 embeddings fed a 256→128→64 FFN. Neural models used cross-entropy loss, Adam/RMSprop (lr 0.001), 150 epochs, batch size 50, 20% validation split, early stopping (patience 10), and learning-rate reduction on plateau on a single CPU (TensorFlow 2.x, Windows). Five-fold stratified CV was run for FFN comparisons; all primary metrics used the disjoint 519-peptide test set. Unless stated otherwise, binder calls use P(SB)+P(WB) > 0.5 (with a stricter 0.95 cut in multi-allele and temporal analyses).

### 2.4 Protein scanning, mutation analysis, and structure

Ten therapeutic proteins (MART-1, gp100, tyrosinase, NY-ESO-1, WT1, p53, KRAS, influenza M1, CMV pp65, SARS-CoV-2 spike RBD) were scanned with a 9-mer sliding window (stride 1; 3,357 windows). Sixteen hotspot mutations (7 p53, 9 KRAS) were classified by mutant-versus-wild-type score change (Created/Enhanced/Destroyed/Weakened/Unchanged); KRAS G12V (`YKLVVVGAV`) carries a non-canonical P2 lysine. For TCGA immune context (cBioPortal), HLA-A/B/C, B2M, TAP1/2, and CD8A/B expression was compared between mutant and wild-type tumours for p53 R248W (SKCM, COADREAD, ESCA) and KRAS G12V (PAAD, LUAD, COADREAD) using two-sided Wilcoxon rank-sum tests with Benjamini–Hochberg correction across 44 gene–cohort comparisons with finite log2FC (4 of 48 excluded for missing/insufficient data).

### 2.5 Feature extraction

Penultimate-layer representations were extracted via truncated models, clustered hierarchically (Ward's method, Euclidean distance), tested against binding scores by Pearson's r (1,000 permutations), visualised with t-SNE (45-dim layer), and attributed across peptide positions via integrated gradients.

### 2.6 Multi-allele and pan-specific models

For the five-allele extension (§3.4), the BLOSUM62 Deep FFN was trained per allele on 50,000 random 9-mers labelled with MHCflurry 2.2.1 affinity (SB ≤50 nM, WB 50–500 nM, NB >500 nM) and balanced by downsampling. Per-allele benchmarks contained 25 evidence-ranked, MS-validated IEDB epitopes plus ~100 diverse negatives (random 9-mers, protein windows, homopolymers; seed 42). Per-allele anchor motifs (§3.4) partitioned MS-eluted ligands into canonical and non-canonical groups. A pan-specific variant appended a 5-bit allele one-hot vector (185-dim total); rebalancing reversed its initial non-canonical collapse (§3.4). NetMHCpan comparisons used the DTU web server (4.1, percentile rank) for 519-peptide label agreement and local standalone builds (4.1b, 4.2f; identical 9-mer FASTA inputs, EL and BA ranks, academic license) for 42-epitope, 6,524-affinity, and non-canonical MS-ligand analyses; the 4.1-vs-4.2 comparison reran both versions under this identical local protocol.

## 3 Results

Sections 3.1–3.3 vary architecture, label source, and encoding under controlled conditions and show each has a small effect at this scale, enabling §3.6 to isolate the cross-predictor label-agreement gap to percentile-cutpoint placement.

### 3.1 Training data and architecture comparison

MHCflurry labelling of 100,000 random 9-mers yielded 1.7% SB, 5.1% WB, and 93.2% NB; balancing gave 5,190 peptides (1,730/class). Across five seeds, CNN achieved the highest accuracy (91.5% ± 0.8%; Table 2, Figure 1A), modestly ahead of Deep FFN (90.6% ± 1.2%), FFN (89.8% ± 1.1%), and LSTM (89.7% ± 0.9%) — all four within ~2 percentage points and overlapping uncertainty (n=519; 95% CI CNN [0.886, 0.943] vs Deep FFN [0.872, 0.940]; all pairwise McNemar p ≥ 0.65, underpowered below ~2%), whereas ResNet (87.6% ± 1.8%) and Random Forest (79.7% ± 0.4%) lagged. Because the top four were indistinguishable, we adopted Deep FFN as the downstream workhorse. Two external predictors frame this comparison (Table 2): MHCflurry 2.2.1 scores 100% on its own labels (expected ceiling), whereas the independent reference NetMHCpan-4.1 agrees on only 62.24% (323/519; web-server calibration). The 8.5-point gap from 100% to CNN (91.5%) reflects finite-sample approximation error; the ~29-point gap to NetMHCpan (62.24%) reflects cutpoint placement (§3.6, Discussion). WB was consistently the hardest class (F1 0.702–0.882; Table S1); Deep FFN per-class F1 was NB 0.96, WB 0.87, SB 0.90 (Figure 1C; WB precision 0.85).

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
| NetMHCpan-4.1 (independent reference) | 62.24 | — |

† Accuracy is agreement with the MHCflurry test labels (n=519). MHCflurry scores 100% because it produced the labels — an expected ceiling, not evidence of superiority. NetMHCpan-4.1, which was not trained on these labels, agrees with them on only 62.24%, quantifying cutpoint sensitivity (see Discussion).

The modest spread among the top four architectures reflects the positional nature of p2/p9 anchors; ResNet and Random Forest suffered from the lack of translation invariance and 180-dimensional BLOSUM62 input.

### 3.2 Label-source controls

Label source sets the practical ceiling of learnability (Table 3, Figure 1B). Deep FFN reached 90.6% on MHCflurry labels, 82.6% on a deterministic PSSM (separate 15,000-peptide pool, not a strict head-to-head comparison), and chance on an i.i.d. random-label null (34.5 ± 1.7% vs 33.3% expected; all architectures 32–35%, Figure S1B). This confirms genuine signal learning and indicates MHCflurry labels are at least as learnable as a hand-crafted PSSM.

**Table 3.** Deep FFN performance across label sources (accuracy, mean ± SD across five seeds where noted).

| Label source | Accuracy (%) | Notes |
|-------------|:-----------:|-------|
| DFFN on MHCflurry labels | 90.6 ± 1.2 | 5,190 peptides, 5 seeds |
| PSSM (biophysics) | 82.6 | separate 15,000-peptide pool, single seed |
| Random (i.i.d.) | 34.5 ± 1.7 | chance-level null, 5 seeds |

### 3.3 Encoding

On Deep FFN, BLOSUM62 generalised stably under CV (92.1 ± 0.4%; folds 92.0/92.6/91.7/92.4/91.8%). ESM-2 t6 per-position embeddings (2,880-dim) scored 93.3% on one split but collapsed to 82.2 ± 1.0% under CV, overfitting the 4,671-peptide training set (Table 4, Figure 1D). Mean-pooled t6 (320-dim) dropped to 65.9%, confirming positional information is essential. ESM-2 t12 (4,320-dim) overfit less (90.9–91.5%) but remained below BLOSUM62. Only the 650M checkpoint (11,520-dim) matched BLOSUM62 under CV (92.4 ± 0.5% vs 92.1 ± 0.4%), at 64× the dimensionality. At single-allele data scales, compact encodings like BLOSUM62 remain more cost-effective.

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

The Deep FFN + BLOSUM62 recipe generalises across five HLA class I alleles (A\*02:01, A\*01:01, A\*03:01, B\*07:02, B\*44:03). On curated benchmarks of 25 MS-validated epitopes plus 100 negatives per allele, all five per-allele models recover 25/25 canonical binders with specificity 0.97–0.99 (F1 0.94–0.98; Table 5, Figure 2A). Because canonical sensitivity is partly circular, we also evaluated 25 non-canonical IEDB positives per allele violating canonical anchor motifs (frozen 2026-11-24): A\*02:01 p2∈{L,M,I,V,A,T}/p9∈{L,V,I,M}; A\*01:01 p3∈{D,E}/p9∈{Y,F}; A\*03:01 p2∈{L,V,I,M}/p9∈{K,R}; B\*07:02 p2∈{P}/p9∈{L,I,M,F}; B\*44:03 p2∈{E,D}/p9∈{F,W,Y,L}. Per-allele models retain 0.88–1.0 sensitivity on these non-canonical binders (Table 5, Figure 2B). Exact sequence matching shows 120 of the 125 epitopes (96%) appear in MHCflurry's training corpus; on the five corpus-absent peptides, the models still achieve 4/5 recovery at threshold 0.95 (3/4 A\*02:01, 1/1 A\*01:01; Clopper–Pearson 95% CI 28.4–99.5%), direct small-sample evidence beyond exact-sequence memorisation (see Limitations). A naive pan-specific one-hot model initially collapsed on non-canonical binders (0.56–0.76), but rebalancing restored parity across five seeds (mean 0.86–1.0; Table 5, Figure S1A) — proving the collapse was a training-composition artifact rather than a pan-architecture limit.

**Table 5.** Multi-allele generalization (25 epitopes + 100 negatives per allele).

| Allele | Canonical sens. | Canonical spec. | Non-canonical sens. (per-allele) | Rebalanced pan sens. (5-seed mean) |
|--------|:---:|:---:|:---:|:---:|
| HLA-A\*02:01 | 1.0 | 0.97 | 0.96 | 0.97 |
| HLA-A\*01:01 | 1.0 | 0.99 | 0.88 | 0.86 |
| HLA-A\*03:01 | 1.0 | 0.97 | 1.0 | 1.0 |
| HLA-B\*07:02 | 1.0 | 0.97 | 0.96 | 0.97 |
| HLA-B\*44:03 | 1.0 | 0.99 | 0.96 | 1.0 |

† Non-canonical sensitivity is at a fixed threshold of 0.95 on 25 non-canonical binders per allele (frozen IEDB query, 2026-11-24). Canonical sensitivity is 1.0 (25/25) at every {0.90, 0.95, 0.97, 0.99} grid threshold, so it is threshold-independent; canonical specificity (and the F1 quoted in the text) is taken at the per-allele grid threshold that maximises F1 — a slightly optimistic choice, since a fixed 0.95 would change specificity by at most a few points.

To quantify this shortfall at population scale, we scored each per-allele Deep FFN on 67,646 unique 9-mer mono-allelic MS-eluted IEDB ligands (4,392–37,107 per allele; frozen 2026-11-26). Because MHCflurry's training corpus includes IEDB MS-elution entries, this probe is only partly independent of label circularity, and we report recognition rate (score > 0.5) as a sensitivity read-out since matched experimentally confirmed non-presented 9-mers do not exist at scale. Models recognised 92–100% of canonical ligands but only 34–85% of non-canonical ligands (Figure S4; Wilson 95% CIs ±0.4–1.4%), with the sharpest drop on HLA-A\*02:01 (94.6% vs 34.1%). Sweeping the threshold from 0.30 to 0.95 shifted non-canonical recognition only from 35% to 29% on A\*02:01 and 86% to 78% on A\*03:01 (canonical 92–100%), ruling out a cutpoint artifact. The deficit is allele-dependent and inherited from the labeler: MHCflurry 2.2.1 itself places only 39% of non-canonical A\*02:01 and 65% of A\*01:01 ligands within its 2% cutoff (median rank 3.5% and 0.9%, vs 0.15% and 0.02% canonical), versus 91% on A\*03:01 and 97% on B\*44:03 — mirroring downstream models at every allele. This blind spot is version-specific: MHCflurry (2.5.37) improves non-canonical coverage to 59% (A\*02:01) and 83% (A\*01:01) — reflecting its 2.3.0 retraining on a 2023 snapshot, whereas 2.2.1 ships June 2020 models — while the other three alleles shift ≤3 points; yet 2.2.1-trained models retain the older deficit (34% and 42%), confirming that downstream models are frozen snapshots of their labeler's limitations. Nor is the deficit unique to MHCflurry: standalone NetMHCpan-4.1 (EL rank <2%) recognises only 34.5% (A\*02:01) and 55.0% (A\*01:01) of these non-canonical ligands, and NetMHCpan-4.2f (Nilsson et al., 2025) leaves A\*02:01 essentially unchanged (33.9%) while modestly improving A\*01:01 (58.4%).

### 3.5 Temporal holdout: separating generalization from label circularity

To bound label circularity, we scored per-allele models on IEDB positives published after MHCflurry 2.2.1's training cutoff (verified from download metadata as 2.0-era June 2020 weights). On HLA-A\*02:01, sensitivity at 0.95 drops from 0.915 (pre-2021) to 0.81 (post-2022, unseen; Table 6, Figure 2C), bounding in-corpus inflation at ~10 points while remaining far above chance. Across alleles the effect varies: A\*03:01 is flat (0.905 vs 0.905), while B\*07:02 (0.895→0.97) and A\*01:01 (0.755→0.875) rise, suggesting assay or curation drift alongside circularity. B\*44:03 nominally drops from 0.995 to 0.40, but its post-2022 bin has only n=5 (versus n=200 elsewhere) and is shown hatched without an interval in Figure 2C — a small-denominator artifact rather than a confirmed drop.

**Table 6.** Temporal holdout — sensitivity at a fixed 0.95 threshold on pre-2021 (largely in-corpus) vs post-2022 (unseen) IEDB positives.

| Allele | pre-2021 sens. | post-2022 sens. | n (post-2022) |
|--------|:---:|:---:|:---:|
| HLA-A\*02:01 | 0.915 | 0.81 | 200 |
| HLA-A\*01:01 | 0.755 | 0.875 | 200 |
| HLA-A\*03:01 | 0.905 | 0.905 | 200 |
| HLA-B\*07:02 | 0.895 | 0.97 | 200 |
| HLA-B\*44:03 | 0.995 | 0.40 | 5 |

### 3.6 Benchmark validation and translation

The Deep FFN achieved 97.6% sensitivity (41/42; Wilson 95% CI 87.7–99.6%), 75.0% specificity (15/20; Clopper–Pearson 95% CI 50.9–91.3%), and ROC AUC 0.970 on the 42 IEDB positives and 20 homopolymer negatives — an easy negative set that overstates discrimination (Table 8, Figure 3). From an initial 49 candidates, curation removed `ILRGSVAHK` (HLA-A\*03:01, previously mis-attributed to B\*08:01) and six peptides lacking A\*02:01 restriction on IEDB re-verification (2026-10-23): `LLFDRFENL`, `LLHHAFDSL` (no records), `YVKQNTLKL` (B\*07:02), `QYDPVAALF`, `CMTWNQMNL` (A\*24:02), and `VIYQYMDDL` (no positive A\*02:01 record). The sole false negative, `TLGIVCPIC` (HPV16 E7), has a non-canonical p9 cysteine. Standalone NetMHCpan-4.1b achieved 85.7% sensitivity (36/42 BA rank <2%, Wilson 95% CI 72.1–93.3%; 38/42 = 90.5% EL rank), statistically indistinguishable from Deep FFN (exact McNemar p = 0.0625, five discordant pairs; underpowered without a pre-specified non-inferiority margin). A zero-parameter anchor-checker (p2∈{L,M,I,V} and p9∈{V,L}, narrower than §3.4's extended motif) reached 0.786 sensitivity (33/42) and 0.900 specificity (18/20), missing all nine non-canonical binders, whereas Deep FFN recovered 8/9 (Clopper–Pearson 95% CI 51.8–99.7%; Figure S1C), suggesting — cautiously on n=9 — informative signal beyond primary anchors. The five false positives were homopolymers (four canonical M/I/V/L, one poly-F) that a complexity filter (≤2 unique residues) eliminates; we keep unfiltered 75.0% as primary specificity. On 20 experimentally measured A\*02:01 IEDB negatives, specificity was 90.0% (18/20), confirming homopolymers are a conservative lower bound.

On a larger experimental affinity corpus (IEDB direct-binding assays, accessed 2026-08-02; 6,524 unique 9-mers: 3,438 binders IC50 <500 nM, 3,086 non-binders >5,000 nM, excluding the 500–5,000 nM grey zone and MS-elution entries), Deep FFN achieved 94.4% sensitivity, 74.5% specificity, and AUC 0.942 (Figure S3A); the rebalanced per-allele model reached 89.8% / 89.1% (AUC 0.945). Directly scoring the labelers gave AUC 0.952 for MHCflurry 2.2.1 and 0.937 (EL) / 0.960 (BA) for NetMHCpan-4.1b (though 91.6% of peptides overlap MHCflurry's training corpus). Despite near-identical rankings (Spearman ρ = 0.96), the two labelers agree on only 62.24% (323/519; Cohen's κ = 0.44) of balanced test hard labels — NetMHCpan downgrades 73% of MHCflurry WB to NB and 30% of SB to WB — yet reach 96% under the natural prior (vs 93.2% majority baseline). Varying the shared threshold (Figure 4), binary agreement dips to 73.4% at the standard 2% cutpoint (69.6% vs 43.0% called binders), reflecting a ~4-fold offset (MHCflurry 2% ≈ NetMHCpan 8%; Figure S2B); aligning cutpoints restores 96.1% agreement. This decouples predictive skill from calibration, a 'free knob' in threshold-based rare-event benchmarks (Munim et al., 2026): balanced-prior three-class agreement (62%) and 2%-cutpoint binary agreement (73.4%) are independent effects, and correcting either restores ~96%. The offset persists in standalone NetMHCpan-4.2f (~12–14% aligns with MHCflurry 2%; aligned agreement 94.8–97.5%). Even web versus standalone NetMHCpan-4.1 (Spearman ρ = 1.0) shifts three-class agreement from 62.2% to 55.1%, showing calibration provenance alone moves hard-label agreement by 7 points. Across objectives (Figure 5A), presentation predictors (MUNIS, BigMHC) correlate at ρ = 0.90 with each other but only |ρ| ≈ 0.72–0.78 with binding predictors, distinguishing calibration offsets from genuine objective differences.

Scanning 10 proteins (3,357 9-mer windows) recovered 100% (10/10) of in-scope known epitopes (Figure 6), including `GILGFVFTL` (M1), `NLVPMVATV` (pp65), and `SLLMWITQC` (NY-ESO-1); the clinical 10-mer `ELAGIGILTV` lies outside 9-mer wild-type MART-1 space. Across 16 hotspot mutations, 8 epitope-altering events emerged (Table 7, Figure 6): p53 R248W (~3.5% of somatic TP53 mutations, IARC; documented T-cell responses in patients and HLA-A2/DRB1 mice (Malekzadeh et al., 2020; Quandt et al., 2018)) created `MNWRPILTI` via a TCR-facing P3 R→W change; KRAS G12V created `YKLVVVGAV` via a canonical p9 G→V anchor; G12C and G12D enhanced an epitope (WB→SB); G13D destroyed one (WB→NB, supporting immune evasion); A146T weakened one; and p53 R249S created one (NB→WB). Consistent with binding not guaranteeing immunogenicity, TCGA HLA-A/B/C, B2M, TAP1/2, and CD8A/B expression showed no difference between mutant and wild-type tumours (no raw p < 0.05 across 44 comparisons; Figure S3B), though sample sizes cannot exclude moderate effects.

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

Penultimate-layer t-SNE (Deep FFN, 45-dim; Figure 5B) showed partial class separation — strong binders clustered distinctly with weak binders transitional — and integrated gradients attributed p9 to strong binders and p2/p3 to weak binders. Expected correlation with binding score is reported for completeness rather than as an independent finding.

## 4 Discussion

### Methodological warnings

Three apparent findings dissolved under controlled re-analysis, showing how benchmark composition manufactures false conclusions: (i) 'label quality dominates architecture' vanished once a degenerate null was replaced by a true i.i.d. random-label null (~33%); (ii) 'simple architecture beats complex' was a stale-checkpoint artifact, reversed on fixed-seed retraining (CNN 91.5% vs Deep FFN 90.6%, higher in 4/5 seeds); and (iii) pan-model non-canonical collapse disappeared on data rebalancing (§3.4). Similar leakage and data-quality failures affect biological and general machine learning broadly — from protein-LM pretraining leakage (Hermann et al., 2024) and cross-field reproducibility failures (Kapoor and Narayanan, 2023) to biomolecular benchmark contamination (Schuh et al., 2026), supervised leakage taxonomies (Sasse et al., 2025), and test-set label errors (Northcutt et al., 2021) — motivating dedicated biological-ML (Bernett et al., 2024) and clinical-AI (Collins et al., 2024) guidelines. Box 1 instantiates these safeguards for peptide-MHC benchmarking.

**Box 1. Benchmark hygiene recommendations.** (1) Use a true i.i.d. random-label null (chance ≈ 33% for three balanced classes); (2) freeze data snapshots, checkpoints, and label versions, reporting multi-seed mean ± SD and CIs; (3) report label provenance and continuous-score rank correlation against an independent comparator (NetMHCpan) to separate cutpoint sensitivity from fidelity; (4) report performance under realistic class priors, not only class-balanced priors that overstate real-world utility.

Architecture choice had a small, inconclusive effect: the top four architectures lay within ~2 percentage points (CNN 91.5% vs Deep FFN 90.6%, within seed variability), while Random Forest lagged (79.7%), indicating that data quality and decision boundaries outweigh architectural complexity here. Chance-level random-label accuracy (~33%) rules out noise overfitting.

PSSM labels yielded lower accuracy than MHCflurry labels (82.6% vs 90.6%, on a separate pool), suggesting MHCflurry labels are at least as learnable as a deterministic scoring matrix. However, training on any computational label re-deposits labeler bias into downstream models, motivating provenance and WB-F1 reporting — paralleling a recent cross-task finding that immunogenicity predictors learn intra-HLA shortcut correlations (Zhang et al., 2026).

Cutpoint sensitivity explains the ~28-point gap between Deep FFN (90.6%) and NetMHCpan-4.1 (62.24%, 323/519) on the MHCflurry-labelled test set. Because MHCflurry and NetMHCpan both achieve high experimental-affinity AUC (~0.95; NetMHCpan 0.937 EL-rank, §3.6) and rank peptides almost identically (Spearman ρ = 0.96) — consistent with prior benchmarks (Paul et al., 2020; Zhao and Sher, 2018) — neither fidelity nor ranking explains the gap. Instead, it reflects where binder thresholds are drawn (cutpoint calibration, a 'free knob' in rare-event evaluation (Munim et al., 2026; Sanz-Guerrero and von der Wense, 2026)) amplified by the balanced prior (agreement rebounds to 96% under the natural prior). Single-labeler benchmarks therefore measure labeler-specific cutpoints and overstate generalisation. Box 1's countermeasures are allele-agnostic, whereas the ~4-fold offset is A\*02:01-specific and should be audited per allele.

At single-allele scale, BLOSUM62 outperformed small ESM-2 checkpoints: 2,880-dim t6 embeddings overfit 4,671 training peptides (93.3% single-split vs 82.2% CV), while t12 (90.9–91.5%) remained below BLOSUM62 (92.1% CV). Continued pre-training on HLA-associated peptides may improve PLM efficiency (Mares et al., 2025).

The non-canonical tail (where Deep FFN recovers 8/9 binders missed by an anchor rule) is distinct from cryptic and post-translationally modified peptides outside 9-mer unmodified models (Vo et al., 2025), though both are recognised frontiers for neoantigen discovery (Shapiro and Bassani-Sternberg, 2026). Recent transformer/PLM predictors improve canonical accuracy (Xu et al., 2026; Cheng et al., 2025; Li et al., 2026), but none has closed the non-canonical plateau — NetMHCpan-4.2 leaves it intact (§3.4) — and aligning four predictors (Deep FFN, MHCflurry, MUNIS, BigMHC) at 0.95 canonical sensitivity yields a persistent 0.45–0.65 plateau on uncurated Type B binders (Figure S2A, distinct from Table 5's 25 curated epitopes). Recent reviews similarly caution that out-of-distribution generalisation remains largely unresolved (Villanueva-Flores et al., 2025).

### Translational implications

p53 R248W (`MNWRPILTI`, ~3.5% of somatic TP53 mutations, IARC) and KRAS G12C (WB→SB enhancement, potentially synergistic with sotorasib/adagrasib) require experimental validation (e.g. IFN-γ ELISpot). Binding affinity alone does not establish immunogenicity: peptide–MHC kinetic stability predicts immunogenicity better than affinity (Harndahl et al., 2012; Backert and Kohlbacher, 2015; Jappe et al., 2020; Fasoulis et al., 2024), and low-affinity peptides can still trigger strong T-cell responses via peptide-exchange dynamics (Mitlehner et al., 2026).

### Limitations

Because training labels come from MHCflurry rather than experiments, our benchmark exhibits the label circularity it audits, quantified two ways. First, 40 of the 42 A\*02:01 IEDB epitopes overlap MHCflurry's training corpus (leaving only `YILEETSVM` and `YLQPRTFLL`, both recovered); similarly, 120 of the 125 frozen non-canonical epitopes (96%; 95% CI 90.9–98.7%) are in-corpus, with 4/5 recovery on corpus-absent peptides at 0.95 (Clopper–Pearson 95% CI 28.4–99.5%), leaving indirect similarity-mediated leakage possible. Second, on our temporal holdout (§3.5; MHCflurry 2.2.1's June 2020 weights verified from download metadata), A\*02:01 sensitivity drops ~10 points from pre-2021 to unseen post-2022 epitopes (0.915→0.81 at 0.95), framing the 42-epitope 97.6% (at 0.5) as an in-corpus upper bound. Additional scope limits: the ~4-fold cutpoint offset is A\*02:01-specific; NetMHCpan-4.2f evaluated locally (§3.4) leaves the A\*02:01 non-canonical MS deficit (33.9% vs 34.5% at EL <2%) and cutpoint offset intact; 519-peptide agreement (§3.1, §3.6) uses web-server calibration, which differs from standalone despite identical rankings (ρ = 1.0); per-allele benchmarks (n=25) carry wide CIs, though rebalanced pan parity is non-circular because none of the 125 frozen epitopes appears in the synthetic training set; and antigen processing (proteasomal cleavage, TAP transport) and experimental validation of neoepitopes remain outside scope.

## 5 Conclusion

Architecture choice mattered little: the top four models fell within ~2 percentage points (CNN 91.5% vs Deep FFN 90.6%), while Random Forest lagged (79.7%) and random-label nulls confirmed chance performance (~33%). Across five HLA class I alleles, trained models recover curated non-canonical binders (0.88–1.0) missed by anchor rules, yet miss 15–66% of population-scale non-canonical MS ligands (67,646 ligands), while a temporal holdout bounds A\*02:01 label-circularity inflation at ~10 points (0.915→0.81). Correcting three benchmark-composition artifacts — a degenerate null, stale checkpoints, and un-rebalanced pan collapse — demonstrates how evaluation design manufactures false findings. Finally, two concordant labelers (ρ = 0.96) agree on only 62% of balanced three-class hard labels (96% natural prior) and 73.4% binary at 2%, driven by a ~4-fold cutpoint offset resolved by alignment. Box 1 provides reusable safeguards; experimental validation of the non-canonical tail is the decisive next step.

## Figure legends

**Figure 1.** Controlled benchmark setup. (A) Model performance across six architectures on the MHCflurry-labelled test set (accuracy, 5-seed mean ± SD; † labeler evaluated on its own training distribution). (B) Label-source controls: MHCflurry (90.6%), PSSM (82.6%), random labels at chance (~33%). (C) Per-class F1 for the Deep FFN (weak-binder class is the primary locus of performance variation). (D) Encoding comparison: BLOSUM62 versus ESM-2 embeddings.

Alt text: Four bar charts showing (A) accuracy of six classifiers, (B) accuracy under three label sources, (C) per-class F1 scores for the Deep FFN, and (D) accuracy across five peptide-encoding strategies.

**Figure 2.** Multi-allele generalization and temporal holdout. (A) Canonical benchmark sensitivity and specificity for the five per-allele models. (B) Non-canonical binder sensitivity at a fixed 0.95 threshold — per-allele models versus a rebalanced pan-specific model (five-seed mean), showing the pan model reaches parity. (C) Temporal holdout: sensitivity at 0.95 on pre-2021 (largely in-corpus) versus post-2022 (unseen by the labeler) IEDB positives. Error bars are Wilson intervals; the post-2022 B\*44:03 group contains only 5 epitopes (every other group, 200), so that bar is hatched, labelled "n=5" and carries no interval. The dashed horizontal line marks the 0.90 sensitivity threshold.

Alt text: Three bar panels labelled A, B and C across five HLA alleles: (A) canonical sensitivity and specificity, both near 1.0; (B) non-canonical sensitivity for per-allele versus pan-specific models, mostly between 0.75 and 1.0; (C) temporal-holdout sensitivity comparing pre-2021 and post-2022 epitopes, where the final post-2022 bar is much lower, hatched diagonally and annotated n=5.

**Figure 3.** IEDB benchmark on the corrected 42-epitope set. (A) ROC curve (AUC 0.970) against 20 homopolymer negatives. (B) Confusion matrix at the 0.5 threshold (TN/FP/FN/TP counts). (C) Per-epitope binding scores for the 42 verified A\*02:01 positives, ordered by score and coloured by outcome (TP blue, FN orange); the single FN is `TLGIVCPIC`.

Alt text: Three panels labelled A, B and C: (A) a receiver-operating-characteristic curve with area under the curve 0.970; (B) a two-by-two confusion matrix with counts printed in each cell; (C) a dot plot of per-epitope binding scores for 42 epitopes, most points blue (correctly identified) and one orange (missed).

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

**Figure S3.** External validation and translation. (A) Independent validation ROC on the 6,524 experimentally measured binding affinities (3,438 binders, 3,086 non-binders); Deep FFN (AUC 0.942) and MHCflurry 2.x (AUC 0.952) track closely; NetMHCpan-4.1b scores (0.937 EL-rank / 0.960 BA-rank) are from the same 6,524-affinity set (§3.6). (B) TCGA immune-infiltration context: HLA-A/B/C, B2M, TAP1/2 and CD8A/B log2 fold-change in p53 R248W and KRAS G12V mutant versus wild-type tumours; no comparison reached significance after correction (adjusted p 0.984–0.985 for all 44 comparisons with finite log2FC; no raw p < 0.05). The diverging colour scale is clipped at ±0.6 log2FC, and six of the 44 comparisons with finite log2FC fall outside that range (maximum absolute log2FC 2.10), so those cells appear saturated; blank cells denote comparisons without log2FC values.

Alt text: Two panels labelled A and B: (A) two receiver-operating-characteristic curves for the Deep FFN and MHCflurry 2.x on 6,524 experimentally measured affinities, both hugging the top-left corner above a dashed diagonal; (B) a red-to-blue diverging heatmap of log2 fold-change in immune-infiltration scores, genes along the vertical axis and cancer type per mutation group along the horizontal axis, with a colour bar running from -0.6 to +0.6; most cells are pale, close to the neutral centre, six cells are fully saturated red or blue because their values lie beyond the clipped scale, and some cells are blank where no value was computed.

**Figure S4.** Recognition of mass-spectrometry-eluted ligands at scale. Per-allele percentage of unique 9-mer ligands eluted by mass spectrometry (mono-allelic cell lines, IEDB, frozen 2026-11-26) recognised by the MHCflurry-labelled Deep FFN (score ≥ 0.5), split by whether the ligand carries the allele's canonical anchor motif (blue) or violates it (orange); n denotes the number of unique ligands per allele (67,646 in total). The dashed line at 90% marks the approximate canonical-recognition ceiling, and the gap between the blue and orange bars quantifies the non-canonical frontier at population scale.

Alt text: Grouped bar chart across five HLA alleles, each with two bars — canonical anchor (blue) and non-canonical anchor (orange) — showing the percentage of mass-spectrometry-eluted ligands recognised by the model. The canonical bars are all near 90 to 100 percent, while the non-canonical bars range from about 34 percent for A\*02:01 and 42 percent for A\*01:01 to about 85 percent for A\*03:01, B\*07:02 and B\*44:03. Each allele is labelled with its sample size, ranging from about 4,400 to 37,100 ligands.

## Data and code availability

All code, trained models, feature matrices, prediction results, and the experimental-label benchmark (`experimental_label_scores.json`: 6,524 peptides — 3,438 binders with measured IC50 <500 nM and 3,086 non-binders with IC50 >5,000 nM) are available at github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (DOI: 10.5281/zenodo.23615308). The mass-spectrometry-eluted ligand sets (67,646 unique 9-mers across five alleles, `02_Data/cleaned/ms_eluted_*.csv`) and the scripts that fetch, score, and analyse them (`scripts/fetch_ms_eluted_ligands.py`, `scripts/analyze_ms_eluted.py`, `scripts/fig_ms_eluted_recognition.py`, `scripts/ms_threshold_sweep.py`, `scripts/ms_mhcflurry_percentile.py`; per-allele Deep FFN recognition rates and labeler-percentile ranks in `02_Data/cleaned/ms_threshold_sweep.json`, `ms_mhcflurry_percentile.json` (2.2.1) and `ms_mhcflurry_percentile_2537.json` (2.5.37); the non-canonical labeler-overlap check, `scripts/noncanonical_overlap_check.py` with `02_Data/cleaned/noncanonical_overlap_check.json` and `noncanonical_overlap_sensitivity.json`; the NetMHCpan-4.1/4.2 comparison, `scripts/run_netmhcpan42_compare.sh` and `scripts/analyze_netmhcpan42_compare.py` with `02_Data/cleaned/netmhcpan42_comparison.json`) are included in the same GitHub repository (the Zenodo archive holds the core code, models, and data as of the 2026-10-26 snapshot; the MS ligand sets and the frozen multi-allele and temporal snapshots are distributed on GitHub). The Deep FFN is distributed as the `pmhcbenchmark` Python package, with a `pmhc-predict` command-line tool and a Windows GUI (`pmhc_gui.py`, packaged via the `pmhc_predict.spec` PyInstaller spec); exported weights (`pmhc_models.npz`) enable tensorflow-free inference. The benchmark-hygiene analysis — the single-allele A\*02:01 benchmark together with the five-allele generalization (§3.4) and the temporal holdout (§3.5) — constitutes the complete study. A manuscript-consistency checker (`peptide_audit.py` with `audit_config.json`) automates the reference-order, factual-tripwire, and figure-inventory checks used in this audit.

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
Carri I, Schwab E, Podaza E, et al. Beyond MHC binding: immunogenicity prediction tools to refine neoantigen selection in cancer patients. Explor Immunol 2023:82-103. doi:10.37349/ei.2023.00091.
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
Nilsson JB, Greenbaum J, Peters B, Nielsen M. NetMHCpan-4.2: improved prediction of CD8+ epitopes by use of transfer learning and structural features. Front Immunol 2025;16:1616113.
Northcutt CG, Athalye A, Mueller J. Pervasive label errors in test sets destabilize machine learning benchmarks. Proc Conf Neural Inf Process Syst Datasets Benchmarks Track 2021.
O'Donnell TJ, Rubinsteyn A, Laserson U. MHCflurry 2.0: improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. Cell Syst 2020;11:42-48.
Paul S, Croft NP, Purcell AW, Tscharke DC, Sette A, Nielsen M, Peters B. Benchmarking predictions of MHC class I restricted T cell epitopes in a comprehensively studied model system. PLoS Comput Biol 2020;16:e1007757.
Peters B, Brenner SE, Wang E, Slonim D, Kann MG. Putting benchmarks in their rightful place: The heart of computational biology. PLoS Comput Biol 2018;14:e1006494.
Preibisch G, Tyrolski M, Kucharski P, et al. Resolution of recursive data corruption to transform T-cell epitope discovery. bioRxiv 2026. doi:10.64898/2026.03.30.710191.
Quandt J, Schlude C, Bartoschek M, et al. Long-peptide vaccination with driver gene mutations in p53 and Kras induces cancer mutation-specific effector as well as regulatory T cell responses. Oncoimmunology 2018;7:e1500671.
Rammensee HG, Friede T, Stevanovic S. MHC ligands and peptide motifs: first listing. Immunogenetics 1995;41:178-228.
Reynisson B, Alvarez B, Paul S, et al. NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. Nucleic Acids Res 2020;48:W449-W454.
Rives A, Meier J, Sercu T, et al. Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences. Proc Natl Acad Sci USA 2021;118:e2016239118.
Ruppert J, Sidney J, Celis E, et al. Prominent role of secondary anchor residues in peptide binding to HLA-A2.1 molecules. Cell 1993;74:929-937.
Sanz-Guerrero M, von der Wense K. Calibration as a first-class criterion in LLM evaluation. arXiv 2026;2609.26489.
Sasse L, Nicolaisen-Sobesky E, Dukart J, et al. Overview of leakage scenarios in supervised machine learning. J Big Data 2025;12:135.
Schuh MG, Daniluk A, Sieber SA. Auditing widely used biomolecular benchmarks reveals systematic data inconsistencies. Chem Sci 2026;17:17455-17467.
Shapiro IE, Bassani-Sternberg M. From prediction to precision: how immunopeptidomics advances neoantigen discovery. Trends Cancer 2026. doi:10.1016/j.trecan.2026.02.003.
Tadros DM, Racle J, Gfeller D. Predicting MHC-I ligands across alleles and species: how far can we go? Genome Med 2025;17:25.
Villanueva-Flores F, Sanchez-Villamil JI, Garcia-Atutxa I. AI-driven epitope prediction: a systematic review, comparative analysis, and practical guide for vaccine development. npj Vaccines 2025;10:207.
Vo TH, McNeela E, O'Donovan O, et al. Artificial intelligence and the evolving landscape of immunopeptidomics. Proteomics Clin Appl 2025. doi:10.1002/prca.70018.
Wang Y, Wu G, Liu X, et al. Comprehensive evaluation and explainable interpretation of peptide-HLA binding prediction tools. Genomics Proteomics Bioinformatics 2026. doi:10.1093/gpbjnl/qzag096.
Wohlwend J, Nathan A, Shalon N, et al. Deep learning enhances the prediction of HLA class I-presented CD8+ T cell epitopes in foreign pathogens. Nat Mach Intell 2025. doi:10.1038/s42256-024-00971-y.
Xu H, Ni Y, Chai Z, Cui X, Lei X, Liu L, Shan J, Qian C. TransBindpMHCI: a transformer-based model for pan-specific MHC-I peptide binding prediction. BMC Bioinformatics 2026;27:117.
Zhang Z, Wei L, Wu W, Qi H, Wang X. Cross-task interpretability through unified modeling reveals a universal shortcut bias in neoantigen prediction. Cell Genomics 2026;6:101214.
Zhao W, Sher X. Systematically benchmarking peptide-MHC binding predictors: From synthetic to naturally processed epitopes. PLoS Comput Biol 2018;14:e1006457.
