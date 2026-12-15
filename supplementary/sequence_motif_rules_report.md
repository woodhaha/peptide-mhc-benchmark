# Five-Allele Peptide–MHC-I Sequence Rules, Positive/Negative Controls, and Target Design Report

**Date**: 2026-12-15  
**Source Models**: Pure-NumPy per-allele symmetric-BLOSUM62 Deep FFN (`pmhcbenchmark/data/pmhc_models.npz`)  
**Authoritative Data**: `06_Logs/roc_6524_scores.csv` (n = 6,524 experimental HLA-A\*02:01 affinities: 3,438 pos ≤ 500 nM / 3,086 neg ≥ 5,000 nM), `02_Data/cleaned/ms_eluted_monoallelic_*.csv` (n = 25,601 verified unmodified mono-allelic MS 9-mers across 5 alleles), `02_Data/cleaned/sequence_motif_rules_summary.json`  
**Figures**:
- `Figure 5` (`06_Bioinformatics_Submission/figures/Figure5_sequence_motif_rules.{pdf,png}` & `gpb_submission/figures/Figure5_sequence_motif_rules.{eps,pdf}`)
- `Figure S4` (`06_Bioinformatics_Submission/figures/FigureS4_five_allele_seqlogos.{pdf,png}` & `gpb_submission/figures/FigureS4_five_allele_seqlogos.{eps,pdf}`)

---

## 1. HLA-A\*02:01 Experimental Positives vs Negatives vs Model Predictions (n = 6,524)

On the 6,524 quantitative experimental HLA-A\*02:01 dataset, the per-allele Deep FFN (threshold `0.50`, ROC AUC `0.945`) partitions peptides cleanly into:
- **True Positives (TP)**: **3,084** (`89.7%` sensitivity)
- **False Negatives (FN)**: **354**
- **True Negatives (TN)**: **2,737** (`88.7%` specificity)
- **False Positives (FP)**: **349**

### 1.1 Golden Target Positions & Forbidden Residues (Figure 5A–B)

Combining experimental `log2(Odds Ratio)` (3,438 pos vs 3,086 neg) with Deep FFN in-silico Deep Mutational Scanning (DMS, 20 AA × 9 positions across 300 uniform random backgrounds):

| Position | Pocket / Role | Golden Target Residues (Favored) | Forbidden / Penalized Residues | Design Takeaway |
|---|---|---|---|---|
| **P1** | A-pocket (secondary) | **F** (+0.06), **Y** (+0.06), M (+0.02) | **P** (−0.04), **D** (−0.04), E | Aromatic P1 boosts borderline binders; avoid N-terminal Pro/acidic residues |
| **P2** | **B-pocket (Primary)** | **L** (+0.17), **M** (+0.16), **I** (+0.05), **Q** (non-canon H-bond) | **Y, H, F, W, K, R, D, E, P, N, S** | Primary switch; `Q` is the premier non-canonical B-pocket substitute |
| **P3** | D-pocket (secondary) | **M** (+0.03), **W** (+0.03), **F** (+0.03) | **R** (−0.03), **K** (−0.03) | Prime mutation-gain site (e.g., `p53 R248W`: removes −0.03 R penalty + adds +0.03 W) |
| **P4** | Central bulge | **D** (+0.03), **E** (+0.02), P (+0.01) | L, M (−0.01) | Mild acidic preference exposed toward TCR |
| **P5–P6** | Central / C-pocket | P5: F/W/I; P6: **I / L / V** (+0.02) | K, R (−0.02) | Hydrophobic core stabilizes anchor-deficient peptides (e.g., `SLLMWITQC`) |
| **P7** | E-pocket (secondary) | **F / Y / W** (+0.02), **V** | R, K (−0.02), G (in `KRAS WT`) | Key gain-of-binding switch (`KRAS G12V`: `P7 G→V` flips `0.45 → 1.00`) |
| **P8** | TCR-facing | Y, F, H (+0.01–0.02) | **C, D** (−0.01) | Avoid cysteine / acidic residues near C-terminus |
| **P9** | **F-pocket (Primary)** | **V** (+0.23), **L** (+0.14), **I** (+0.13), M | **D, H, K, R, E, P, F, Y, W, C** | Strict aliphatic C-terminal anchor; `A/T` tolerated only when paired with strong P2 `L/M` |

### 1.2 Pairwise `(P2, P9)` Compensatory Combinations Outside the Canonical Box (Figure 5C)

| `(P2, P9)` Pair | Class | n (6,524 set) | Experimental Pos % | Deep FFN Pred % | Actionable Interpretation |
|---|---|---:|---:|---:|---|
| **`(M, A)`** | Non-canonical | 36 | **91.7%** | 95.8% | Top non-canonical target: strong P2=M fully compensates P9=A |
| **`(L, A)`** | Non-canonical | 253 | **88.5%** | 94.9% | High-volume non-canonical binder family (also 738 mono-allelic MS ligands) |
| **`(Q, V)`** | Non-canonical | 86 | **79.1%** | 83.7% | Classic H-bond P2=Q + strong P9=V compensatory pair |
| **`(M, T)`** | Non-canonical | 18 | **77.8%** | 77.8% | Exact model calibration on P9=T compensation |
| **`(S, V)`** | Non-canonical | 25 | **76.0%** | 88.0% | Small polar P2=S rescued by P9=V |
| **`(F, V)`** | Non-canonical | 22 | **72.7%** | 54.5% | **Model underestimate (−18 pp)**: aromatic P2 partially missed |
| **`(L, C)`** | Non-canonical | 19 | **68.4%** | 52.6% | **Cysteine blind spot (−16 pp)**: oxidized/under-represented in MS |
| **`(Q, L)`** | Non-canonical | 70 | **65.7%** | 81.4% | Well-captured non-canonical Q-anchor family |
| **`(L, T)`** | Non-canonical | 103 | **64.1%** | 66.0% | Accurately predicted P9=T semi-canonical family |

### 1.3 Paired Positive / Negative / Trap / Predicted-Mutant Cases (Figure 5D)

| Category | Peptide | Experimental Ground Truth | Deep FFN Score | Per-Position Attribution Mechanism |
|---|---|---|---:|---|
| **TP (Canonical)** | `GILGFVFTL` | Pos (Flu M1) | **1.00** | Dual anchor lock: `P2=I (+0.29)`, `P9=L (+0.60)` |
| **TP (Non-canon rescued)** | `SLLMWITQC` | Pos (NY-ESO-1) | **0.76** | `P9=C` compensated across the chain by `P1 S (+0.25)`, `P2 L (+0.68)`, `P3 L (+0.32)`, `P5 W (+0.43)`, `P6 I (+0.60)`, `P8 Q (+0.28)` |
| **FN (Non-canon missed)** | `TLGIVCPIC` | Pos (HPV16 E7) | **0.00** | `P9=C (−0.21)` lacks aromatic/hydrophobic P1/P3/P5/P6 compensation |
| **TN (True Negative)** | `TCDGNTFTY` | Neg (IEDB A\*02:01) | **0.00** | Forbidden `P2=C` and `P9=Y`; zero positive anchor support |
| **FP (Anchor Trap)** | `MLREQLDQV` | **Neg** (`>5,000 nM`) | **1.00** | Canonical `P2=L (+0.64)` + `P9=V (+0.69)` fool both Deep FFN and MHCflurry (`20.2 nM`), while dense charged/polar core (`REQLDQ`) abolishes experimental binding |
| **Predicted Mutant Gain** | `LVVVGAVGV` | KRAS G12V candidate | **1.00** | Single `P7 G→V` substitution converts `P7` from `-0.42` to `+0.13` and amplifies `P2/P9` synergy (`+0.55` vs WT) |
| **WT Negative Control** | `LVVVGAGGV` | KRAS WT | **0.45** | Strong penalty at `P7=G (−0.42)` and `P4=V (−0.24)` keeps WT below binder threshold |

---

## 2. Five-Allele Sequence Rule Atlas (25,601 Verified Mono-Allelic MS Ligands, Figure S4)

| Allele | Canonical Primary Anchors (DMS Top) | Secondary Anchor Drivers (DMS) | Model-Recovered Non-Canonical Targets (`Top P2-P9`) | Model-Missed Blind Spots / Contaminants (`Top P2-P9`) |
|---|---|---|---|---|
| **HLA-A\*02:01** | `P2: L/M/I` (+0.17/+0.16/+0.05), `P9: V/L/I` (+0.23/+0.14/+0.13) | `P1: F/Y` (+0.06), `P3: M/W/F` (+0.03), `P4: D` (+0.03) | `L-A` (738), `Q-V` (210), `Q-L` (101), `L-T` (75), `I-A` (47) | `P2=P` endogenous background (651); `G-V` (31), `Y/F-L/F` (69) |
| **HLA-A\*01:01** | `P3: D/E` (+0.141/+0.031), `P2: T/S` (+0.066/+0.059), `P9: Y/F` (+0.414/+0.025) | `P1: Y/F` (+0.014), `P4: D/E/P` (+0.015), `P8: F/L/Y` (+0.013) | `D-Y` (38), `T-L` (34), `L-Y` (28), `T-V` (28), `A-Y` (19) | `P-L` (103, likely B\*07/co-elution), `D-Y` (20), `E-Y` (15), `V-L` (14) |
| **HLA-A\*03:01** | `P2: M/L/V` (+0.067/+0.048/+0.034), `P9: K/R/Y` (+0.432/+0.102/+0.057) | `P1: R/K` (+0.046/+0.038), `P3: Y/F` (+0.027/+0.023), `P5: P` (+0.012) | **`Q-K` (44)**, **`Q-R` (11)**, `G-K` (11), `F-K` (9), `Q-H` (5) | `L-L` (16), `L-V` (14), `A-L` (12), `I-L` (9), `P-K` (9) |
| **HLA-B\*07:02** | `P2: P` (+0.330), `P9: L/M/F` (+0.053/+0.036/+0.021) | **`P3: R/K` (+0.012/+0.009)**, `P8: A/T` (+0.013), `P6: P/R` (+0.010) | **`V-L` (221)**, **`P-A` (175)**, **`A-L` (163)**, `P-T` (60), `P-P` (50) — strongly supported by `P3=R` | **`F-L` (186), `F-F` (159), `Y-L` (123), `Y-F` (82)** = C1R endogenous `HLA-C*04:01` (`P2∈{F,Y}, P3=D`) |
| **HLA-B\*44:03** | `P2: E/D` (+0.355/+0.056), `P9: W/Y/F` (+0.079/+0.060/+0.043) | `P3: F/Y` (+0.013/+0.011), `P1: H/A` (+0.011), `P8: T/K/Q` (+0.010) | `E-Q` (1), `E-H` (1), `Q-W` (1) (only 18 total NC MS ligands) | `A-L` (2), `E-T` (1), `E-Q` (1), `E-A` (1), `N-F` (1) |

---

## 3. Practical Epitope Selection & Filtering Checklist Derived from These Rules

1. **Prioritize dual-validated non-canonical targets**: Beyond canonical anchors, `(L/M, A/T)` and `(Q, V/L)` on `A*02:01`, `Q-K/R` on `A*03:01`, and `V/A-L` + `P3=R` on `B*07:02` show both high experimental positivity and reliable Deep FFN recovery.
2. **Guard against canonical-anchor false-positive traps (`FP`)**: Even with ideal `P2=L/M` + `P9=V/L` anchors, dense central charged/polar runs (`P3–P8`, e.g., `MLREQLDQV`) or `P1 ∈ {P, D, E}` / `P3=R` frequently fail experimental binding despite near-1.0 computational scores — inspect per-position attributions and physicochemical balance before wet-lab synthesis.
3. **Audit cysteine and cell-line contaminants**: `P9=C` peptides (like `TLGIVCPIC`) suffer systematic false negatives in MS-trained models, while `P2=P` in A\*02:01 and `P2 ∈ {F, Y} + P3=D` in B\*07:02 MS panels signal endogenous co-eluted HLA contaminants rather than genuine target binders.
