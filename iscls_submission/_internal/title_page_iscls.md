# Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier

**Authors**: Xiaopeng Zhuang^1^, Yunshi Huang^2^, Weisheng Chen^1^, Yiqi Cai^1^, Zhuxian Zhou^3,\*^, Zhuha Zhou^1,\*^

**Affiliations**:  
^1^ Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, Wenzhou 325000, Zhejiang, China  
^2^ Department of General Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, Wenzhou 325000, Zhejiang, China  
^3^ Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, Zhejiang, China  

^\*^ **Corresponding authors**:  
Zhuha Zhou, Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, Wenzhou 325000, Zhejiang, China. Email: zhouzhuha@wmu.edu.cn; Tel: +86-13968864476; ORCID: 0009-0005-1818-4789  
Zhuxian Zhou, Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, Zhejiang, China. Email: zhouzx@zju.edu.cn; ORCID: 0000-0002-7104-9915

**Author ORCIDs**: Xiaopeng Zhuang (0009-0003-4289-0734); Yunshi Huang (0009-0009-8852-1479); Weisheng Chen (0000-0002-5367-9446); Yiqi Cai (0000-0002-4014-6544); Zhuxian Zhou (0000-0002-7104-9915); Zhuha Zhou (0009-0005-1818-4789)

**Running head**: Benchmark hygiene in peptide–MHC-I prediction

**Keywords**: Peptide–MHC-I binding prediction; Benchmark hygiene; Label circularity; Cutpoint calibration; Immunoinformatics

**Manuscript type**: Original Research Article

**Target journal**: *Interdisciplinary Sciences: Computational Life Sciences*

**Publishing option**: Traditional Subscription Model (Hybrid, non-open-access)

---

## Statements and Declarations

### Supplementary Information
The online version contains supplementary material: **Online Resource 1** (`ESM_1_Supplementary_Figures.pdf`, Supplementary Figures S1–S4), **Online Resource 2** (`ESM_2_Supplementary_Tables.pdf`, Supplementary Tables S1–S7), and **Online Resource 3** (`ESM_3_Supplementary_Data.zip`, benchmark CSV tables and audit outputs).

### Data Availability
All benchmark datasets, frozen Immune Epitope Database (IEDB) snapshots (including the 25,601 verified mono-allelic mass-spectrometry-eluted ligands, zero-exact-overlap temporal holdout, unified non-canonical sets, 6,524 experimental-affinity scores, and NetMHCpan-4.1b/4.2f comparison tables), trained model checkpoints, and Supplementary Tables S1–S7 are openly available at https://github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (concept DOI: https://doi.org/10.5281/zenodo.23615308; latest version DOI: https://doi.org/10.5281/zenodo.25272537).

### Code Availability
All analysis, training, figure-generation, and auditing scripts — including the `pmhcbenchmark` Python package (`pmhc-predict` CLI and pure-NumPy weights `pmhcbenchmark/data/pmhc_models.npz`) and the standalone `peptide_audit.py` benchmark-hygiene CLI (Table 3) — are openly available under the MIT License at https://github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (https://doi.org/10.5281/zenodo.25272537).

### Funding
This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

### Competing Interests
The authors declare that they have no competing financial or non-financial interests (no conflict of interest).

### Ethics Approval
This study used only publicly available, de-identified data from the Immune Epitope Database (IEDB) and public reference protein sequences; no human subjects, animals, or identifiable patient-derived samples were involved, and no institutional ethics approval was required.

### Consent to Participate
Not applicable. This study analyzed exclusively publicly available, de-identified peptide sequences and assay records from the Immune Epitope Database (IEDB).

### Consent for Publication
Not applicable. No individual person's identifying details, images, or clinical records are contained in this manuscript.

### Author Contributions
**Xiaopeng Zhuang**: Conceptualization, Methodology, Software, Data curation, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. **Yunshi Huang**: Conceptualization, Methodology, Software, Data curation, Formal analysis, Investigation, Writing – original draft, Writing – review & editing. **Weisheng Chen**: Conceptualization, Methodology, Formal analysis, Investigation, Writing – original draft, Writing – review & editing. **Yiqi Cai**: Data curation, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. **Zhuxian Zhou**: Validation, Supervision, Writing – review & editing. **Zhuha Zhou**: Conceptualization, Supervision, Project administration, Writing – review & editing. All authors read and approved the final manuscript.

### AI Use Disclosure
AI-assisted tools (Claude Code / Anthropic and Antigravity / Google DeepMind) were used during software refactoring, automated consistency checking, and English language editing. All scientific design, statistical verification, data interpretation, and final manuscript text were authored, independently verified against raw outputs, and approved by the human authors, who take full responsibility for all content. No AI tools are listed as authors.

### Acknowledgments
We thank the Immune Epitope Database (IEDB) team for maintaining open immunopeptidomics archives and the Technical University of Denmark (DTU) Health Tech team for academic license access to standalone NetMHCpan-4.1b and NetMHCpan-4.2f.

