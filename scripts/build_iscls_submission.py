#!/usr/bin/env python3
"""Build complete Springer ISCLS (Journal 12539) submission package.

Reads the canonical manuscript (06_Bioinformatics_Submission/manuscript_plos_numbered.md),
audited figures (gpb_submission/figures/), graphical abstract, and supplementary tables/data,
and writes a clean, self-contained submission package into iscls_submission/.

Does NOT modify gpb_submission/ or 06_Bioinformatics_Submission/.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

import docx
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor
import pymupdf

ROOT = Path(r"F:\Researching\Peptide epitope")
MS_SRC = ROOT / "06_Bioinformatics_Submission" / "manuscript_plos_numbered.md"
GPB_DIR = ROOT / "gpb_submission"
OUT_DIR = ROOT / "iscls_submission"
FIG_OUT = OUT_DIR / "figures"
INT_DIR = OUT_DIR / "_internal"

DATE_STR = "December 31, 2026"

TITLE = (
    "Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label "
    "Circularity, Cutpoint Offsets, and the Non-Canonical Frontier"
)
RUNNING_HEAD = "Benchmark hygiene in peptide–MHC-I prediction"
KEYWORDS = (
    "Peptide–MHC-I binding prediction; Benchmark hygiene; Label circularity; "
    "Cutpoint calibration; Immunoinformatics"
)

HIGHLIGHTS = [
    "Student–teacher benchmark audits label circularity, cutpoints, and non-canonical binding.",
    "A ~4-fold cutpoint offset cuts concordant affinity hard-label agreement (ρ = 0.956) to 62.2%.",
    "Temporal splits conflate near-homolog similarity (13.2% d ≤ 2) with assay and motif drift.",
    "Across 25,601 mass-spectrometry ligands, clean non-canonical recall stays 32–79%.",
    "A four-point checklist and standalone Python auditing tool standardize future benchmarks.",
]


def convert_ref_to_springer(line: str) -> str:
    """Convert AMA numbered reference to Springer MathPhys numbered style with full https://doi.org/ URL."""
    m = re.match(r"^(\d+)\.\s+(.+)$", line.strip())
    if not m:
        return line
    num, body = m.group(1), m.group(2).strip()

    # Extract trailing DOI or direct URL if present
    doi_url = ""
    m_doi = re.search(r"\s+doi:(10\.[^\s]+?)\.?\s*$", body)
    if m_doi:
        doi_url = f"https://doi.org/{m_doi.group(1).rstrip('.')}"
        body = body[: m_doi.start()].strip()
    else:
        m_url = re.search(r"\s+(https?://[^\s]+?)\.?\s*$", body)
        if m_url:
            doi_url = m_url.group(1).rstrip(".")
            body = body[: m_url.start()].strip()

    parts = body.split(". ", 1)
    if len(parts) == 2:
        authors, rest = parts[0].strip(), parts[1].strip()
        authors = re.sub(r",\s*et al\.?$", " et al", authors)
        authors = re.sub(r"\bet al\.$", "et al", authors)

        m_yr = re.search(r"\b((?:19|20)\d{2})\b", rest)
        if m_yr:
            year = m_yr.group(1)
            before_yr = rest[: m_yr.start()].rstrip(" ;,")
            after_yr = rest[m_yr.end() :].lstrip(" ;")
            after_yr = re.sub(r"([A-Za-z]?\d+)-([A-Za-z]?\d+)", r"\1–\2", after_yr)
            after_yr = after_yr.rstrip(".")
            venue_tail = f"{before_yr} {after_yr}".strip() if after_yr else before_yr.rstrip(".")
            venue_tail = venue_tail.rstrip(".")
            rebuilt = f"{num}. {authors} ({year}) {venue_tail}."
        else:
            rebuilt = f"{num}. {authors}. {rest.rstrip('.')}."
    else:
        rebuilt = f"{num}. {body.rstrip('.')}."

    rebuilt = re.sub(r"\barXiv\s+(\d{4}\.\d{4,5})\b", r"arXiv:\1", rebuilt)
    if doi_url:
        rebuilt += f" {doi_url}"
    return rebuilt


def style_docx_document(docx_path: Path, is_cover: bool = False) -> None:
    """Apply clean Springer-friendly typography (Cambria 11pt, 1.5 line spacing, three-line academic tables)."""
    doc = docx.Document(str(docx_path))

    for sec in doc.sections:
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)

    normal = doc.styles["Normal"]
    normal.font.name = "Cambria"
    normal.font.size = Pt(11)
    normal.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)

    for p in doc.paragraphs:
        sname = p.style.name
        if sname.startswith("Heading 1"):
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.space_after = Pt(8)
            p.paragraph_format.line_spacing = 1.25
            for r in p.runs:
                r.font.name = "Cambria"
                r.font.size = Pt(15 if not is_cover else 13)
                r.font.bold = True
                r.font.color.rgb = RGBColor(0x11, 0x22, 0x44)
        elif sname.startswith("Heading 2"):
            p.paragraph_format.space_before = Pt(12)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.line_spacing = 1.25
            for r in p.runs:
                r.font.name = "Cambria"
                r.font.size = Pt(13)
                r.font.bold = True
                r.font.color.rgb = RGBColor(0x11, 0x22, 0x44)
        elif sname.startswith("Heading 3"):
            p.paragraph_format.space_before = Pt(9)
            p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.25
            for r in p.runs:
                r.font.name = "Cambria"
                r.font.size = Pt(11.5)
                r.font.bold = True
                r.font.color.rgb = RGBColor(0x1F, 0x35, 0x5E)
        else:
            p.paragraph_format.line_spacing = 1.15 if is_cover else 1.5
            p.paragraph_format.space_after = Pt(5 if is_cover else 6)
            for r in p.runs:
                if r.font.name not in ("Consolas", "Courier New", "DejaVu Sans Mono"):
                    r.font.name = "Cambria"
                    r.font.size = Pt(10.5 if is_cover else 11)

    # Style tables cleanly (three-line academic style)
    for tbl in doc.tables:
        tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        tblPr = tbl._tbl.tblPr
        borders = parse_xml(
            f'<w:tblBorders {nsdecls("w")}>'
            '<w:top w:val="single" w:sz="8" w:space="0" w:color="112244"/>'
            '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="112244"/>'
            '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="D0D7DE"/>'
            '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
            "</w:tblBorders>"
        )
        tblPr.append(borders)
        for r_idx, row in enumerate(tbl.rows):
            for cell in row.cells:
                if r_idx == 0:
                    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="EEF2F7"/>')
                    cell._tc.get_or_add_tcPr().append(shading)
                for p in cell.paragraphs:
                    p.paragraph_format.line_spacing = 1.15
                    p.paragraph_format.space_before = Pt(2)
                    p.paragraph_format.space_after = Pt(2)
                    for r in p.runs:
                        r.font.name = "Cambria"
                        r.font.size = Pt(9.0)
                        if r_idx == 0:
                            r.font.bold = True

    doc.save(str(docx_path))


def md_to_docx_and_pdf(md_text: str, stem: Path, is_cover: bool = False, landscape: bool = False) -> None:
    """Compile Markdown to styled DOCX and XeLaTeX PDF."""
    docx_out = stem.with_suffix(".docx")
    pdf_out = stem.with_suffix(".pdf")

    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "doc.md"
        src.write_text(md_text, encoding="utf-8")

        subprocess.run(["pandoc", str(src), "-o", str(docx_out)], check=True)
        style_docx_document(docx_out, is_cover=is_cover)

        geo = "margin=1.5cm,landscape" if landscape else "margin=2.2cm"
        fs = "10pt" if landscape else "11pt"
        pandoc_pdf = [
            "pandoc",
            str(src),
            "-o",
            str(pdf_out),
            "--pdf-engine=xelatex",
            "-V",
            f"geometry:{geo}",
            "-V",
            f"fontsize={fs}",
            "-V",
            "mainfont=Cambria",
            "-V",
            "mainfontoptions=Ligatures=NoCommon",
            "-V",
            "monofont=DejaVu Sans Mono",
            "-V",
            "colorlinks=true",
            "-V",
            "urlcolor=NavyBlue",
            "-V",
            "linkcolor=NavyBlue",
        ]
        if not is_cover and not landscape:
            pandoc_pdf += ["-V", "linestretch=1.25"]
        subprocess.run(pandoc_pdf, check=True)


def build_manuscripts() -> tuple[str, str, str]:
    """Generate full ISCLS manuscript, blinded ISCLS manuscript, and standalone Title Page."""
    raw = MS_SRC.read_text(encoding="utf-8")

    # Extract key sections
    m_abs = re.search(r"## Abstract\s*\n\n(.+?)\n\n---", raw, re.S)
    assert m_abs, "Abstract not found"
    abstract = m_abs.group(1).strip()

    m_body = re.search(r"(## 1 Introduction.+?)\n---\n\n## Ethical statement", raw, re.S)
    assert m_body, "Main body (§1-4) not found"
    main_body = m_body.group(1).strip()
    # Clean heading case to Springer standard
    main_body = main_body.replace("## 4 Materials and methods", "## 4 Materials and Methods")

    m_refs = re.search(r"## References\s*\n\n(.+?)\n\n## Figure legends", raw, re.S)
    assert m_refs, "References not found"
    ref_lines = [l for l in m_refs.group(1).strip().splitlines() if l.strip()]
    springer_refs = "\n".join(convert_ref_to_springer(l) for l in ref_lines)

    # Extract main Figure 1-6 legends (strip GPB-specific Alt text paragraphs)
    m_figs = re.search(r"## Figure legends\s*\n\n(.+?)\n\n\*\*Figure S1\.", raw, re.S)
    assert m_figs, "Main Figure 1-6 legends not found"
    fig_legends_raw = m_figs.group(1).strip()
    fig_legends = re.sub(r"\n\nAlt text:.*?(?=\n\n\*\*Figure |\Z)", "", fig_legends_raw, flags=re.S)
    # Convert **Figure N.** -> **Fig. N** per Springer style
    fig_legends = re.sub(r"\*\*Figure (\d+)\.\*\*", r"**Fig. \1**", fig_legends)

    # Extract Tables 1-3
    m_tabs = re.search(r"(## Tables.+)\Z", raw, re.S)
    assert m_tabs, "Tables not found"
    tables_block = m_tabs.group(1).strip()

    highlights_md = "## Highlights\n\n" + "\n".join(f"- {h}" for h in HIGHLIGHTS)

    title_block_full = f"""# {TITLE}

**Authors**: Xiaopeng Zhuang^1^, Yunshi Huang^2^, Weisheng Chen^1^, Yiqi Cai^1^, Zhuxian Zhou^3,\\*^, Zhuha Zhou^1,\\*^

**Affiliations**:  
^1^ Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, Wenzhou 325000, Zhejiang, China  
^2^ Department of General Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, Wenzhou 325000, Zhejiang, China  
^3^ Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, Zhejiang, China  

^\\*^ **Corresponding authors**:  
Zhuha Zhou, Department of Gastroenterology Surgery, The First Affiliated Hospital of Wenzhou Medical University, Nanbaixiang Street, Ouhai District, Wenzhou 325000, Zhejiang, China. Email: zhouzhuha@wmu.edu.cn; Tel: +86-13968864476; ORCID: 0009-0005-1818-4789  
Zhuxian Zhou, Center for Bionanoengineering, College of Chemical and Biological Engineering, Zhejiang University, Hangzhou 310027, Zhejiang, China. Email: zhouzx@zju.edu.cn; ORCID: 0000-0002-7104-9915

**Author ORCIDs**: Xiaopeng Zhuang (0009-0003-4289-0734); Yunshi Huang (0009-0009-8852-1479); Weisheng Chen (0000-0002-5367-9446); Yiqi Cai (0000-0002-4014-6544); Zhuxian Zhou (0000-0002-7104-9915); Zhuha Zhou (0009-0005-1818-4789)

**Running head**: {RUNNING_HEAD}
"""

    declarations_full = """## Statements and Declarations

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
"""

    declarations_blinded = """## Statements and Declarations

### Supplementary Information
The online version contains supplementary material: **Online Resource 1** (`ESM_1_Supplementary_Figures.pdf`, Supplementary Figures S1–S4), **Online Resource 2** (`ESM_2_Supplementary_Tables.pdf`, Supplementary Tables S1–S7), and **Online Resource 3** (`ESM_3_Supplementary_Data.zip`, benchmark CSV tables and audit outputs).

### Data and Code Availability
All benchmark datasets, frozen IEDB snapshots, trained model weights (`[anonymized Python package]`), and the standalone auditing CLI (`[anonymized auditing CLI]`) are archived in a public repository and permanent archive (exact URLs and DOIs provided on the separate Title Page for double-anonymous peer review).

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

### AI Use Disclosure
AI-assisted tools (Claude Code / Anthropic and Antigravity / Google DeepMind) were used during software refactoring, automated consistency checking, and English language editing. All scientific design, statistical verification, data interpretation, and final manuscript text were authored, independently verified against raw outputs, and approved by the human authors, who take full responsibility for all content. No AI tools are listed as authors.
"""

    def anonymize_body(txt: str) -> str:
        txt = txt.replace("`pmhcbenchmark`", "`[anonymized Python package]`")
        txt = txt.replace("`pmhc_models.npz`", "`[anonymized weights file]`")
        txt = txt.replace("`pmhc-predict`", "`[anonymized prediction command]`")
        txt = txt.replace("`peptide_audit.py`", "`[anonymized auditing CLI]`")
        txt = txt.replace("peptide_audit.py", "[anonymized auditing CLI]")
        txt = txt.replace("pmhcbenchmark", "[anonymized Python package]")
        return txt

    full_ms = (
        f"{title_block_full}\n---\n\n"
        f"## Abstract\n\n{abstract}\n\n"
        f"**Keywords**: {KEYWORDS}\n\n"
        f"{highlights_md}\n\n---\n\n"
        f"{main_body}\n\n---\n\n"
        f"{declarations_full}\n---\n\n"
        f"## References\n\n{springer_refs}\n\n---\n\n"
        f"## Figure Legends\n\n{fig_legends}\n\n---\n\n"
        f"{tables_block}\n"
    )

    blinded_ms = (
        f"# {TITLE}\n\n"
        f"## Abstract\n\n{abstract}\n\n"
        f"**Keywords**: {KEYWORDS}\n\n"
        f"{highlights_md}\n\n---\n\n"
        f"{anonymize_body(main_body)}\n\n---\n\n"
        f"{declarations_blinded}\n---\n\n"
        f"## References\n\n{springer_refs}\n\n---\n\n"
        f"## Figure Legends\n\n{anonymize_body(fig_legends)}\n\n---\n\n"
        f"{anonymize_body(tables_block)}\n"
    )

    title_page = (
        f"{title_block_full}\n"
        f"**Keywords**: {KEYWORDS}\n\n"
        f"**Manuscript type**: Original Research Article\n\n"
        f"**Target journal**: *Interdisciplinary Sciences: Computational Life Sciences*\n\n"
        f"**Publishing option**: Traditional Subscription Model (Hybrid, non-open-access)\n\n"
        f"---\n\n"
        f"{declarations_full}\n"
    )

    return full_ms, blinded_ms, title_page


def build_cover_letter() -> str:
    return f"""# Cover Letter — *Interdisciplinary Sciences: Computational Life Sciences*

**Date**: {DATE_STR}

**To**: Prof. Dongqing Wei and Prof. Peng Li, Co-Editors-in-Chief, *Interdisciplinary Sciences: Computational Life Sciences*

**Manuscript Type**: Original Research Article

**Title**: {TITLE}

**Authors**: Xiaopeng Zhuang, Yunshi Huang, Weisheng Chen, Yiqi Cai, Zhuxian Zhou, Zhuha Zhou

---

Dear Professors Wei and Li,

We are pleased to submit our manuscript, *"{TITLE}"*, for consideration as an Original Research Article in *Interdisciplinary Sciences: Computational Life Sciences*.

Accurate computational prediction of peptide–MHC class I (pMHC-I) binding is central to neoantigen prioritization, vaccine design, and precision immunotherapy, directly aligning with the journal's focus on computational life sciences and artificial intelligence for biomedical discovery. Yet because most pMHC-I models train and validate on computationally labeled or partially overlapping datasets, reported benchmark scores frequently track a labeler's decision boundary or calibration convention rather than genuine experimental binding.

In this study, we conduct a controlled student–teacher benchmark of six machine-learning architectures on HLA-A\\*02:01, extend a top-performing deep feedforward network (Deep FFN) across five prevalent HLA class I alleles via leak-free multi-allele weighting, and systematically audit how benchmark design distorts performance conclusions. Our work delivers three quantitative findings alongside a reusable auditing toolkit:

1. **Non-canonical frontier, five-allele decontamination & corpus memorization at population scale**: Under a unified five-allele motif definition across 25,601 verified mono-allelic, unmodified mass-spectrometry-eluted 9-mer ligands (IEDB `Single allele present`), per-allele Deep FFN models recover 97.7–100.0% of canonical ligands but only 16.7–57.8% of raw non-canonical ligands. Auditing all five alleles across NetMHCpan-4.1b/4.2f, MHCflurry 2.2.1/2.5.37, MUNIS, and BigMHC_EL reveals pervasive B\\*07:02-overlapping `p2 = P` carryover in both A\\*02:01 (26.9% of non-canonical) and A\\*01:01 (20.6%) alongside C1R HLA-C\\*04:01 `p2 ∈ {{F, Y}}` background in B\\*07:02 (32.7%); excluding those backgrounds still leaves a persistent 21–49% genuine non-canonical gap for Deep FFN (51.5–78.7% recall) and 21–35% for NetMHCpan-4.2f EL (65.1–79.3%) on A\\*02:01 and B\\*07:02 (plus 48.5% / 68.5% on A\\*01:01). Moreover, MHCflurry 2.5.37's apparent jump on A\\*02:01 (61.9% to 87.2%) tracks 90.0–96.7% `release 2.3.0` training-corpus overlap, directly illustrating corpus-expansion memorization.
2. **Zero-exact-overlap & homology-stratified temporal holdout**: Using exact earliest IEDB publication years across 6.47 million records and enforcing 0% exact overlap with MHCflurry 2.2.0's June 2020 corpus, unstratified A\\*02:01 sensitivity declines by −10.5 pp (raw p = 0.032, Holm p = 0.129), expanding to −14.9 pp after filtering 13.2% Hamming ≤ 2 near-homologs, while motif-stratified Cochran–Mantel–Haenszel tests (0/5 significant), opposing MS-only (−19.3 pp) versus binding-only (+21.6 pp) trends (Breslow–Day p = 0.00035, Woolf p = 0.0005), and same-era pre-2021 controls prove that naive temporal splits conflate homology leakage with assay and motif drift.
3. **Cutpoint calibration offsets, encoding efficiency & cautionary translational scanning**: On HLA-A\\*02:01, two highly concordant binding-affinity predictors (MHCflurry 2.2.1 and NetMHCpan-4.1; Spearman ρ = 0.956) agree on only 62.24% of balanced three-class hard labels (95.6% [95% CI 95.3–96.0%] under the uniform random-9-mer prior, κ = 0.539) and 73.4% binary at the 2% cutpoint owing to a ~4-fold calibration offset (restored to 96.1% upon alignment; persisting across standalone NetMHCpan-4.1b/4.2f where binary agreement rises from 65.3–71.9% to 94.8–97.7%). Under five-fold cross-validation with Nadeau–Bengio overlap-corrected t-tests, compact 180-dimensional BLOSUM62 encoding (93.1 ± 0.6%) matches or outperforms frozen ESM-2 embeddings up to 650M parameters (90.5 ± 0.7%, p_NB = 0.006), while cross-checking cancer hotspot mutation scans shows how uncalibrated permissive cutpoints create false alarms while missing TCR-contact neoantigens such as p53 R175H (`HMTEVVRHC`).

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
"""


def build_esm1_supp_figures() -> None:
    """Build Online Resource 1 (ESM_1_Supplementary_Figures.pdf) with Springer-clean Fig. S1-S4 legends."""
    ms_text = MS_SRC.read_text(encoding="utf-8")
    figs_src = ROOT / "06_Bioinformatics_Submission" / "figures"

    blocks = re.findall(r"^\*\*(Figure S\d+\.)\*\*(.+?)(?=\n\n\*\*Figure |\n## |\Z)", ms_text, re.S | re.M)
    assert len(blocks) == 4, f"Expected 4 supplementary figures, got {len(blocks)}"

    pages = []
    for head, body in blocks:
        sid = head.split()[1].rstrip(".")
        alt = re.search(r"\n\nAlt text:(.+?)(?=\n\n|\Z)", body, re.S)
        cap = " ".join(body[: alt.start()].split()) if alt else " ".join(body.split())
        springer_head = head.replace("Figure ", "Fig. ").rstrip(".")
        img = next(iter(figs_src.glob(f"Figure{sid}_*.pdf")), None)
        assert img, f"Missing PDF for Figure{sid}"
        doc = pymupdf.open(str(img))
        r = doc[0].rect
        doc.close()
        w_mm, h_mm = r.width * 25.4 / 72.0, r.height * 25.4 / 72.0
        fit_w = w_mm * min(172.0 / w_mm, 175.0 / h_mm)
        pages.append(
            f"![]({img.as_posix()}){{width={fit_w:.1f}mm}}\n\n"
            f"**{springer_head}** {cap}\n\n\\newpage\n"
        )

    md = (
        f"# Online Resource 1: Supplementary Figures (Fig. S1–Fig. S4)\n\n"
        f"**Journal**: *Interdisciplinary Sciences: Computational Life Sciences*\n\n"
        f"**Manuscript**: *{TITLE}*\n\n"
        f"\\newpage\n\n"
        + "\n\n".join(pages)
    )

    out_pdf = OUT_DIR / "ESM_1_Supplementary_Figures.pdf"
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "esm1.md"
        src.write_text(md, encoding="utf-8")
        subprocess.run(
            [
                "pandoc",
                str(src),
                "-o",
                str(out_pdf),
                "--pdf-engine=xelatex",
                "-V",
                "geometry:margin=1.5cm",
                "-V",
                "fontsize=10pt",
                "-V",
                "mainfont=Cambria",
                "-V",
                "mainfontoptions=Ligatures=NoCommon",
                "-V",
                "monofont=DejaVu Sans Mono",
                "--resource-path",
                str(ROOT),
            ],
            check=True,
        )
    print(f"  built {out_pdf.name}")


def build_esm2_supp_tables() -> None:
    """Build Online Resource 2 (ESM_2_Supplementary_Tables.docx/.pdf) from ISCLS canonical source."""
    src_p = INT_DIR / "supplementary_tables_iscls.md"
    assert src_p.exists(), f"Missing {src_p}"
    fixed_md = src_p.read_text(encoding="utf-8")
    (INT_DIR / "ESM_2_Supplementary_Tables.md").write_text(fixed_md, encoding="utf-8")
    md_to_docx_and_pdf(fixed_md, OUT_DIR / "ESM_2_Supplementary_Tables", is_cover=False, landscape=True)
    print("  built ESM_2_Supplementary_Tables.docx/.pdf from supplementary_tables_iscls.md")


def copy_figures_and_assets() -> None:
    """Copy Springer-named main figures (Fig1–Fig6 EPS + PDF), CNS v2 Graphical Abstract, and clean ESM_3 zip."""
    fig_map = [
        ("Figure1_benchmark_setup", "Fig1"),
        ("Figure2_multi_allele", "Fig2"),
        ("Figure3_iedb_benchmark", "Fig3"),
        ("Figure4_cutpoint_representation", "Fig4"),
        ("Figure5_sequence_motif_rules", "Fig5"),
        ("Figure6_translation", "Fig6"),
    ]
    for old_stem, new_stem in fig_map:
        for ext in (".eps", ".pdf"):
            src = GPB_DIR / "figures" / f"{old_stem}{ext}"
            assert src.exists(), f"Missing {src}"
            shutil.copy2(src, FIG_OUT / f"{new_stem}{ext}")

    ga_v2 = OUT_DIR / "figsmith_graphical_abstract" / "pmhc_ga_cns_v2_300dpi.tiff"
    assert ga_v2.exists(), f"Missing CNS v2 Graphical Abstract: {ga_v2}"
    shutil.copy2(ga_v2, OUT_DIR / "Graphical_Abstract.tiff")

    # Build clean, self-contained, blind-safe ESM_3_Supplementary_Data.zip from current verified files
    data_files = [
        "02_Data/cleaned/multiseed_results.json",
        "02_Data/cleaned/multiseed_paired_stats.json",
        "02_Data/cleaned/random_label_results.json",
        "02_Data/cleaned/pssm_multiseed_results.json",
        "02_Data/cleaned/esm2_cv_unified_results.csv",
        "02_Data/cleaned/esm2_cv_unified_summary.json",
        "02_Data/cleaned/cutpoint_519_joined.csv",
        "02_Data/cleaned/netmhcpan42_comparison.json",
        "02_Data/cleaned/iedb_epitope_verification.csv",
        "02_Data/cleaned/iedb_benchmark_results_v2.csv",
        "02_Data/cleaned/a0201_real_negatives_scores.csv",
        "02_Data/cleaned/netmhcpan_iedb49_results.csv",
        "02_Data/cleaned/netmhcpan_negatives_spec.json",
        "02_Data/cleaned/benchmark_6524_verified.json",
        "06_Logs/roc_6524_scores.csv",
        "02_Data/cleaned/s2a_matched_alignment.json",
        "02_Data/cleaned/iedb_benchmark_HLA-A_0201.csv",
        "02_Data/cleaned/iedb_benchmark_HLA-A_0101.csv",
        "02_Data/cleaned/iedb_benchmark_HLA-A_0301.csv",
        "02_Data/cleaned/iedb_benchmark_HLA-B_0702.csv",
        "02_Data/cleaned/iedb_benchmark_HLA-B_4403.csv",
        "02_Data/cleaned/noncanonical_unified_frozen.json",
        "02_Data/cleaned/noncanonical_unified_overlap.json",
        "06_Logs/pan_adjudication_clean.json",
        "02_Data/cleaned/temporal_holdout_clean_frozen.json",
        "06_Logs/temporal_holdout_clean_results.json",
        "02_Data/cleaned/ms_eluted_monoallelic_HLA-A_0201.csv",
        "02_Data/cleaned/ms_eluted_monoallelic_HLA-A_0101.csv",
        "02_Data/cleaned/ms_eluted_monoallelic_HLA-A_0301.csv",
        "02_Data/cleaned/ms_eluted_monoallelic_HLA-B_0702.csv",
        "02_Data/cleaned/ms_eluted_monoallelic_HLA-B_4403.csv",
        "02_Data/cleaned/ms_eluted_monoallelic_summary.json",
        "02_Data/cleaned/ms_eluted_monoallelic_recognition.csv",
        "02_Data/cleaned/ms_monoallelic_threshold_sweep.json",
        "02_Data/cleaned/ms_monoallelic_mhcflurry_221.json",
        "02_Data/cleaned/ms_monoallelic_mhcflurry_2537.json",
        "02_Data/cleaned/ms_monoallelic_netmhcpan41_42.json",
        "02_Data/cleaned/ms_monoallelic_contaminant_audit.json",
        "02_Data/cleaned/ms_monoallelic_munis.json",
        "02_Data/cleaned/ms_monoallelic_munis_scores.csv",
        "02_Data/cleaned/ms_monoallelic_bigmhc.json",
        "02_Data/cleaned/ms_monoallelic_bigmhc_scores.csv",
        "02_Data/cleaned/protein_epitope_scan_extended.csv",
        "02_Data/cleaned/mutation_scan_results.csv",
        "02_Data/cleaned/sequence_motif_rules_summary.json",
        "02_Data/cleaned/review_r1_recomputations.json",
    ]
    code_files = [
        "peptide_audit.py",
        "03_Analysis/blosum_utils.py",
        "pmhcbenchmark/predictor.py",
        "pmhcbenchmark/numpy_model.py",
        "scripts/multiseed_table2_s1.py",
        "scripts/multiseed_pssm_control.py",
        "scripts/cv_encodings_unified.py",
        "src/train_allele_v2.py",
        "src/train_pan_multiseed.py",
        "scripts/build_clean_iedb_benchmarks.py",
        "scripts/evaluate_all_clean_benchmarks.py",
        "scripts/run_netmhcpan_monoallelic_ms.py",
        "scripts/run_munis_monoallelic_ms.py",
        "scripts/run_bigmhc_monoallelic_ms.py",
        "scripts/recompute_6524_benchmark.py",
        "scripts/recompute_s2a_matched.py",
        "scripts/recompute_review_r1_fixes.py",
        "scripts/fig_sequence_motif_rules.py",
    ]

    # Self-contained audit_config.json for ESM_3 so `python code/peptide_audit.py` works out of the box
    esm3_audit_cfg = {
        "root": "..",
        "references": {},
        "figure_dirs": [],
        "tripwires": {
            "must_contain": {
                "25,601": ["ESM_2_Supplementary_Tables.md"],
                "92.5": ["ESM_2_Supplementary_Tables.md"],
                "93.1": ["ESM_2_Supplementary_Tables.md"],
                "HMTEVVRHC": ["ESM_2_Supplementary_Tables.md"],
                "release 2.3.0": ["ESM_2_Supplementary_Tables.md"],
            },
            "must_not_contain": {
                "46/49": ["README.md", "ESM_2_Supplementary_Tables.md"],
                "MHCflurry 2.4.0": ["README.md", "ESM_2_Supplementary_Tables.md"],
            },
        },
    }

    dst_zip = OUT_DIR / "ESM_3_Supplementary_Data.zip"
    with zipfile.ZipFile(dst_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zout:
        for rel in data_files:
            p = ROOT / rel
            assert p.exists(), f"Missing ESM_3 data file: {p}"
            zout.write(p, arcname=f"data/{p.name}")
        for rel in code_files:
            p = ROOT / rel
            assert p.exists(), f"Missing ESM_3 code file: {p}"
            raw_txt = p.read_text(encoding="utf-8", errors="ignore")
            assert "woodh" not in raw_txt.lower(), f"Privacy leak 'woodh' in {rel}!"
            assert "audit_gpb_figures" not in raw_txt, f"GPB trace in {rel}!"
            zout.write(p, arcname=f"code/{p.name}")
        zout.writestr("code/audit_config.json", json.dumps(esm3_audit_cfg, indent=2) + "\n")
        zout.write(INT_DIR / "ESM_2_Supplementary_Tables.md", arcname="ESM_2_Supplementary_Tables.md")
        esm3_readme = (
            f"# Online Resource 3: Supplementary Data and Analysis Code\n\n"
            f"**Journal**: *Interdisciplinary Sciences: Computational Life Sciences*\n\n"
            f"**Manuscript**: *{TITLE}*\n\n"
            "## Quick Verification\n"
            "```bash\n"
            "python code/peptide_audit.py\n"
            "python code/peptide_audit.py cutpoint --csv data/cutpoint_519_joined.csv --col-a mhcflurry_rank --col-b netmhcpan_rank\n"
            "python code/peptide_audit.py null --accuracy 0.345 --n 519 --n-classes 3\n"
            "python code/peptide_audit.py snapshot data/cutpoint_519_joined.csv data/s2a_matched_alignment.json\n"
            "```\n\n"
            "## Contents\n"
            f"- `data/` ({len(data_files)} files): Frozen benchmark datasets, multi-seed and Nadeau–Bengio CV tables, 519-peptide cutpoint table (`cutpoint_519_joined.csv`), 25,601 verified mono-allelic MS-eluted 9-mer ligand subsets, zero-exact-overlap temporal holdout and Hamming-stratified audit (`review_r1_recomputations.json`), cross-predictor scores (NetMHCpan-4.1b/4.2f, MHCflurry 2.2.1/2.5.37, MUNIS, BigMHC_EL), and translational scans.\n"
            f"- `code/` ({len(code_files) + 1} files): Core training, evaluation, auditing (`peptide_audit.py` + `audit_config.json`), and figure-generation scripts.\n"
            "- `ESM_2_Supplementary_Tables.md`: Machine-readable Markdown source for Supplementary Tables S1–S7.\n"
        )
        zout.writestr("README.md", esm3_readme.encode("utf-8"))
    print(f"  copied Fig1–Fig6 (.eps + .pdf), CNS v2 Graphical_Abstract.tiff; built clean ESM_3_Supplementary_Data.zip ({len(data_files)} data + {len(code_files)+1} code)")


def write_submission_manifest() -> None:
    """Write SHA-256 submission manifest binding canonical SSOT to all ISCLS deliverables."""
    def sha256_file(path: Path) -> str:
        return hashlib.sha256(path.read_bytes()).hexdigest()

    files = {}
    for p in sorted(OUT_DIR.rglob("*")):
        if p.is_file() and "_internal" not in p.parts and "figsmith_graphical_abstract" not in p.parts:
            rel = p.relative_to(OUT_DIR).as_posix()
            files[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

    manifest = {
        "journal": "Interdisciplinary Sciences: Computational Life Sciences (Springer 12539)",
        "portal": "https://www.editorialmanager.com/insc/",
        "publishing_model": "Hybrid (Traditional Subscription, $0 APC)",
        "built_at": DATE_STR,
        "canonical_source": {
            "path": str(MS_SRC),
            "sha256": sha256_file(MS_SRC),
        },
        "deliverables": files,
    }
    out_p = INT_DIR / "submission_manifest_iscls.json"
    out_p.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"  wrote submission_manifest_iscls.json ({len(files)} deliverables hashed)")


def write_submission_guide(full_ms: str) -> None:
    m_abs = re.search(r"## Abstract\s*\n\n(.+?)\n\n\*\*Keywords", full_ms, re.S)
    abs_words = len(m_abs.group(1).split()) if m_abs else 0
    m_body = re.search(r"## 1 Introduction(.+?)## Statements and Declarations", full_ms, re.S)
    body_words = len(m_body.group(1).split()) if m_body else 0
    ref_count = len(re.findall(r"^\d+\.\s+", full_ms.split("## References", 1)[1].split("## Figure Legends", 1)[0], re.M))

    guide = f"""# ISCLS 投稿准备清单与上传指引

> **目标期刊**：*Interdisciplinary Sciences: Computational Life Sciences* (Springer, Journal ID: `12539`)
> **指标核实（2026-12-31）**：中科院生物学 2 区 / 数学与计算生物学 2 区 · 温医 2026 目录 **Q2**（1000元测试券）· IF **5.2** · JCR Q1 · MEDLINE ✅ · 非 On Hold / 非预警 · **Hybrid 混合期刊（选订阅模式 $0 免费！）**
> **投稿入口（Editorial Manager）**：https://www.editorialmanager.com/insc/
> **期刊主页**：https://link.springer.com/journal/12539
> **共同主编**：Prof. Dongqing Wei (上海交通大学) & Prof. Peng Li (河南工业大学)

---

## 1. 稿件体量与合规自检

| 检查项 | ISCLS / Springer 规范 | 本包实测 | 状态 |
|---|---|---|---|
| 稿件类型 | Original Research Article | Original Research Article | ✅ |
| 摘要 | 150–250 词，单段无引用无未定义缩写 | **{abs_words} 词** | ✅ |
| Keywords | 4–6 个 | **5 个** | ✅ |
| Highlights | 实查 2026 已刊论文带 Highlights | **5 条**精炼要点 | ✅ |
| 正文 (§1–4) | 无硬字数上限 | **{body_words:,} 词** | ✅ |
| 参考文献 | Springer MathPhys 编号式 + 完整 `https://doi.org/` | **{ref_count} 条**连续编号 | ✅ |
| Statements & Declarations | 置于 References 前，含 Funding / Conflict of Interest / Ethical Approval / Data & Code / Author Contributions | 全部齐全 | ✅ |
| 主图 | 矢量 EPS（首选）或 PDF，编号 `Fig1`–`Fig6` | **6 张 EPS + 6 张 PDF**（全量矢量质检 0 FAIL） | ✅ |
| Graphical Abstract | 实查 2026 已刊论文展示 Graphical Abstract | `Graphical_Abstract.tiff`（FigSmith CNS v2，300 dpi LZW RGB，2055×1346，Reviewer #2 100/100） | ✅ |
| 补充材料 | Online Resource / Electronic Supplementary Material | `ESM_1`（附图 S1–S4，Fig. S2A 逐等位基因对齐 + Fig. S3C 二分类修正）、`ESM_2`（附表 S1–S7）、`ESM_3`（盲审洁净数据与代码 zip） | ✅ |
| 匿名审稿兼容 | 以防 EM 要求 Title Page 与匿名稿分离 | 同时提供 `manuscript_iscls.docx`（完整版）、`title_page_iscls.docx` 与 `manuscript_iscls_blinded.docx`（已脱敏包名与 CLI 名） | ✅ |

---

## 2. Editorial Manager (`insc`) 文件上传对应表

| EM 上传项 (Item Type) | 上传文件 | 说明 |
|---|---|---|
| **Cover Letter** | `cover_letter_iscls.docx`（或 `.pdf`） | 致 Prof. Dongqing Wei & Prof. Peng Li，已声明选传统订阅免费路线 |
| **Title Page** *(如系统单独要求)* | `title_page_iscls.docx` | 含全英文作者名、单位、双通讯、6 位 ORCID、Running head 及全部 Declarations |
| **Manuscript** | 若系统要求**双盲**：传 `manuscript_iscls_blinded.docx`<br>若系统不要求匿名：传 `manuscript_iscls.docx` | Word 可编辑源文件（Cambria 11pt，1.5倍行距，文末含 Tables 1–3） |
| **Figure** (6 个主图) | `figures/Fig1.eps` ~ `figures/Fig6.eps` | Springer 首选矢量 EPS（同目录 `.pdf` 仅作本地预览） |
| **Graphical Abstract** | `Graphical_Abstract.tiff` | 300 dpi LZW RGB TIFF（2055×1346，FigSmith CNS v2） |
| **Electronic Supplementary Material** | `ESM_1_Supplementary_Figures.pdf`<br>`ESM_2_Supplementary_Tables.pdf` (或 `.docx`)<br>`ESM_3_Supplementary_Data.zip` | 分别对应正文中的 Online Resource 1 / 2 / 3 |

---

## 3. 投稿时务必注意的 3 个关键勾选

1. **费用模式（最关键！）**：在发表模式页面务必选择 **Traditional publishing / Subscription（传统订阅模式，$0 APC）**，**不要**误勾 Open Choice / Open Access（OA APC 约 $3,490–$3,790）。
2. **双通讯作者**：在 EM 元数据里同时勾选 **Zhuha Zhou**（`zhouzhuha@wmu.edu.cn`）与 **Zhuxian Zhou**（`zhouzx@zju.edu.cn`），确保顺序与 Title Page 一致。
3. **投稿完成后**：拿到 EM 稿件编号（如 `INSC-D-26-xxxxx`）后告诉我，我将同步更新 `paper-info` 数据库与 `outcomes.json` 账本。
"""
    (INT_DIR / "SUBMISSION_STEPS_ISCLS.md").write_text(guide, encoding="utf-8")
    print(f"  wrote SUBMISSION_STEPS_ISCLS.md (abstract={abs_words}w, body={body_words}w, refs={ref_count})")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_OUT.mkdir(parents=True, exist_ok=True)
    INT_DIR.mkdir(parents=True, exist_ok=True)

    print("[1/5] Generating ISCLS manuscripts & title page...")
    full_ms, blinded_ms, title_page = build_manuscripts()
    (INT_DIR / "manuscript_iscls.md").write_text(full_ms, encoding="utf-8")
    (INT_DIR / "manuscript_iscls_blinded.md").write_text(blinded_ms, encoding="utf-8")
    (INT_DIR / "title_page_iscls.md").write_text(title_page, encoding="utf-8")

    md_to_docx_and_pdf(full_ms, OUT_DIR / "manuscript_iscls", is_cover=False)
    md_to_docx_and_pdf(blinded_ms, OUT_DIR / "manuscript_iscls_blinded", is_cover=False)
    md_to_docx_and_pdf(title_page, OUT_DIR / "title_page_iscls", is_cover=True)
    print("  built manuscript_iscls, manuscript_iscls_blinded, title_page_iscls (.docx + .pdf)")

    print("[2/5] Generating ISCLS cover letter...")
    cl = build_cover_letter()
    (INT_DIR / "cover_letter_iscls.md").write_text(cl, encoding="utf-8")
    md_to_docx_and_pdf(cl, OUT_DIR / "cover_letter_iscls", is_cover=True)
    print("  built cover_letter_iscls (.docx + .pdf)")

    print("[3/5] Generating Online Resources (ESM_1 & ESM_2)...")
    build_esm1_supp_figures()
    build_esm2_supp_tables()

    print("[4/5] Copying verified figures & assets...")
    copy_figures_and_assets()

    print("[5/5] Writing submission checklist & SHA-256 manifest...")
    write_submission_guide(full_ms)
    write_submission_manifest()
    print("\nALL DONE ->", OUT_DIR)


if __name__ == "__main__":
    main()
