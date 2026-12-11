# Submission Package — Genomics, Proteomics & Bioinformatics (GPB)

Single manuscript: **"The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization"**.

## Final deliverables

| File | Description |
|------|-------------|
| `manuscript_plos_numbered.md` | 投稿主稿（权威内容源，数字引用 [1–44]） |
| `manuscript_plos.docx` | PLOS 投稿 DOCX |
| `manuscript_plos.pdf` | PLOS 投稿 PDF |
| `cover_letter_plos.md` | PLOS 投稿信 |
| `manuscript_data_package.tar.gz` | 数据包（code / data / figures / models） |

> 内容源：`manuscript_bioinformatics_v2.md`（authoryear）→ `scripts/convert_refs_numbered.py` → `manuscript_plos_numbered.md`（numbered [1–44]）。GPB 提交件在 `../gpb_submission/`（`manuscript_gpb.docx/pdf` + `cover_letter_gpb.docx/pdf` + EPS 图）。

## LaTeX source（legacy — OUP Bioinformatics 目标，已弃用）

| Directory | Template |
|-----------|----------|
| `latex_template/` | 旧 OUP `bioinfo.cls` 模板 → 生成 `manuscript_bioinformatics.pdf`（仅存档） |

## Figures

| Location | Content |
|----------|---------|
| `figures/` | **当前主稿 10 图**：Figure1–6 + FigureS1–S4（PDF/PNG/SVG；EPS 提交件在 `../gpb_submission/figures/`） |
| `data_package/figures/` | ✅ 已按主稿编号重建（2026-12-11）：Figure1–6 + FigureS1–S4 PDF，与主稿一致。旧 PLOS 时代图存档于 `_archive/plos_era_figures/` |
| `latex_template/figures/` | ⚠️ 旧 Figure1–9 渲染目标（仅存档，勿用于提交） |
| `../05_Submission/supplementary/figures/` | 补充图 S1–S5（已撤回，不随主稿提交） |

## Data package

| File | Content |
|------|---------|
| `manuscript_data_package.tar.gz` | 主稿数据包（2026-12-11 重建，16 MB：含 MS 阈值扫描 / labeler-percentile / 版本比较分析 + `pmhc_models.npz`） |
| `data_package/` | 解包后的数据包（`code/` `data/` `figures/` `models/`） |

## Supplementary text（已撤回，不随主稿提交）

`../05_Submission/supplementary/` 为旧 Bioinformatics 时代遗留（旧标题「The Non-Canonical Frontier…」+ 缺 Table S4 + 缺 BigMHC + 含 meta 表），已从投稿清单移除，仅存档：
- `supplementary.tex` + `supplementary.pdf`（旧标题，已过时）
- `findings_summary_tables.md`（发现汇总表）
- `iedb_benchmark_results_v2.csv`（IEDB 基准数据）
- `MD_salt_bridge_supplementary.md`（MD 盐桥分析 — 已撤回）

## 投稿清单

1. **GPB（当前目标）**：`../gpb_submission/manuscript_gpb.docx/pdf` + `cover_letter_gpb.docx/pdf` + 主稿 Fig 1–6 / S1–S4（EPS）+ `manuscript_data_package.tar.gz`
2. PLOS Computational Biology（备选）：`manuscript_plos_numbered.md` + `cover_letter_plos.md` + 主稿 Fig 1–6 / S1–S4 + `manuscript_data_package.tar.gz`
