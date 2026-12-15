# GPB 投稿准备清单

> 目标刊：**Genomics, Proteomics & Bioinformatics (GPB)** — 中科院北京基因组所 + 中国遗传学会主办，现由 Oxford University Press 出版。
> 中科院 2 区 · IF 7.2 · 全 OA · 收 benchmark/algorithm/tools/software（2026-08 刚发 "Benchmarking..." 文）
> 稿件：《Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier》（reframed 五等位终版）

---

## 投稿系统
- **Editorial Manager**：https://www.editorialmanager.com/gpb/
- 官方指南：https://academic.oup.com/gpb/pages/general-instructions
- 稿件模板（RTF）：https://gpb.big.ac.cn/statics/file/gpb-manuscript-template.rtf
- 格式对照（中英）：https://gpb.big.ac.cn/statics/file/GPB_manuscript-matters_needing_attention_080325.rtf

## 稿件类型（选一个）
| 类型 | 限制 | 适配 |
|------|------|------|
| **Research article** | **< 6000 words**，原创研究 | ✅ 首选（`manuscript_plos_numbered.md` §1–4 正文 5,764 词 / 含 Box 1 共 **5,950 词**，低于 6,000 词上限）|
| Method | 4-6 pages，新方法/软件 | 备选 |
| Application note | 4-6 pages | 若压缩成工具稿 |

## 关键格式要求（2026-11-25 live 核实自官方指南）

| 项 | 要求 | 现状 |
|----|------|------|
| 摘要 | **≤200 词**，无引用、无缩写 | ✅ 实测 **186 词**（无引用、无未定义缩写；已移除 PLOS Author summary）|
| Title page | 标题/作者+单位/通讯邮箱/**running head ≤50 字符**/2-6 关键词/基金/致谢 | ✅ running head "Benchmark hygiene in peptide-MHC-I prediction" = 45 字符（≤50）；单位按出现顺序 1–3 编号 |
| 正文 | Research article <6000 词 | ✅ `manuscript_plos_numbered.md` §1–4 正文 **~5,799 词**（无插表 Box 1，余量充裕；1 Intro → 2 Results → 3 Discussion → 4 Methods）|
| **图片格式** | **仅 .jpeg/.jpg/.tiff/.eps**（.pdf/.bmp/.gif/.docx 一律不收）| ✅ **10 个 EPS**（6 主图 + S1–S4；同目录另附 10 个 `.pdf` 仅作本地预览），`audit_gpb_figures.py --column 146.6` 实测 **10/10 0 FAIL / 0 warn**（全部 min_pt ≥ 6.02 pt）|
| 多面板图 | 一图一个文件，面板标 A/B/C（左上角）| ✅ 全部 10 张均为多面板图，全大写 A/B/C/D，严格单调排列，由 `scripts/audit_gpb_figures.py` 回读验证 |
| 分辨率 | 照片/图片 ≥**350dpi**；line art ≥**600dpi**（精细线图 1200dpi）；矢量无分辨率限制 | ✅ 全矢量 EPS；内嵌栅格段（heatmap/colorbar）700 ppi 源分辨率 |
| 图题/图注 | 写在正文，不放进图文件；**每图须附 alt text**（`Alt text:` 前缀，置于图注下方）| ✅ **10/10 图**（Figure 1–6 + Figure S1–S4）均有 alt text，位于文末 Figure legends |
| 表格 | 编号，置正文末尾，可编辑格式（勿作图片）| ✅ **Tables 1–3** 位于文末（严格递增 1→3，2 页整洁收尾无跨页/无碰撞），**Tables S1–S8** 位于横版 `supplementary_tables.pdf/.docx`（严格递增 S1→S8，含 8 列五等位总表 S4）|
| 参考文献 | **任意可读格式**，AMA 11th 推荐（EndNote 模板 GPB3.ens）| ✅ **44 引用**，`peptide_audit.py` 校验 1..44 连续 + AMA first-cite 顺序 + 无 phantom/orphan |
| 补充材料 | 文档 PDF、数据 .zip；须正文引用 | ✅ `supplementary_figures.pdf` + `supplementary_tables.pdf/.docx` + `supplementary_data.zip` |
| Graphical abstract | **鼓励**（单独文件，如 graphical_abstract.tiff）| ✅ `graphical_abstract.tiff`（2026-12-13 已更新为统一标题、350 dpi LZW TIFF）|
| 中文名 | 可选：英文名后加简体中文名，如 `Zhuha Zhou (周珠哈)` | 国产刊福利 |

## 数据汇交（GPB 鼓励公开，非强制）
- GPB 官方政策为「强烈鼓励」公开数据/代码，**非强制**；唯一硬性要求是 COVID-19 相关稿须带 data availability statement。
- **GSA（原始测序数据）/ GWH（基因组组装）只收基因组序列数据**。本文为 benchmark 研究，只用公开 IEDB 数据、不产生任何新测序数据，故 GSA/GWH 不适用。
- 本文数据可用性已满足：Zenodo DOI `10.5281/zenodo.23615308` + GitHub `github.com/woodhaha/peptide-mhc-benchmark`（代码/模型/特征矩阵/预测），正文已有 Data and code availability 声明。

## APC
- 全 OA（OUP），但 **GPB 由中科院/PIIJ 承担大部分 APC**（官网 news/4 原文："covering the majority of the article processing charge"）；**Editors' pick 全免**。
- ⚠️ 具体研究论文字额需在 OUP 计费器或录用阶段确认（计费器默认展示 "Book review $3,625" 非研究论文字额）。中国通讯作者无低收入国豁免，但 CAS 补贴已大幅覆盖。
- 温医政策：GPB 属中科院系，安全（非 Frontiers/MDPI/Hindawi）。

## 待办清单（投稿前）
- [x] ① 摘要压到 ≤200 词，去缩写/引用 —— 实测 **186 词**
- [x] ② 补 running head（≤50 字符）—— 47 字符
- [x] ③ 图 PDF → EPS —— **10 个**（6 主图 + S1–S4），转换命令：
      `gs -dBATCH -dNOPAUSE -dSAFER -sDEVICE=eps2write -dEPSCrop -o <out>.eps <in>.pdf`
      （旧记录写的 "Figure1-9 + Figure10" 是 PLOS 时代编号，已随合并作废）
- [x] ④ 每图补 alt text（置于图注下）—— 10/10，含 S1–S4（2026-12-14 同步全部新图与图注）
- [x] ⑤ 多面板图确认 A/B/C 标注 —— 多面板图全大写 A/B/C/D，单面板 Figure S4 无多余面板字母，audit 回读验证
- [x] ⑥ 整理补充材料（PDF + DOCX + zip）—— `supplementary_figures.pdf` + `supplementary_tables.pdf/.docx` + `supplementary_data.zip`
- [x] ⑦ 可选 graphical abstract —— `graphical_abstract.tiff`（2026-12-13 已同步统一标题、350 dpi）
- [x] ⑧ Data Availability 写明 Zenodo + GitHub —— 已满足（正文已列；GSA/GWH 仅收序列数据，本文不适用，无需汇交）
- [x] ⑨ 作者加简体中文名（可选，国产刊惯例）—— 6 位作者均已加简体中文名
- [x] ⑩ 6 作者 ORCID 核对 —— 全部经 pub.orcid.org 验证存在且姓名与作者表一致

## 图件 QA（历史记录已归档；当前最终结果见下方 2026-12-14 状态）
- **当前最终状态（2026-12-15）**：`scripts/audit_gpb_figures.py --column 146.6` 实测 **10 figures | 0 FAIL | 0 warn**（全部印刷字号 ≥ 6.02 pt，Arial/Consolas 嵌入，内嵌栅格 700 ppi；`Fig 3` 重做为 6,524 ROC + 5方法对比 + 三队列分布、`Fig 4` 2×2合并校准/相关性/t-SNE、`Fig 5` A\*02:01序列规律升格、`S1–S4` 精简为4张均衡补充图）。

## 源文件位置
- 主稿（reframed 五等位，权威源）：`../06_Bioinformatics_Submission/manuscript_bioinformatics_v2.md`
- 主稿 numbered/投稿件：`../06_Bioinformatics_Submission/manuscript_plos_numbered.md` → `gpb_submission/manuscript_gpb.docx` & `manuscript_gpb.pdf`
- 图（**6 主图 + S1–S4 = 10 图**，2026-12-15 终版重构）：
  源 PDF `../06_Bioinformatics_Submission/figures/`，提交用 EPS（+ 同名本地预览 PDF）在本目录 `figures/`
  - 面板→图映射：Fig 1 = 架构/per-class F1/标签源/编码（`scripts/merge_figures.R`）；
    Fig 2 = 多等位 + 时间 holdout（`src/regenerate_multi_allele_figures.py`）；
    Fig 3 = 6,524 ROC + 5方法头对头 + 三队列分布（`scripts/regenerate_figure3.py`）；
    Fig 4 = 2×2 校准偏移 + 跨目标相关性 + t-SNE（`scripts/merge_fig4_fig5.py`）；
    Fig 5 = A\*02:01 阳/阴/预测序列规则与个案归因（`scripts/fig_sequence_motif_rules.py`）；
    Fig 6 = 蛋白/突变扫描（`scripts/merge_figures_fig6.R`）；
    S1 = 质控对照；S2 = 跨预测器+25,601单等位MS非经典瓶颈；S3 = 4×校准+探索性TCGA（`scripts/merge_supplementary.py`）；
    S4 = 五等位单等位MS SeqLogo图谱（`scripts/fig_sequence_motif_rules.py`）
  - 正文只引用 Figure 1–6 与 Figure S1–S4，无残留 Figure 7–10 / S5–S6 引用（已核）
- Cover letter：`gpb_submission/_internal/cover_letter_gpb.md` → `gpb_submission/cover_letter_gpb.docx/pdf`（已完成 GPB 定稿）
- ⚠️ 旧单等位版在 `../plos/`（**勿用**）
