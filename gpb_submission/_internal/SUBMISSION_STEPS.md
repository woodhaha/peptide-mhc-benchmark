# GPB 投稿准备清单

> 目标刊：**Genomics, Proteomics & Bioinformatics (GPB)** — 中科院北京基因组所 + 中国遗传学会主办，现由 Oxford University Press 出版。
> 中科院 2 区 · IF 7.2 · 全 OA · 收 benchmark/algorithm/tools/software（2026-08 刚发 "Benchmarking..." 文）
> 稿件：《The Non-Canonical Frontier of Peptide–MHC-I Binding: A Benchmark-Hygiene Audit with Five-Allele Generalization》（reframed 五等位版，原 PLOS CB 稿 PCOMPBIOL-D-26-02715 被拒后改投；标题 2026-11 统一）

---

## 投稿系统
- **Editorial Manager**：https://www.editorialmanager.com/gpb/
- 官方指南：https://academic.oup.com/gpb/pages/general-instructions
- 稿件模板（RTF）：https://gpb.big.ac.cn/statics/file/gpb-manuscript-template.rtf
- 格式对照（中英）：https://gpb.big.ac.cn/statics/file/GPB_manuscript-matters_needing_attention_080325.rtf

## 稿件类型（选一个）
| 类型 | 限制 | 适配 |
|------|------|------|
| **Research article** | **< 6000 words**，原创研究 | ✅ 首选（正文约 3,900 词 / 含表 4,600 词，符合）|
| Method | 4-6 pages，新方法/软件 | 备选 |
| Application note | 4-6 pages | 若压缩成工具稿 |

## 关键格式要求（2026-11-25 live 核实自官方指南）

| 项 | 要求 | 现状 |
|----|------|------|
| 摘要 | **≤200 词**，无引用、无缩写 | ✅ 实测 175 词（无引用、无未定义缩写）|
| Title page | 标题/作者+单位/通讯邮箱/**running head ≤50 字符**/2-6 关键词/基金/致谢 | ✅ running head "Non-canonical frontier of peptide-MHC-I binding" = 47 字符（≤50）|
| 正文 | Research article <6000 词 | ✅ 正文约 3,900 词（含表 ~4,600 词）|
| **图片格式** | **仅 .jpeg/.jpg/.tiff/.eps**（.pdf/.bmp/.gif/.docx 一律不收）| ✅ **10 个 EPS**（6 主图 + S1–S4），见 `figures/` |
| 多面板图 | 一图一个文件，面板标 A/B/C（左上角）| ✅ 全部大写 A/B/C/D，由 `scripts/audit_gpb_figures.py` 从 artwork 文本层回读验证（2026-11-26 修复：Figure 2/3 原为小写 a/b/c）|
| 分辨率 | 照片/图片 ≥**350dpi**；line art ≥**600dpi**（精细线图 1200dpi）；矢量无分辨率限制 | ✅ 全矢量 EPS；内嵌栅格段（heatmap/colorbar）已由 100 ppi 提到 700 ppi 源分辨率 |
| 图题/图注 | 写在正文，不放进图文件；**每图须附 alt text**（`Alt text:` 前缀，置于图注下方）| ✅ 9/9 图有 alt text；补充图面板说明标题已从图内移入正文图注 |
| 表格 | 编号，置正文末尾，可编辑格式（勿作图片）| 8 表 + S1 ✅ |
| 参考文献 | **任意可读格式**，AMA 11th 推荐（EndNote 模板 GPB3.ens）| ✅ **44 引用**，`audit_consistency.py` 校验 1..44 连续 + AMA first-cite 顺序 + 字段级 Crossref 核实 + 无 phantom/orphan |
| 补充材料 | 文档 PDF、数据 .zip；须正文引用 | ✅ `supplementary_figures.pdf` + `supplementary_data.zip`；正文引用 Figure S1A/B/C、S2A/B、S3A/B、S4 |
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
- [x] ① 摘要压到 ≤200 词，去缩写/引用 —— 实测 175 词
- [x] ② 补 running head（≤50 字符）—— 47 字符
- [x] ③ 图 PDF → EPS —— **10 个**（6 主图 + S1–S4），转换命令：
      `gs -dBATCH -dNOPAUSE -dSAFER -sDEVICE=eps2write -dEPSCrop -o <out>.eps <in>.pdf`
      （旧记录写的 "Figure1-9 + Figure10" 是 PLOS 时代编号，已随合并作废）
- [x] ④ 每图补 alt text（置于图注下）—— 10/10，含 S1–S4（2026-12-13 同步修正 Fig 3C 蓝/橙图注）
- [x] ⑤ 多面板图确认 A/B/C 标注 —— 全大写，audit 从 artwork 回读验证
- [x] ⑥ 整理补充材料（PDF + zip）—— `supplementary_figures.pdf` + `supplementary_data.zip`
- [x] ⑦ 可选 graphical abstract —— `graphical_abstract.tiff`（2026-12-13 已同步统一标题、350 dpi）
- [x] ⑧ Data Availability 写明 Zenodo + GitHub —— 已满足（正文已列；GSA/GWH 仅收序列数据，本文不适用，无需汇交）
- [x] ⑨ 作者加简体中文名（可选，国产刊惯例）—— 6 位作者均已加简体中文名
- [x] ⑩ 6 作者 ORCID 核对 —— 全部经 pub.orcid.org 验证存在且姓名与作者表一致

## 图件 QA（2026-11-26，paper-figure Pass 0–4）
- 审计脚本：`../scripts/audit_gpb_figures.py --column 146.6`；结果 JSON：`../06_Logs/gpb_figure_audit.json`
- 检查项：EPS↔PDF 画布 1:1 断言、印刷字号 = 原始字号 ×（栏宽/画布宽）、字体族、内嵌栅格 ppi、面板字母大小写回读
- **COLUMN_MM = 146.6** 由 GPB 官方 RTF 模板页边距推得（paperw 11906 − margl/margr 1797×2 twips），**单一测量**；未用排版后文章 PDF 二次复核，故印刷字号按最保守栏宽报告
- 结果：**0 FAIL / 5 warn**（warn 均为印刷字号 5.2–6.0 pt，高于 5 pt 硬下限、低于 6 pt 舒适线；根因是各图画布宽 157–183 mm 不统一）
- 本轮修复：Figure 2/3 面板字母小写→大写；FigureS1 图例 6pt→7.5pt（原印刷 4.94pt 低于下限）；DejaVu Sans Mono 回退→Consolas；内嵌栅格 100→700 ppi 源；4 处图例/标注压数据或压标题；Figure 2C 的 B\*44:03 post-2022 组（n=5，其余组 n=200）加斜纹 + n 标注并在正文说明
- 已知未修（需排版决策，非缺陷）：9 图画布宽不统一 → 若 GPB 按栏宽缩放，字号会再乘 0.80–0.93；彻底解法是把全部画布统一为目标栏宽（scale = 1.000）

### 第二轮（2026-11-26，哈哥目检 Figure 1/6 标题后补的闸门）
`audit_print_layout` 类检查只看字号与面板字母，**看不见"文字画到画布外被裁"**——cairo_pdf 还会把它静默丢弃，
所以字号检查报 0 问题而标题其实撞在一起。实测 6 处：
- Fig 1 面板 A 标题 52 字符越过列宽，直接压在面板 C 标题上；C 标题自身右缘被裁
- Fig 1 面板 C/D 的柱外百分比标签（90.6% / 93.3% / 91.5% / 91.9%）超出 `xlim(0,100)` 被裁
- Fig 6 面板 B 标题与副标题右缘被裁；底部图例 4 个键太宽，"ENHANCED/WEAKENED/DESTROYED" 被裁
- Fig 6 面板 B 的 **-0.348 标签印进了行标签列，肉眼读成 -1.348**（数值被误读，最严重的一处）

修法：按 GPB"图题写正文、不嵌图内"的要求**删掉 Fig 1/6 的面板标题**（与 S1–S3 一致），保留短副标题；
`xlim 100 → 110` 给柱外标签留头；`scale_y_continuous(limits = ±0.62)` 给双向标签留头
（注意 delta 映射在 y 上，`coord_flip()` 只是视觉翻转，写成 `scale_x_*` 会报 Discrete value supplied to a continuous scale）；
图例键名改短（Created/Enhanced/Destroyed/Weakened，语义仍在正文图注）。

**闸门已加**：`audit_gpb_figures.py` 现在断言 ① 无任何文字 span 越出画布 ② PDF 文本条目数不低于同名 SVG 母版的 50%
（越界文字在 SVG 里存活、在 PDF 里消失）。反向对照已验：拿改前备份跑，脚本准确点名
`'Label source sets the prac'`、`'Mutation epitope score cha'`、`'DESTROY'` 等被裁字符串；当前 9 图 0 FAIL。

### 第三轮（2026-11-29，视觉 QA + 全图返修）
迁移 D:→F: 后 `audit_gpb_figures.py` 的 `ROOT` 与两个 R 脚本的 `outdir` 硬编码路径已修（D:→F:，R 脚本输出改指 masters 目录）。机器 QA 重跑 **0 FAIL / 4 warn**（10 图，含新增 S4；warn 仍为印刷字号 5.2–6.0pt 舒适线，非阻塞）。
用 qwen4-max 当审稿人 + pymupdf 几何实测复检，修掉机器闸门抓不到的「文字/图例压数据」类缺陷：
- **Fig2（唯一硬伤，已几何确认）**：B/C 面板 y 轴标题画到相邻面板柱上 → `wspace=0.5` + 图例键缩短（Rebalanced/Pre-2021/Post-2022）+ 0.90 线入图例
- **Fig3**：TP(绿)/FN(红) 红绿色盲不可辨 → 蓝/橙；C 的 0.5 阈值线加标注
- **Fig4**：x 轴 log 刻度未声明 → 加 `log scale`；两处标注加深色移位
- **Fig5**：图例压 t-SNE 橙色点 → 移右上 + 半透明白底框 + Okabe-Ito 色盲安全配色
- **Fig6**：数值标签压柱 → `hjust=0/1` 移柱外 + ylim ±0.72
- **S1**：B\*44:03 点遮挡 → rebalanced 换三角 marker；y=x / chance(33.3%) / threshold 0.5 标注
- **S2**：0.95 基线无标注 → 加 "canonical 0.95"
- **S3**：NA 与 0 同色 → NA 灰填充 + 色条注明；对角线标 "Chance (AUC=0.5)"
- **S4**：90% 参考线无标注 → 入图例
- Fig1 仅修路径（qwen 报 "100 vs %" 为误读，实为 "100.0%†" 脚注，未动）

视觉复检日志：`../06_Logs/qwen_visual_audit.txt`、`qwen_recheck.txt`、`qwen_final.txt`

## 源文件位置
- 主稿（reframed 五等位，权威源）：`../06_Bioinformatics_Submission/manuscript_bioinformatics_v2.md`
- 主稿 numbered/docx：`../06_Bioinformatics_Submission/manuscript_plos_numbered.md` / `manuscript_plos.docx`
- 图（**6 主图 + S1–S4 = 10 图**，PLOS 时代的 10 主图 + S1–S6 已在 2026-11-26 合并；S4 为 2026-11-27 新增）：
  源 PDF `../06_Bioinformatics_Submission/figures/`，提交用 EPS 在本目录 `figures/`
  - 面板→图映射：Fig 1 = 架构/per-class F1/标签源/编码（`scripts/merge_figures.R`）；
    Fig 2 = 原 Figure10 多等位 + 时间 holdout（`src/regenerate_multi_allele_figures.py`）；
    Fig 3 = ROC/混淆矩阵/逐表位（`scripts/regenerate_figure3.py`）；
    Fig 4 = cutpoint（`scripts/regenerate_figure8.py`）；
    Fig 5 = 跨预测器相关 + t-SNE（`scripts/merge_fig5_fig7.py`）；
    Fig 6 = 蛋白/突变扫描（`scripts/merge_figures_fig6.R`）；
    S1 = 原 S1+S3+S5；S2 = 原 S2+S4；S3 = 原 S6+S7（`scripts/merge_supplementary.py`）；S4 = MS-eluted 配体识别（`scripts/fig_ms_eluted_recognition.py`）
  - 正文只引用 Figure 1–6 与 Figure S1–S4，无残留 Figure 7–10 引用（已核）
- Cover letter：`gpb_submission/_internal/cover_letter_gpb.md` → `gpb_submission/cover_letter_gpb.docx/pdf`（已完成 GPB 定稿）
- ⚠️ 旧单等位版在 `../plos/`（**勿用**）
