# PLOS CB 投稿分步操作（人工步骤）

> 稿件已 100% 就绪。以下只需通讯作者账号逐项填写/上传，~10 分钟。

## 入口

1. 打开 https://journals.plos.org/ploscompbiol/submit → 跳转 Editorial Manager
2. 用通讯作者 **ORCID** 登录（Xiangyang Xue `0000-0002-8670-2016` 或 Zhuha Zhou `0009-0005-1818-4789`）

## 1. Article Type

选 **Benchmark**。若下拉无此项，选 **Research Article**（cover letter 已说明属 Benchmark 类别，编辑会归类）。

## 2. 基本信息（逐项粘贴）

**Title**：
> Benchmark Hygiene Reveals the Non-Canonical Frontier of Peptide-MHC-I Binding Prediction

**Abstract**（从 `manuscript_plos.docx` 复制，或粘贴以下）：
> Peptide-MHC-I binding predictors are routinely trained on computationally labelled data, yet benchmark scores that reproduce a labeler's decision boundary are rarely separated from true binding accuracy. We present a controlled benchmark of six deep-learning architectures for HLA-A\*02:01 under multi-seed uncertainty, and demonstrate how benchmark composition manufactures false conclusions: two apparent findings dissolved under re-analysis, each traced to a benchmark-composition artifact. The genuinely hard problem is non-canonical binding: the trained model recovers binders that a zero-parameter anchor rule misses. We validate against 42 re-verified IEDB epitopes (97.6% sensitivity), and show that two high-fidelity predictors that rank peptides almost identically (Spearman ρ = 0.96) nevertheless give the same hard label to only 62% of peptides, a discrepancy that reflects a ~4-fold offset in their percentile cutpoints and largely vanishes when the cutpoints are aligned. A benchmark-hygiene checklist distils the countermeasures. Code, models, and data are available at github.com/woodhaha/peptide-mhc-benchmark.

**Keywords**：`peptide-MHC` `binding prediction` `benchmark` `immunoinformatics` `HLA`

## 3. Authors

7 人，顺序与 ORCID（EM 会要求逐个填 ORCID 自动带出）：

1. Yunshi Huang `0009-0009-8852-1479`（共一作 †）
2. Weisheng Chen `0000-0002-5367-9446`（共一作 †）
3. Yiqi Cai `0000-0002-4014-6544`
4. Xiaopeng Zhuang `0009-0003-4289-0734`
5. Zhuxian Zhou `0000-0002-7104-9915`
6. Xiangyang Xue `0000-0002-8670-2016`（通讯 *）
7. Zhuha Zhou `0009-0005-1818-4789`（通讯 *）

## 4. 文件上传

| 系统字段 | 文件 |
|---------|------|
| Manuscript | `plos/manuscript_plos.docx` |
| Cover Letter | `plos/cover_letter_plos.pdf` |
| Figure 1–9 | `plos/figures/Figure1.pdf` … `Figure9.pdf`（9 个单独上传）|

## 5. Data Availability Statement（粘贴）

> All code, trained models, feature matrices, prediction results, and the experimental-label benchmark (`experimental_label_scores.json`: 6,524 peptides — 3,438 binders with measured IC50 <500 nM and 3,086 non-binders with IC50 >5,000 nM) are available at https://github.com/woodhaha/peptide-mhc-benchmark and archived at Zenodo (DOI: 10.5281/zenodo.23615309). The Deep FFN is distributed as the `pmhcbenchmark` Python package, with a `pmhc-predict` command-line tool and a standalone Windows GUI (`pmhc_predict.exe`); exported weights (`pmhc_models.npz`) enable tensorflow-free inference.

## 6. Suggested Reviewers（cover letter 里同款）

1. Morten Nielsen — DTU（NetMHCpan 开发者）
2. Bjoern Peters — La Jolla Institute for Immunology（IEDB）
3. Sayash Kapoor — Princeton（可复现性/数据泄漏方法学）

## 7. Declarations

- **Competing interests**：The authors declare no competing interests.
- **Funding**：This research did not receive specific grant funding.
- **Ethics**：Public de-identified IEDB/protein data only；no human/animal subjects，no ethics approval required.
- **AI disclosure**：见 cover letter 末尾（AI 辅助代码/编辑，无 AI 作者）。

## 8. 提交前自检（全部 ✅）

- [x] GitHub 仓库 public + 最新（7 commits 已推送）
- [x] Zenodo DOI `10.5281/zenodo.23615309` 已生效
- [x] 9 图 PDF（Arial 矢量）
- [x] 作者 ORCID 7/7
- [x] audit 全绿（34 引用无 orphan/phantom）
