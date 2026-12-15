# Round 1 四审稿人模拟会审综合报告（GPB 投稿前）

- **日期**：2026-12-14
- **目标稿件**：`06_Bioinformatics_Submission/manuscript_bioinformatics_v2.md`（及编译版 `gpb_submission/manuscript_gpb.docx`、`gpb_submission/_internal/cover_letter_gpb.md`）
- **目标期刊**：*Genomics, Proteomics & Bioinformatics* (GPB, Research Article)
- **判定**：**不建议按现状直接投稿（若直投将面临 Major Revision / Reject）**。四位独立审稿人交叉核验底层代码与数据后，发现多项代码/数据层硬伤（含数据泄漏、编码矩阵错误、索引错位、语料污染），必须**先修数据与代码 → 再更新数字与图件 → 最后修订正文与格式**。

```text
=== Round 1 会审统计 ===
R1 (统计/方法):      12 Major /  8 Minor
R2 (领域专家):        7 Major /  5 Minor
R3 (生信/代码审计):  10 Major /  7 Minor
R4 (编辑/严谨性):    11 Major / 10 Minor
→ 去重合并后：14 类核心 Major（Tier 1 代码/数据硬伤 9 项 + Tier 2 正文/GPB规范/可复现性 5 项）+ 15 项 Minor
```

---

## Tier 1：必须先修代码/数据的硬伤（9 项，多审稿人交叉独立实证）

### M-T1. Temporal Holdout「post-2022 未见表位」存在 63.7% 精确 `(allele, peptide)` 语料污染【R1-M1 / R2-M3 / R3-M1 / R4-M5】
- **位置**：Abstract L23、§3.5 L165、Table 6 L167–175、Fig 2C L251、Limitations L239、Conclusion L243；代码 `src/rerun_temporal_holdout.py:77–88`；数据 `02_Data/cleaned/temporal_holdout_frozen.json`。
- **实证问题**：
  - `rerun_temporal_holdout.py` 未按最早发表日期分组，而是按 IEDB API 默认返回顺序将每条肽归入最先出现的 bin，且**从未排除 MHCflurry 2.2.0（2020-06）训练语料**。
  - 将 `temporal_holdout_frozen.json` 与 MHCflurry 2.2.0 训练语料（`train_data.csv.bz2` ∪ `models.combined/train_data.csv.bz2`）交叉核对：号称“未见”的 post-2022 组中 **63.7% (513/805) 精确 `(allele, peptide)` 对**（**74.9% = 603/805 序列**）已在训练语料中：
    - `HLA-A*02:01`：84/200 (42.0%) 精确对在语料内；116 条真正未见肽的 sens@0.95 降至 **0.698**（较 0.915 跌 **21.7 个百分点**，远超文中声称的 ~10 个点）。
    - `HLA-A*01:01`：158/200 (79.0%) 在语料内（甚至高于 pre-2021 的 73.0%），直接导致文中反常上升 `0.755→0.875`；真正未见的 42 条肽敏感度暴跌至 **0.500**。
    - `HLA-A*03:01`：146/200 (73.0%) 在语料内；真正未见的 54 条肽敏感度为 **0.722**（并非文中声称的“flat”）。
    - `HLA-B*07:02`：125/200 (62.5%) 在语料内；真正未见的 75 条肽敏感度为 **0.920**。
    - `HLA-B*44:03`：0/5 (0%) 在语料内（唯一真正未见组，敏感度 **0.400**）。
- **改法**：按每条 `(allele, peptide)` 的 IEDB **最早** `reference__date` 分箱，显式剔除 MHCflurry 2.2.0 训练语料（并可分层报告序列相似度过滤子集），用固定种子随机抽样替代 API 截断，重算 Table 6、Fig 2C 及 Abstract/§3.5/Limitations/Conclusion（补全 pre-2021 的 `n`、95% CI 与 Fisher 检验）。

### M-T2. HLA-B\*07:02 锚定位索引错位 Bug（P3 误作 P2）+ 未披露 50/50 偏置采样 + Pan 模型拆分前 4× 过采样数据泄漏【R1-M2 / R2-M4 / R3-M2】
- **位置**：§2.6 L76、§3.4 L147、Table 5、§4 L219、Limitations L239；代码 `src/train_allele_v2.py:22,54,78–86,141–156`、`src/train_pan_allele.py:31–41`、`src/train_pan_multiseed.py:12,23–25,55–68`。
- **实证问题**：
  1. **P3-vs-P2 索引错位**：`train_allele_v2.py:54` 写为 `"HLA-B*07:02": {2: "P", 8: "LIMF"}`，0-based 索引 `2` 是 **P3** 而非 P2！实测 `data/train_HLA-B_0702.npz` (n=606) 与 `_big.npz` (n=1,188) 中 63.5%–63.7% 肽段在 **P3** 为 Proline，导致 B\*07:02 样本量被压缩 22 倍（606 vs A\*02:01 的 13,125），进而迫使 `train_pan_allele.py` 将 5 个等位全降采样到 1,188——**制造了文中大书特书的“naive pan collapse”**。
  2. **拆分前 4× 有放回过采样泄漏**：`train_pan_multiseed.py:24–25` 在 90/10 train/test split（L60–63）和 `validation_split=0.1` **之前**执行了 B\*07:02 4× 有放回复制，导致完全相同的 B\*07:02 肽段泄漏进验证集与测试集（且 `set_random_seed(42)` 放在循环外）。
  3. **Methods 失实**：§2.6 声称“50,000 random 9-mers”，实际 `MIX_RATIO = 0.5` 为 25,000 条经典锚点偏置肽 + 25,000 条随机肽；且超参（Dropout 0.4/0.4/0.3、batch 64、val 0.1、patience 15、非分层切分）与 §2.3 全部不符且未披露；Limitations L239 称 pan parity “non-circular” 亦自相矛盾（120/125 在教师语料内）。
- **改法**：修正 `ANCHORS["HLA-B*07:02"] = {1: "P", 8: "LIMF"}`，重生成 B\*07:02 训练数据并重训单等位及 Pan 模型（分层切分严格先于训练集内加权/重平衡，优先 sample_weight 而非复制），如实披露 50/50 采样与超参，并重写“naive pan collapse”叙事。

### M-T3. 22 个脚本及 `pmhcbenchmark` 存在 BLOSUM62 矩阵录入错误（`BLOSUM62[W, H] = +2` 而非 `-2`）【R3-M3】
- **位置**：`src/train_allele_v2.py:43`、`experimental_label_benchmark.py:38`、`save_deepffn_scores.py:5,10`、`pmhcbenchmark/predictor.py:26` 等 22 个 Python 文件 vs `03_Analysis/blosum_utils.py:28`。
- **实证问题**：标准对称 BLOSUM62 中 `W–H = -2`，`blosum_utils.py` 正确，但其余 22 个文件复制粘贴了 `+2`，破坏对称性并扭曲所有含色氨酸（`W`）的肽段特征（含 `MNWRPILTI` 等）。且 `save_deepffn_scores.py` 用错误的 `+2` 编码去评 `Deep_FFN.keras`（该模型用正确的 `-2` 训练），造成训练/推理特征失配。
- **改法**：统一抽离单一权威 BLOSUM62 模块（`W–H = -2`），所有脚本与 `pmhcbenchmark` 统一导入，重导出 `pmhc_models.npz` 并重跑受影响的推理/评估脚本。

### M-T4. 67,646 MS-eluted 数据集并非“单等位（mono-allelic）”、剥离了 PTM，且跨等位 Motif 定义存在 3 套不对称口径【R1-M8 / R2-M1,M2 / R3-M7】
- **位置**：§3.4 L147/L161、§3.6 L179、Table 5、Fig S4 L283；代码 `scripts/fetch_ms_eluted_ligands.py:26–50`、`scripts/analyze_ms_eluted.py:13–19`、`src/rerun_pan_adjudication.py:27–33`。
- **实证问题**：
  1. **误标“mono-allelic”并剥离 PTM**：`fetch_ms_eluted_ligands.py` 仅按 `mhc_restriction__name` + `mass spectrom` 检索，**无单等位细胞系过滤**（混入多等位去卷积与内源污染，A\*02:01 非经典桶含大量 `p2=P` / `p2=Y/F` 异源等位污染），且 L50 `pep.split(" +")[0]` 把 PTM 修饰肽当作未修饰 9-mer。
  2. **三套冲突且不对称的 Motif 口径**：Table 5 (`rerun_pan_adjudication.py` 用 `BROAD`)、Fig S4 (`analyze_ms_eluted.py` 用 `MOTIFS`)、§3.6 (`p2∈LMIV, p9∈VL`) 三者互不一致；同时 A\*01:01 遗漏主要 N 端锚点 `p2∈{T,S}`（导致 24/25“非经典”含 p2=T/S，含唯一语料外肽 `FTSDYYQLY`），A\*03:01 漏 `p2∈{T,S,A}`，B\*44:03 漏 `p9∈{I,M}`，而 A\*02:01 却纳入了 `p2=A/T` 与 `p9=I/M`——直接人为制造了 34% vs 85% 的跨等位反差。
  3. **统计报告偏差**：MS 配体 Wilson 95% CI 实测为 **±0.02%–±2.91%**（非文中 `±0.4–1.4%`）；阈值扫描隐瞒了 `B*07:02`（−18.8 pp）和 `A*01:01`（−14.2 pp）的较大跌幅，且脚本从未扫描 canonical 配体。
- **改法**：筛选真实单等位 MS 数据集并排除 PTM 条目（不剥离后缀），用统一客观标准定义 5 等位 primary canonical / sub-anchor / true anchor-violating，重算 Wilson CI 与全 5 等位阈值扫描；或明确说明多等位混合来源及污染下界。

### M-T5. 6,524 实验亲和力基准：AUC 张冠李戴（无 0.945）、MHCflurry 版本误标（2.3.0 误作 2.2.1）【R1-M7 / R3-M4】
- **位置**：§3.6 L181、Fig S3A L279、Data Availability L289；文件 `experimental_label_scores*.json`、`06_Logs/roc_6524_scores.csv`、`src/regen_roc_6524.py:4`。
- **实证问题**：
  - 单等位 `Deep_FFN.keras` 实测 AUC = **0.9402**（非 0.942）；每等位 `deep_ffn_HLA-A_0201.keras` 实测 AUC = **0.9421**（非 0.945，**全仓库无任何文件为 0.945**），且 Fig S3A 画的是 per-allele 模型却在正文挂在单等位 Deep FFN 名下。
  - `06_Logs/roc_6524_scores.csv` 的 MHCflurry AUC `0.9524` 实为 **MHCflurry 2.3.0**（2023 权重，`regen_roc_6524.py:4` 明注），正文却归于 **MHCflurry 2.2.1**（2020 权重）。
  - 检索边界为 `≤500 / ≥5,000 nM` 且未限定直接结合 IC50 实验类型。
- **改法**：用修正后 BLOSUM62 编码器和实测 MHCflurry 2.2.1 重跑 6,524 肽段评分，对齐 §3.6、Fig S3A 与实际模型名称/AUC/CI/检索条件。

### M-T6. Table 2 与 Table S1 的 ResNet 架构/参数量严重错配（324,931 vs 53,059；87.6% vs 91.33%）【R1-M4 / R3-M5】
- **位置**：§2.3 L64、§3.1 L84、Table S1 L86–97、Table 2 L109；代码 `multiseed_benchmark.py:54–61`、`run_full_benchmark.py:115–129`、`02_Data/cleaned/model_comparison.csv:6`。
- **实证问题**：实际参与基准评测的 ResNet 是 **2 残差块、53,059 参数**网络（非 3 块 324,931 参数）；且 Table S1 的 ResNet F1（`0.964/0.882/0.903`，WB F1 全场最高）来自 91.33% 单次运行，与 Table 2 的 `87.6% ± 1.8%` 算术上互相矛盾。
- **改法**：修正 §2.3 和 Table 2 参数量与架构描述，并基于 Table 2 同一批 5-seed checkpoint 重算 Table S1（报告 5-seed mean ± SD）。

### M-T7. TCGA 免疫浸润分析存在 4 项统计与生物学硬伤【R1-M3 / R2-M6】
- **位置**：§2.4 L68、§3.6 L183、Fig S3B L279；数据 `02_Data/cleaned/tcga_immune_test_results.csv`。
- **实证问题**：
  1. `p_adj` 实际对 **46** 个检验做 BH 校正（含 2 个 `log2FC = NA` 但有有效 Wilcoxon p 值的 COADREAD CD8B 行，其中 p53 R248W `p = 0.0772` 为全表最小原始 p 值），而非正文所述的 44 个。
  2. COADREAD 表达矩阵已预先 log 转换（含负均值），脚本对其执行 `log2(mean_mut / mean_wt)` 属于**对 log 值再取比值的 log**，数学无效。
  3. `SKCM p53 R248W` 突变组仅 **`n_mut = 2`**（vs `n_wt = 470`），却产生了图注重点提及的 `max |log2FC| = 2.10`，且全文未披露各队列 `n_mut / n_wt`。
  4. 未按患者 **HLA-A\*02:01 基因型**分层，≥50% 非携带者稀释了等位特异性免疫信号。
- **改法**：统一表达尺度（如 `log2(TPM+1)` 差值），剔除 `n_mut < 5` 队列，对齐 BH 分母与 `n_mut/n_wt` 报告，并在正文中明确说明未做 HLA-A\*02:01 分层的局限（或补充 OptiType 分层）。

### M-T8. Table 7/Table 8 评分公式未披露且混用、`KRAS A146T` 误标（NB→NB）、p53 R248W 机制与文献归因错误【R1-M6 / R2-M6 / R3-M10】
- **位置**：§2.3 L64、§2.4 L68、§3.6 L179–208、Table 7–8、Discussion L235；数据 `iedb_benchmark_results_v2.csv`、`mutation_scan_results.csv`。
- **实证问题**：
  1. Table 8 混用两套口径：`AUC 0.970` 来自未在 Methods 定义的 `binding_score = P(SB) + 0.5·P(WB)`（该分值 `>0.5` 给出的特异度为 80.0%、F1 0.943），而特异度 75.0%/F1 0.932 来自 `argmax != 0`（或 `P(SB)+P(WB) > 0.5`，其 AUC 为 0.974 / 0.952）。
  2. `mutation_scan_results.csv` 共有 13 条非 UNCHANGED 窗口，Table 7 静默截断 `|Δ| ≥ 0.20` 仅列 8 条；其中 **KRAS A146T**（`0.230→0.005`）为 **`NB→NB`**，绝非“weakened an epitope”。
  3. `MNWRPILTI` 的 P3 R→W 位于 HLA-A\*02:01 **D-pocket 次级锚点**（非纯 TCR 朝向残基），且 Malekzadeh 2020 的患者反应受限于 HLA-A\*68:01 / HLA-DRB1 而非 A\*02:01；KRAS G12C 讨论 sotorasib 协同时未提及共价 Cys12 药物半抗原机制。
- **改法**：在 §2.3/§2.4 明确定义连续评分与二分类规则并统一 Table 8 全部指标至同一评分向量；披露 Table 7 筛选规则并移除/重标 `KRAS A146T (NB→NB)`；修正 p53 R248W 结构与文献归因、补充 KRAS G12C 共价修饰说明。

### M-T9. 核心 5,190 拆分非分层 + §3.1 CI 公式错误 + Table 4 ESM-2 650M 协议不可比/缺脚本 + BA vs EL 混用【R1-M5,M10,M11 / R2-M4 / R3-M6,M9】
- **位置**：§2.1–2.3、§2.6、§3.1、§3.3 Table 4、§3.4、§3.6。
- **实证问题**：
  - `real_peptides.csv` 90/10 拆分为简单随机非分层（测试集 158 NB / 181 WB / 180 SB = 69.6% binder），与 §2.1 “stratified”矛盾。
  - §3.1 95% CI 使用了未披露且错误的 `mean ± 1.96*sqrt(p(1-p)/519 + SD^2)`（应为 `SD^2/5` 与 t 分布/配对检验）。
  - `ESM-2 t33 (650M)` 缺失于 §2.2，且 `esm2_650m_benchmark_local.py` 用 PyTorch GPU 全批量无 BN/Dropout/早停 MLP，与 `cv_esm2_blosum.py`（TF2 mini-batch + BN + Dropout + 早停）不可比；t12 与 t6-mean-pool 脚本在仓库中完全缺失；Table 4 混用单次划分与 5-fold CV 且 `ddof=0/1` 混用。
  - BA vs EL 混淆：§3.4 隐藏 NetMHCpan-4.1 `BA_Rank = 23.3%` 而仅报 `EL_Rank = 34.5%`；§3.6 McNemar `p=0.0625` 仅对应 `BA_Rank`（`EL_Rank` 为 `p=0.250`）；web vs standalone `ρ=1.0 / 55.1%` 未指明是 `BA_Rank`。
- **改法**：如实修正 §2.1 拆分描述与 §3.1 配对统计检验；补齐 §2.2 ESM-2 t33 并在同一 5-fold CV 协议下重跑全部 6 行编码对比（或如实降级并归档脚本）；全稿显式区分并成对报告 NetMHCpan `BA_Rank` 与 `EL_Rank`。

---

## Tier 2：正文论证、GPB 期刊规范与可复现性交付件问题（5 项）

### M-T10. Cover Letter 虚假拔高 `peptide_audit.py` + 补充压缩包/GitHub/Zenodo 严重脱节【R2-M5 / R3-M8 / R4-M2,M11】
- **位置**：`cover_letter_gpb.md` L21、`presubmission_inquiry.md` L16、`manuscript_bioinformatics_v2.md` L289、`peptide_audit.py`、`gpb_submission/supplementary_data.zip`、`README.md`、`peptide-mhc-benchmark-clean/`。
- **问题**：Cover Letter 将 `peptide_audit.py` 包装为“任何团队可运行的基准体检工具”，实际仅为调用本地私有 `~/.claude/skills/paper-audit/audit_consistency.py` 的 14 行脚本（外机必崩）；`supplementary_data.zip` 缺其 README 承诺的 `models/` 和 `figures/` 且混入过期 `multiseed_results.json`；`peptide-mhc-benchmark-clean/` 缺 L289 点名的 12 个文件；Zenodo 快照停留在 10-26（违背 Box 1 自身主张）；`README.md` 错写训练数据来源（称用 IEDB 正例+蛋白背景负例）及旧图号/旧词数。
- **改法**：重写 Cover Letter 去除失实宣传（或实现真正独立的 Box 1 命令行审计工具），重建 `supplementary_data.zip`、重写 `README.md`、同步 GitHub 并在定稿后发布新版 Zenodo DOI。

### M-T11. Figure S2A（“Type B binders”）仅在 Discussion 孤立首现 + Discussion 3 个“伪影”中有 2 个正文从未呈现【R1-M9 / R2-M7 / R4-M3,M4】
- **位置**：Discussion L219、L231；Conclusion L243；Fig S2A L275。
- **问题**：`Type B binders`（且与免疫学 Unanue 的 Type A/B 构象异构体撞名）与 Fig S2A 从未在 Methods/Results 出现，且 MUNIS 校准分母为 n=3,112 而非其他模型的 11,225；Discussion L219 的“degenerate null”与“stale-checkpoint artifact”均为作者内部早期排障记录，正文 Methods/Results 毫无实验数据支撑。
- **改法**：重命名并把 Fig S2A 完整移入 Methods/Results（统一四模型校准分母）或删除；删去未在正文实证的“degenerate null / stale checkpoint”伪影叙事，严格围绕正文实际完成的对照展开。

### M-T12. GPB 期刊格式与结构不合规（残留 PLOS 痕迹、表图编号乱序、Table S1 嵌在正文）【R4-M1,M7,M8,M9】
- **位置**：`manuscript_bioinformatics_v2.md` 全文、`gpb_submission/manuscript_gpb.docx`。
- **问题**：
  - 保留 PLOS 专属的 `## Author summary`（L25–27）；
  - 章节顺序仍为 `Methods → Results`（GPB Research Article 规范：`Introduction → Results → Discussion → Materials and Methods → Declarations + Acknowledgments → References → Figure legends → Tables`），且 9 张表全部内嵌正文未移至文末；
  - `Table S1` 内嵌在 §3.1 且排在 `Table 2` 之前；`Table 8` 先于 `Table 7` 引用；`Fig 1C` 先于 `1B`、`S1B` 先于 `S1A`、`S4` 先于 `S2/S3`、`Fig 6` 先于 `5B`；`Table 1` 遗漏 6–7 个核心数据集；
  - 残留修回口吻（`"constitutes the complete study"`、`"previously mis-attributed to B*08:01"`、`"corrected 42-epitope set"`）。
- **改法**：删除 Author summary，按 GPB 顺序重排并把所有主表移至文末，将 Table S1 移入补充材料，修正全部表图顺序与面板引用（`Fig 6A/6B` 等），补全 Table 1，清除全部修回痕迹。

### M-T13. Methods 孤立死方法与虚假方法名 + 创新定位/过强断言校准【R1-M12 / R2-M5 / R3-M10 / R4-M5,M6,M10】
- **位置**：§2.4 L66、§2.5 L72、§3.7 L213；Abstract / Discussion / Conclusion / Cover Letter。
- **问题**：§2.4 标题含 `"and structure"` 却无结构分析；§2.5 写 Ward 聚类与 1,000 次置换检验却无结果；`"integrated gradients"` 实为单点 `input × gradient`（n=200）；§3.1–3.3 未明确定位为 **student–teacher 蒸馏审计**（易与 Wang 2026 GPB 真实实验结论冲突）；Abstract/Conclusion 将 A\*02:01 专属 cutpoint offset 泛化、过强措辞（`"proving"`、`"vanishes"`、`"rules out noise overfitting"`、`"first"`、同段矛盾评价 20 homopolymers）。
- **改法**：删除死方法/改名为 `input × gradient`；明确蒸馏审计定位并正面衔接 Wang 2026 GPB；全稿校准断言强度、限定 A\*02:01 作用域、统一置信区间口径（Wilson / Clopper–Pearson）。

### M-T14. 细节合规（汇总 15 项 Minor）
- Title page 单位编号顺位（`1` 与 `2` 倒置）、ORCID 顺序与作者表不一致、邮编地址格式不统一；
- Abstract 出现未定义缩写 `MHC`/`HLA`（GPB 要求摘要无缩写）及裸 URL；正文首次缩写未展开；Table 3 `DFFN` vs `Deep FFN`；
- 英美拼写混用（`generalisation`/`generalization`、`labelled`/`labeler`、`tumours`/`color` 等）统一为美式英语；
- 缺少 `Acknowledgments`、CRediT 缺 `Software`/`Data curation`/`Visualization`、OUP AI 声明缺模型版本与核验说明；
- 参考文献格式不统一（作者截断规则混用、13 条缺卷期页码、核实 Lundegaard 2010 vs 2011、标注 3 篇预印本状态）；
- 数值与符号细节：`36/42` Wilson CI `72.2%`（非 `72.1%`）、`55/180 = 31%`（非 `30%`）、自然先验精确值 `95.6%` 及公式、阈值统一 `≥`、Table 8 脚注改 `†` 删 `WSL2`、Box 1 改结构化表格、Fig 1D Alt text `five → six`、补充 `TLGIVCPIC`/`SLLMWITQC` 半胱氨酸 MS 偏倚与 MART-1 `ELAGIGILTV` 异源模拟物说明、更新 `SUBMISSION_STEPS.md`。
