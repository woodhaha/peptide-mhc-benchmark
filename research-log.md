# Research Log — Multi-Allele Peptide-MHC Extension

*Decision timeline. Updated 2026-08-02.*

## 2026-08-02 — Session arc

### Phase 1: Resume + environment fix
- **Decision:** Resumed multi-allele extension (only unfinished of 4 prior tracks).
- **Fix:** Restored r-tensorflow venv base Python 3.10.20 (deleted by uv cleanup)
  via `uv python install` + pyvenv.cfg repoint. TF 2.17/keras 3.12 verified.
- mhcflurry labeling runs in base anaconda (venv torch broken); training in venv.

### Phase 2: Benchmark curation (the pivotal correction)
- **Discovery:** Prior run-001 "failed" alleles were curation-degenerate:
  - A*03:01 benchmark contaminated with 4 A*02:01 epitopes.
  - B*44:03 collapsed to 5 near-duplicate EE*IVVLF 9-mers (F1 capped).
- **Decision:** Curated evidence-ranked IEDB epitopes via API (25/allele), fixed
  seed-42 splits, 50/50 mixed biased+random training.
- **Result:** All 5 alleles passed (sens 100%, spec 97-99%, F1 0.94-0.98).

### Phase 3: Three-judge review + falsification
- **Decision:** Submitted claims to 3 adversarial reviewers (methodology /
  statistics / immunoinformatics).
- **Findings:** canonical F1 ~motif-tautology (anchor-checker = 1.0); pan collapse
  = data-size artifact; non-canonical partition partly motif-dict artifact.
- **Falsification experiments confirmed all 3.** Pan on full data recovered
  A*03:01 0.48->1.0. The naive "per-allele > pan" story was dead.

### Phase 4: Rebalancing → defensible positive
- **Decision:** Upsample B*07:02 (4x) in pan training.
- **Result:** Non-canonical 0.84-0.96 across all 5 alleles (5-seed SD <=0.05).
  Single rebalanced pan generalizes — one model replaces five.

### Phase 5: Literature reframe
- **Discovery:** Pan-specific is field consensus (NetMHCpan paradigm). Our
  pan-vs-per-allele result = replication, not novel.
- **Pivot:** Asked what the multi-allele work says about the manuscript's
  non-canonical claim → Type A/B distinction.

### Phase 6: Large-sample Type A/B revision
- **Decision:** Test Type A/B at scale (n=14,488, dual-predictor).
- **Result:** canonical ~0.98; Type B ~0.61-0.67 (moderate, not catastrophic);
  Type A 0.48 (NOT easy — n=25 was cherry-pick). "Systematically missed" reframed
  to "moderate penalty + extreme tail resistant."

### Phase 7: Structural validation (MUNIS)
- **Decision:** Installed MUNIS (jwohlwend/munis) on AutoDL RTX 6000D; scored
  full Type B population (n=3,112 + 3,112 canonical).
- **Result:** MUNIS Type B 0.647 = same plateau as sequence. Structure does NOT
  rescue non-canonical binders. Three-tier pipeline claim NOT supported.
- **Broad-motif retrain:** does NOT recover Type A (B*07:02 Type B hurt).
  Type A low sens is inherent, not a training gap.

### Phase 8: Consolidation (current)
- **Decision:** Wrote FINDINGS_SYNTHESIS.md (paper backbone) +
  manuscript_correction_checklist.md (6 items).
- **Status:** Research converged; findings complete and validated. Next: apply
  corrections to main manuscript OR write companion benchmarking note.

### Phase 9: Improvement round (5 directions)
- Type A evidence: mass-spec confirmed, 3-6% cross-allele => REAL coverage gap, not noise.
- Temporal holdout: post-2022 (unseen by MHCflurry) sensitivity preserved/improved =>
  BREAKS label-circularity concern. Strong positive.
- P2 virtual mutagenesis: P2CA->Glu63 = 3.83A; K/R/H all reach => salt-bridge is a
  general principle (charged P2), supports manuscript's "other charged P2" extension.
- NetMHCpan: BLOCKED by DTU license (no server install, IEDB API unreachable).
  MHCflurry + MUNIS suffice as independent predictors.
- Pan16: labeled 11 new alleles + 5 existing, rebalanced pan => pooled non-canonical
  0.819 (15-allele panel), 12/15 at 0.76-1.0. Weak tail = thin-training B*27:05/B*51:01.
  Scales "one model replaces the panel" to 15 alleles.

### Phase 10: CONCLUSION (current)
- 10 validated findings (F1-F10) in FINDINGS_SYNTHESIS.md. Research complete.
- Next is authoring: apply manuscript_correction_checklist.md to the main manuscript
  OR write a companion benchmarking note. Not more experiments.

### Phase 11: COMPANION NOTE (authoring, 2026-08-02)
- ml-paper-writing installed (from zechenzhangAGI/AI-research-SKILLs, v1.2.0).
- Full first draft written: 04_Manuscript/companion_multi_allele/companion_note_draft.md (~2,000 words, IMRaD, target Bioinformatics).
- All 15 numeric claims verified against source data (type_ab_dataset.json, summarize_type_ab.py re-run, munis csv recompute, multiseed_results.json, p2_virtual_scan.json).
- Figure 1 (4-panel findings panel) generated via plot_findings_panel.py, copied to companion dir.
- Citation discipline: reused verified refs from manuscript.md (54 refs); no hallucinated citations.
- Framing: positive (rebalanced pan = per-allele parity, 15-allele panel) + negative (Type B plateau ~0.65 cross-predictor) + structural contrast (P2-K/R/H hard tail).

### Phase 11b: COMPANION NOTE REVISIONS + FIG VECTORIZATION (2026-08-02)
- Draft review found 5 defects, all fixed (commit ccb9133):
  - [10] Robinson/IMGT-HLA verified via CrossRef (real, NAR 2015;43:D423-D431)
  - Metadata corrected (~2,000 words, 1 table, 2 figures)
  - [companion submission] self-refs -> formal [15]
  - "pre-registered" -> honest "fixed thresholds" (post-hoc 5th-pct canonical)
  - New Figure 2 (rebalanced pan 5-seed mean+/-SD); per-allele bars excluded
    (n=25 benchmark != large non-canonical set = apples-to-oranges)
- Figures 1-2 now have vector PDFs (commit 4d35a78).
- All matplotlib figures vectorized (commit ab8f141): md pic/ 15 + to_human/ 2.
  Excluded: docking/p53 PyMOL renders (2, raster by nature), analysis_100ns.png
  (no source script).
- Fixed falsified claim in plot_multi_allele_results.py (commit 17e8914):
  suptitle "per-allele > pan" + A*03:01 0.48 -> corrected to 5-seed means
  (0.984/0.920/0.976/0.920/1.000) and "parity" framing. Historical falsification
  records (falsify_pan_equalfull.py, to_human/progress_*) intentionally kept.

### Phase 11c: MERGE DECISION — companion note folded into main manuscript (2026-08-02)
- User decision: "不要创建姐妹篇，合并在一起" — do NOT split into a separate paper; merge the multi-allele extension into the main manuscript.
- Main manuscript already referenced the multi-allele findings in Discussion/Conclusions (4.3 MUNIS plateau, 4.6 Sixth, 4.7 pan16) but Results lacked the supporting evidence — a structural gap.
- Merge performed on 04_Manuscript/manuscript.md:
  - Methods: +2.8 Multi-Allele Data Curation, 2.9 Pan Model & Comparators, 2.10 Temporal Holdout
  - Results: +3.11 pan parity (5-seed), 3.12 canonical ~0.98, 3.13 Type B plateau (Table 7), 3.14 Type A inherent, 3.15 temporal, 3.16 pan16
  - +Table 7 (predictor plateau), +Figure 9 (rebalanced pan 5-seed) legend + image
  - Abstract conclusions + multi-allele sentence; Data/Code + pan models & type_ab dataset
  - Metadata: ~8,500 -> ~11,000 words, 6 -> 7 tables, 8 -> 9 figures
- Standalone companion note archived to 06_Logs/archived/companion_note_draft_superseded.md (content now in main manuscript).
- Verified: Tables 1-7 and Figures 1-9 + S1-S6 numbered continuously.

### Phase 11d: SYNC submitted version to merged manuscript (2026-08-02)
- User decision: one manuscript, not two. manuscript.md = single source of truth.
- manuscript_bioinformatics.md is the Bioinformatics-formatted rendering (Harvard refs),
  regenerated from manuscript.md via reformat_bioinformatics.py.
- Ran the converter: manuscript_bioinformatics.md now includes the merged multi-allele
  extension (Methods 2.8-2.10, Results 3.11-3.16, Table 7, Figure 9), Harvard citations
  intact, 10,507 words.
- NOTE: this regenerated version is NOT what the journal currently has (submitted June 30
  without multi-allele). It represents the revision-ready version if the manuscript is
  accepted with revisions. The originally-submitted content is preserved in git history.

### Phase 11e: FIGURE STYLE UNIFICATION (2026-08-02)
- Unified python-generated figure colors from Tailwind palette to Nature palette
  matching R figures (commit fa74606): blue #377EB8, red #E41A1C, orange #FF7F00,
  green #4DAF4A, gray #999999. Applied to plot_pan_vs_perallele (Figure 9),
  plot_findings_panel, plot_multi_allele_results, plot_type_ab. Verified Figure 9
  bar RGB~(48,112,176) ~ #377EB8.
- Unified fonts to Arial (commit 261f1d6): R figures use family='sans' = Arial on
  Windows; python figures had DejaVu Sans. Added plt.rcParams["font.family"]="Arial".
  Verified PDFs embed Arial, no DejaVu.
- All manuscript figures now consistent: Nature palette + Arial font.

### Phase 11f: CONSISTENCY AUDIT (2026-08-02)
- Verified merged manuscript.md internal consistency after all edits:
  - All 14 cited figures exist (Figure1-9 + S1-S5), paths resolve from manuscript location.
  - Tables 1-7 numbered continuously.
  - All 54 references present; max in-text citation 53 (ref 54 = Editorial Board bioRxiv,
    cited-only-in-reference, acceptable but flagged).
- Journal recommendation context: manuscript is with BiB (under review, NOT rejected).
  Backup options if needed: Bioinformatics (formatted version ready), NAR (needs repackaging).
- Manuscript is revision-ready and internally consistent.

### Phase 11g: CORRECTION — manuscript was NEVER submitted (2026-08-02)
- FACT CHECK: journal_requirements.md says "Submission date: [Pending]". No submission
  receipt or system confirmation exists. Earlier records claiming "submitted June 30",
  "under review at BiB", "submitted to Bioinformatics" were ERRONEOUS assumptions
  (conflating submission-ready with submitted). The "submission risk assessment" was
  based on this false premise.
- Actual state: merged manuscript.md is revision-ready (multi-allele extension included),
  NOT submitted to any journal. manuscript_bioinformatics.md is the Bioinformatics-
  formatted rendering (Harvard refs) ready for submission.
- Recommended targets: Briefings in Bioinformatics (IF~9.5, T3) or Bioinformatics
  (Oxford, IF~6, formatted version ready).

### Phase 12: JOURNAL SELECTION DECISION (2026-08-02)
- Verified from official OUP instructions: Briefings in Bioinformatics is a REVIEW journal
  ("does not publish articles that are pure original research"). Our merged manuscript is
  original methods research -> BiB is NOT a fit (would desk-reject).
- Selected target: Bioinformatics (Oxford), Original Paper type.
  - Limits: ~5,000 words excluding figures (7 pages), abstract <=150 words (structured:
    Motivation/Results/Availability/Contact/Supplementary), OUP author-year refs (not
    Vancouver), ML papers need training-set subsection + independent test set.
  - Figures: Arial/Helvetica >=7pt, 350dpi color / 1200dpi line, RGB, column widths 86/178mm.
    Our figures already Arial + vector PDF (close; verify dpi).
  - Format-free first submission allowed (but word/page limits still apply).
- KEY GAP: current manuscript.md is 11,314 words vs ~5,000 limit. Need ~6,000-word cut
  (over half). Multi-allele extension may need to be condensed to core findings only.
- LaTeX: OUP general template (Overleaf official), \documentclass[numsec,webpdf,modern,large],
  \bibliographystyle{author-date}.
- Journal facts: IF ~5.4-5.5 (2024), JCR Q1, 中科院 生物 3区 (may be 2区 in 2026.3), non-warning,
  traditional subscription (not OA, likely no APC).
- Next: decide compression strategy OR reconsider target (longer-limit journal).

### Phase 12b: COMPRESSION ANALYSIS (2026-08-02)
- Word distribution (manuscript.md, 11,260 total):
  Abstract 377 | Key Points 264 | Intro 724 | Methods 1,474 | Results 3,060 |
  Discussion 2,824 | Data/Code 203 | Declarations 199 | Biographies 152 |
  References 1,228 | Figure Legends 630
- To hit ~5,000 words for Bioinformatics Original Paper: must cut ~6,300 words.
  - Non-negotiable to keep: ML training-set subsection, independent test set.
  - Biggest levers: Results 3,060 (trim per-finding detail), Discussion 2,824
    (cut to essential), References 1,228 (limit count), Figure Legends 630.
  - Realistic floor: Intro ~500, Methods ~1,000, Results ~1,800, Discussion ~1,300,
    refs ~800 = ~5,400 + abstract 150 = close to limit.
- ALTERNATIVE: 11k-word content may fit better in a journal with higher word limit
  (NAR ~free format, Briefings in Functional Genomics). Compression to 5k risks
  losing the multi-allele extension depth that justified the merge.

### Phase 13: BIOINFORMATICS SUBMISSION PREP COMPLETE (2026-08-03)
- Corrected false premise: manuscript was NEVER submitted (journal_requirements shows [Pending]).
- BiB confirmed review-only (no original research) -> target Bioinformatics (Oxford).
- Bioinformatics submission package complete in 06_Bioinformatics_Submission/:
  - manuscript_bioinformatics_v2.md (4,409 words, within 5k limit)
  - latex_template/ (OUP bioinfo.cls, 5-page PDF with 9 figures embedded, verified compile)
  - cover_letter.md (AI disclosure, suggested reviewers)
  - manuscript_data_package.tar.gz (12.5 MB: data/models/code/figures/README)
  - journal_requirements.md (verified OUP specs)
  - companion_paper_plan.md (sister-paper evaluation)
- Companion manuscript (PLOS Comput Biol target) complete:
  - companion_manuscript.md (2,400 words, Vancouver refs [1]-[12])
  - companion_manuscript.docx (pandoc)
  - companion_cover_letter.md
  - companion_figures/ (Fig1-4, Nature palette + Arial, PNG+PDF)
  - PLOS has NO word limit, accepts DOCX, requires Vancouver refs
- NEXT (pending): sister-paper data package; human review of both manuscripts before submission.
- 145 commits ahead origin; git clean.

### Phase 13b: COMPANION DATA PACKAGE COMPLETE (2026-08-03)
- companion_data_package.tar.gz (10.6 MB) + dir created in 06_Bioinformatics_Submission/:
  5 data files, 6 Keras models (pan 5 seeds + pan16), 5 analysis scripts,
  4 figure PDFs, README. Commit ea5b284.
- BOTH submission packages now fully complete (manuscript + cover letter +
  figures + data package):
  - Bioinformatics: 4,409w + LaTeX 5pp PDF (9 figs) + cover letter + 12.5MB package
  - PLOS Comput Biol (companion): 2,400w Vancouver + DOCX + cover letter + Fig1-4 + 10.6MB package
- REMAINING: human review of both manuscripts before submission. Nothing else pending.
- 147 commits ahead origin, git clean.

### Phase 14: PAPER-DEEPRESEARCH 三线强化 (2026-12-11)
- 数据线：补做 Limitations 自认缺口——125 冻结非经典表位 labeler-overlap 检查
  (scripts/noncanonical_overlap_check.py)：120/125 (96%) 在 MHCflurry 训练语料；
  语料外 5 肽恢复 4/5 (A*02:01 3/4, A*01:01 1/1; CP95%CI 28.4-99.5%)。
  总敏感度复现与 Table 5 完全一致。写入 Abstract/§3.4/Limitations/Data availability。
- 文献线：NetMHCpan-4.2 已发布 (Nilsson2025 Front Immunol, Crossref 核实) →
  4 处 SOTA 措辞降级为 independent reference + Limitations 明写 4.2 未评估，新增引用。
  MHCflurry 2.2.1 训练 cutoff 从 downloads.yml 实证 = 2020-06 权重 (2.0-era)，
  时间 holdout 由假设升级为 verified；§3.4 补 2.3.0 (2023 快照) 重训机制背书。
- 论证线：Wang2026 GPB 全文+补充表 (Wayback 预印本) + Tadros2025 核查 →
  「rarely audit」收窄为「控制重叠但未量化扭曲」；非经典量化与时间 holdout 两声称
  判 DEFENSIBLE。新增 Tadros2025/Carri2023/Zhang2026 三条 (均字段级核实)。
- 引用纠错：[10] openRxiv→bioRxiv (+DOI 10.64898/2026.03.30.710191)；
  [17] free-knob 收窄为 rare-event benchmarks 域。引用 40→44，无孤儿/phantom。
- 交付件全重建：numbered md / PLOS+GPB docx/pdf (pandoc+xelatex, margin=1in, 20pp) /
  cover letter (日期 12-11, 补 4/5 证据+Wang 定位) / 数据包 16MB (含 overlap 分析)。
  审计 tripwire 新增 120 of the 125 / 4/5 recovery / was-not-performed / openRxiv。
  AUDIT PASSED。摘要 215 词。主文本 ~6,200 词。
- REMAINING: human review; NetMHCpan-4.2 实测比较为可选后续。

### Phase 14b: NetMHCpan-4.2 实测比较 (2026-12-11)
- 经 alimail skill 取 DTU 邮件链接，下载 4.2f Linux (114MB)；WSL 缺 tcsh → bash wrapper；
  Ubuntu 24.04 /tmp=tmpfs 会随 WSL 重启清空 → 全部用 ~/netmhcpan 持久目录。
- 同协议跑 10 组×2 版本（519/42/6524/nc125×5/MS非经典 A0201 13700+A0101 3108）。
- 锚点复现：42 表位 EL 38/42、BA 36/42；6524 AUC EL 0.937/BA 0.960 精确命中。
- 关键发现：
  ① MS 非经典 A*02:01 识别 4.1=34.5% → 4.2=33.9%（EL<2%）——frontier 未闭合，
     且 4.1 的 34.5% ≈ Deep FFN 34.1% → 非经典缺口是领域-wide，非我方 labeler 特有。
  ② A*01:01 55.0→58.4%（小幅改善）；nc125 curated 双双近天花板（EL 124 vs 123/125）。
  ③ cutpoint offset 在 4.2 仍在（对齐阈值 ~12–14% vs MHCflurry 2%；对齐后 94.8–97.5%）。
  ④ web vs standalone 4.1 秩 ρ=1.0 但三分类一致率 62.2% vs 55.1% —— 校准来源本身
     移动硬标签一致率 7 个点，cutpoint 论点的新例证（稿件 62.24% 为 web 校准，已注明）。
- 落地：§3.4 独立预测器 frontier 句 / Discussion offset 持续性+ρ=1.0 例证 /
  Limitations 改已测结论 / Methods 协议 / Table 1 / plateau 句更新 / cover letter /
  Data availability + 数据包（runner+analyzer+JSON）。tripwire +2。AUDIT PASSED。

### Phase 14c: PAPER-AUDIT 全稿审计 (2026-12-11)
- Step 0 机械全绿；Step 0b 44 条引用字段级核实（verify_refs_md.py + SHA-256 缓存）：
  抓出 1 处真错——[8] MUNIS 第三作者 Barzilay→Shalon N（Barzilay 实为第 9 作者）；
  其余 4 条非 OK 为解析器局限（arXiv 连字符/小品词、NeurIPS/PMLR 无 Crossref），
  均对原始来源人工核实并写回缓存。Falk1991 系 Crossref 元数据自身拼错（Stevanovié）。
- Fresh agent 复核抓出 3 处图-注不符（stale-word grep 盲区）：
  Fig1 无误差棒+91.9 旧值+Jessen 错名 → 按 Table 2/S1/4 重写 merge_figures.R
  （5-seed±SD 误差棒、Nielsen、F1 0.962/0.873/0.900、BLOSUM62 92.1 CV、650M 92.4 CV、
  t6 93.3(82.2 CV)）；Fig2C 补 B*44:03 hatch+n=5；Fig6B 过滤 |Δ|≥0.2 = Table 7 的 8 事件。
- 画布闸门盲区：标签尾部字形部分裁剪（100.0%†→100、CV)→CV）闸门不报——
  word-level 断言完整标签，xlim headroom 108→118 / 122→178 修复。图件闸门 0 FAIL。
- 补充材料 PDF 缺 S4+旧标题 → build_supplementary_figures.py assert 改动态，重建 4 图；
  supplementary_data.zip 重建 35 项（含 MS/overlap/4.2 全部新数据）。
- 咨询项：词数 header ~6,200；cover letter 4.2 offset 措辞精确化（~12–14%）；
  旧 OUP cover_letter.md 加 ARCHIVED 横幅；SUBMISSION_STEPS 标题+10 EPS 更新；
  presubmission_inquiry 加标题更新注。PLOS letter 的 95.8% 为纠错叙事，合法保留。
- EPS 重转（Fig1/2/6）；数据包图同步+tar 重打；全部交付件重建；tripwire +2
  （Shalon N 必含 / Nathan A, Barzilay R 禁含）；AUDIT PASSED。
- 经验沉淀 paper-audit SKILL.md Step 0c +6 条。第二轮 fresh 复核进行中。

#### Phase 14c 续：第二轮 fresh 复核 → 回修 (2026-12-11)
- 第二轮抓出 2 残留：①Fig1A「100.0%†」的 † 字形被裁（word-level 检查串漏了 †，
  教训：断言串必须与 authored 标签逐字符一致含特殊符号）→ pA xlim 118→130 修复；
  ②正文 MHCflurry AUC 0.950 vs 数据/图 0.952 → 自行复算 roc_6524_scores.csv
  (-log affinity) = 0.9524 确认权威值，正文+Fig S3 图注统一 0.952，tripwire +2。
- 全链路重建（numbered/docx/pdf/GPB/EPS Fig1/数据包图/tar），AUDIT PASSED + 图闸门 0 FAIL。
- 第三轮 fresh 复核进行中。
- 第三轮 fresh 复核：**ALL GREEN**（glyph 级 † 验证、矢量棒高±0.001、AUC 复算 0.9524、
  44 引用首现序、tar==data_package 64 文件、陈旧扫描全清）。审计闭环。
- 遗留人工目检项：graphical_abstract.tiff（11-25 生成，OCR 不可靠，需确认图内无旧标题）。

### Phase 14d: GPB 投稿前最终收尾 (2026-12-13)
- Graphical Abstract 目检抓出旧标题（"A Five-Allele Benchmark-Hygiene Audit"）且 DPI 为 300 →
  已无损替换顶部纯白标题条为统一标题（Arial Bold，与模型盒左右对齐），以 350 dpi LZW TIFF 保存并目检确认。
- 字数压回 GPB 红线：摘要 215→175 词（≤200，移除未定义缩写 FFN），正文（§1–5）6,447→3,857 词
  （含表 4,591 词，均严守 <6,000 词上限）；44 条引用全保无遗漏，全部 tripwire 通过。
- 顺带抓出 1 处图注残留：Figure 3C 图注/alt text 仍写 green/red（图件已于 11-29 改色盲安全蓝/橙）→ 同步改为 blue/orange。
- 同步内部文档：presubmission_inquiry.md 正文改统一标题；SUBMISSION_STEPS.md 更新字数/44 引用/6 作者中文名/Cover letter 路径；
  cover_letter_gpb.md 日期更新至 2026-12-13；peptide_audit.py 补 `.agents/sub-modules/global/paper-audit` 回退路径。
- 全套重建：manuscript_plos_numbered.md / manuscript_plos+gpb.{docx,pdf} / cover_letter_gpb.{docx,pdf}；
  全稿一致性审计 + GPB 10 图闸门均 PASS（0 FAIL）。


### Phase 15: GPB 投稿前四审稿人对抗式多轮会审与根因重构 (2026-12-14 — 2026-12-15)
- **Round 1（40 Major / 30 Minor）** → 全部根因级数据与代码重构：
  1. 修复全部 21 份 Python 源码（含 `03_Analysis/blosum_utils.py` `[M,A]=-2→-1` 及 20 处 `[W,H]=+2→-2`）为严格对称 NCBI BLOSUM62 并加对称断言；重跑 Table 2（5-seed: Deep FFN 92.5±1.0%, LSTM 91.0±0.8%, CNN 90.8±0.6%, FFN 89.8±1.1%, ResNet 53,059 params 87.6±1.3%, RF 78.7±0.8%）、Table 4 统一 5-fold CV（BLOSUM62 93.1±0.6% vs ESM-2 t12 91.0% / t33 90.5%）与 6,524 亲和力基准（Deep FFN single 0.942 / per-allele 0.945 / verified MHCflurry 2.2.1 0.950）。
  2. 修复 `src/train_allele_v2.py` HLA-B\*07:02 P3→P2 锚定位点 bug（训练集 606→16,098）并以严格分层后逆频加权重写 `src/train_pan_multiseed.py`（消除过采样泄漏；5-seed 测试精度 95.0±0.2% 持久化入 JSON）；将 `pmhcbenchmark` 改造成默认纯 NumPy 推理（`pmhcbenchmark/data/pmhc_models.npz`，零 Keras 依赖）。
  3. 下载 IEDB 官方全量归档（646.6 万行），离线构建三大洁净基准：① 25,601 条验证单等位无 PTM MS 配体（`Single allele present`）；② 零污染时间留出（精确最早年份 + post-2022 0/812 MHCflurry 2.2.0 重叠）；③ 统一对称五等位 motif 下的非经典基准（117/125 重叠），并在本地 WSL 完成 NetMHCpan-4.1b & 4.2f（EL/BA）及 MHCflurry 2.2.1/2.5.37 对照；定量剥离 A\*02:01 `p2=P`（26.9% NC）与 B\*07:02 C1R HLA-C\*04:01 `p2∈{F,Y}`（32.7% NC）内源共洗脱污染（解释 NetMHCpan-4.2f 噪音拒识提升 32.6%→11.3% 及 MHCflurry MS 联合训练/56–100% 重叠/4× 切点差异）。
  4. 统一 `P(SB)+P(WB)` 评分（Table 7 / Fig 3 AUC 0.974），统一 motif 重分层 Fig S2A（n=4,027 经典 / 2,197 非经典：0.268 / 0.384 / 0.530 / 0.585），剔除 `NB→NB` KRAS A146T（Table 8 为 7 事件），修正探索性 TCGA（38 有限检验、`n_mut≥5`、统一 log2 尺度、BH p=0.985、明确无 HLA-A\*02:01 分型局限）。
  5. 重写 `peptide_audit.py` 为零私有路径独立 CLI，补齐根目录 MIT `LICENSE`，按 GPB Research Article 规范重构文稿顺序（去 Author summary、文末 Tables 1–8、独立 `supplementary_tables.pdf/.docx`、44/44 AMA 引用含新核验 6 条 DOI 与折叠区间 `[31–33]`/`[38–41]`、Lundegaard 2010）。
- **Round 2–4 闭环复审**：
  - Round 2（R3: 3M/6m, R4: 2M/6m）→ 全修并重建全部图件/PDF/ZIP；
  - Round 3（R1: 1M/4m, R2: 2M/4m, R3: **0M/0m Accept**, R4: **0M/0m Accept**）→ 全修 Table S2、统一 motif Fig S2A、C1R HLA-C\*04:01 污染与时间 motif 漂移分析；
  - Round 4 最终确认：**R1/R2/R3/R4 全员 0 Major / 0 Minor — 4/4 Accept**。
- **交付验收**：10 幅 GPB EPS 图 `audit_gpb_figures.py --column 146.6` **0 FAIL / 0 warn**；`peptide_audit.py` **AUDIT PASSED**；全部 PDF 零缺字警告；摘要 186 词，正文 §1–4 共 5,764 词（含 Box 1 共 5,950 词 < 6,000）；`supplementary_data.zip` 50 文件 SHA-256 1:1 校验一致。

### Phase 16: 序列规律深化、主/附图表全面视觉重构与定稿标题统一 (2026-12-15)
- **序列基序规律与靶点归因（`scripts/analyze_sequence_motif_rules.py` + `scripts/fig_sequence_motif_rules.py`）**：
  - 提取 6,524 定量实验 HLA-A\*02:01 肽四象限（`TP=3,084`, `FN=354`, `TN=2,737`, `FP=349`）与 25,601 条单等位 MS 五等位序列规律，撰写 `04_Manuscript/reports/sequence_motif_rules_report.md` 及 `sequence_motif_rules_summary.json`。
  - 打磨 SeqLogo 清晰度（衬线粗体 `I` 消除无衬线实心蓝块、白色微描边防同色粘连、`Exp Neg` 独立 `0–0.85 bits` 放大纵轴 + Top-3 频率框、`n<15` 自动 `[freq]`），将其正式升格为主图 **Figure 5**，五等位 MS SeqLogo 图谱为 **Figure S4**。
- **主图与补充图全面视觉重构（最终 **6 主图 + 4 补充图 = 10 张全多面板 EPS + 10 张本地预览 PDF**）**：
  - **新 Figure 3**：彻底替换空洞平线点图，重构为 `A` 6,524 定量 ROC（`0.942/0.945/0.950`）+ `B` 5 方法头对头柱图（含 Wilson 95% CI，同步透明披露 single-allele `17/20 = 85.0%` 与 per-allele `18/20 = 90.0%` 真实阴性特异度及 Anchor rule `16/20 = 80.0%`）+ `C` 三队列横向打分分布图（直标 `TLGIVCPIC`、`FIFLLFLTL/GASPAVSSL/QLAAGGKHL` 与 `poly-L/M/V/I/F`）。
  - **新 Figure 4**：2×2 合并原 Fig 4（校准偏移）+ 原 Fig 5（4 预测器 `|Spearman ρ|` + t-SNE）并统一出版色系。
  - **补充图重组 S1–S4**：`S1` 独立上下行左边距左移对齐 `A/C`；`S2` 合并原 S2A + 原 S4 并以斜线参考柱区分固定 `0.95` 对齐基准与实测 MS 柱；`S3` 精简为 1×2（Rank–rank + TCGA）；`S4` 五等位 MS SeqLogo 图谱。`build_supplementary_figures.py` 改为 `pymupdf` 等比宽度锁定，消除 Pandoc 双维拉伸（精确 5 页）。
- **表格精简与标题统一（最终 **3 主表 + 8 横版补充表，0 Box**）**：
  - 移除 Discussion 中间占位 `Box 1` 并转正为文末标准表，8 列五等位表移入横版 `Table S4`（消除竖版表头碰撞），最终正文留 **Tables 1–3**（文末 2 页无跨页）、附表为横版 **Tables S1–S8**。
  - 全链路统一新定稿标题：*Benchmark Hygiene in Peptide–MHC-I Binding Prediction: Quantifying Label Circularity, Cutpoint Offsets, and the Non-Canonical Frontier*（Running head `Benchmark hygiene in peptide-MHC-I prediction` = 45 字符），同步更新 `manuscript_gpb.{docx,pdf}`、`cover_letter_gpb.{docx,pdf}`、`graphical_abstract.tiff`（350 dpi LZW）、`supplementary_figures.pdf`、`supplementary_tables.{docx,pdf}`、`supplementary_data.zip`（56 文件，454.6 KB）与 `README.md`。
- **终检全绿**：`MAIN_FIG_ORDER [1..6]` · `SUPP_FIG_ORDER [1..4]` · `MAIN_TBL_ORDER [1..3]` · `SUPP_TBL_ORDER [1..8]` · 正文 §1–4 **5,895 词** `< 6,000` · `44/44` AMA 文献 · `audit_gpb_figures.py` **10/10 0 FAIL / 0 warn** · `peptide_audit.py` **AUDIT PASSED**。
- **技能进化**：同步将 SeqLogo 衬线 `I`、固定校准柱斜线区分、反空洞横向分布带、非对称 `GridSpec` 与 Pandoc 纵横比锁沉淀至全局 `paper-figure-hub` 及 4 个子技能。
