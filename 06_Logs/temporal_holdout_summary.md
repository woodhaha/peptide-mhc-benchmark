# Temporal Holdout — 拒因③ (label circularity) 量化 (2026-11-24)

## 目的
编辑拒因③：验证与训练语料重叠。时间切分（pre-2021 = MHCflurry 训练年代 in-corpus；post-2022 = labeler 未见过）直接量化标签循环。

## 方法
- 冻结基准 `02_Data/cleaned/temporal_holdout_frozen.json`（每等位 pre2021/post2022 各 ≤200 条 9-mer 阳性表位）
- 脚本 `src/rerun_temporal_holdout.py`；原始输出 `06_Logs/temporal_holdout_results.json`

## 结果（Deep FFN per-allele，sens@0.95）
| 等位 | pre2021 (in-corpus) | post2022 (未见过) | Δ |
|---|---|---|---|
| A*02:01 | 0.915 | 0.81 | **−10.5pp** |
| A*01:01 | 0.755 | 0.875 | +12pp |
| A*03:01 | 0.905 | 0.905 | 0 |
| B*07:02 | 0.895 | 0.97 | +7.5pp |
| B*44:03 | 0.995 | 0.40 (n=5) | n 太小不可靠 |

## 结论
- **A*02:01（主稿等位）有 ~10 点膨胀**：主稿 97.6% 敏感度是 in-corpus 数字，真实 out-of-corpus ≈ 81%。编辑的批评部分成立，必须诚实降级。
- **但 81% 仍是强泛化**（远高于 chance），证明模型学的是真信号不是记忆。
- **多等位多数稳健**：A*03:01 无下降、B*07:02/A*01:01 反而更高。

## 写稿建议
把时间切分加进正文（之前被从投稿稿里删掉了），作为拒因③的正面回应：量化 in-corpus 膨胀 + 证明未见过表位上仍强泛化。这是 benchmark-hygiene 论文的 on-message 证据。
