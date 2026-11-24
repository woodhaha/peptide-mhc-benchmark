# Pan 塌方 vs parity 裁决 (2026-11-24)

## 问题
findings.md 记「pan 非经典 A*03:01 塌方 0.48」，plot_multi_allele_results.py 记「rebalanced pan 达 parity 0.976」。两数矛盾，重跑裁决。

## 根因
1. **非经典基准每次从 IEDB 活抓**（`fetch_noncannonical`），8-02 和 8-03 用了不同的表位集。
2. **两个不同的 pan 模型**：`deep_ffn_pan.keras`（Step B one-hot，不平衡训练）vs `deep_ffn_pan_full.keras` + `pan_seed{0,1,123,2024,42}`（rebalanced）。

## 方法（本次冻结 + 单一方法论）
- 冻结非经典基准：`02_Data/cleaned/noncannonical_frozen.json`（5 等位 × 25 表位，broad motif）
- 蛋白背景负集（AA 频率，100 条，seed 7）
- 脚本：`src/rerun_pan_adjudication.py`（smvt-md env，keras 3.14 + torch backend）
- 原始输出：`06_Logs/pan_adjudication_results.json`

## 结果（非经典 sens @0.95，n=25/等位）
| 等位 | per-allele | pan_StepB(旧) | pan_full | pan_seed(5) |
|---|---|---|---|---|
| A*02:01 | 0.96 | 0.64 | 1.0 | 0.96–1.0 |
| A*01:01 | 0.88 | 0.60 | 0.84 | 0.80–0.92 |
| A*03:01 | 1.0 | 0.56 | 1.0 | 1.0 |
| B*07:02 | 0.96 | 0.76 | 0.64 | 0.96–1.0 |
| B*44:03 | 0.96 | 1.0 | 1.0 | 1.0 |

## 裁决
- **「pan 塌方」是真，但只属于旧的 one-hot pan 模型**（`deep_ffn_pan.keras`，不平衡训练）——又一个 benchmark/training-composition 假象。
- **正确重平衡后 pan 追平 per-allele**（A*03:01 非经典 1.0 vs 1.0）。
- 叙事应为：**「pan 在正确重平衡后追平 per-allele」**，不是「per-allele 更优」。

## 遗留 caveat
pan_full 的 parity 是否部分循环（非经典表位若在其训练语料内）未查——写稿前需核对 pan 训练数据是否含冻结的非经典表位。
