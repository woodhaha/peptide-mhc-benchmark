#!/usr/bin/env python3
"""Recompute TCGA immune-gene expression comparisons on a consistent log2 scale.

Fixes three audit issues in the legacy R output:
  1. Excludes underpowered cohorts with n_mut < 5 (SKCM p53 R248W has n_mut = 2).
  2. Computes log2FC consistently on log2 scale:
       - Linear RSEM RNA-seq cohorts (LUAD, PAAD, ESCA): mean(log2(x+1))_mut - mean(log2(x+1))_wt.
       - Already-log2 microarray cohort (COADREAD): mean(x)_mut - mean(x)_wt (avoids invalid log2(mean_mut/mean_wt)).
  3. Applies Benjamini-Hochberg FDR across the exact set of tested gene-cohort pairs (all finite).
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parent.parent
IN_CSV = ROOT / "02_Data/cleaned/tcga_immune_infiltration.csv"
OUT_CSV = ROOT / "02_Data/cleaned/tcga_immune_test_results.csv"
MIN_MUT = 5


def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.empty(n, dtype=float)
    running = 1.0
    for i in range(n - 1, -1, -1):
        running = min(running, ranked[i] * n / (i + 1))
        adj[i] = running
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def main():
    df = pd.read_csv(IN_CSV)
    rows = []
    excluded = []
    for (mg, ct, gene), g in df.groupby(["mutation_group", "cancer_type", "gene"]):
        g = g.dropna(subset=["expression"])
        mut = g.loc[g["mutant"], "expression"].to_numpy(dtype=float)
        wt = g.loc[~g["mutant"], "expression"].to_numpy(dtype=float)
        if len(mut) < MIN_MUT or len(wt) < MIN_MUT:
            excluded.append((mg, ct, gene, len(mut), len(wt)))
            continue
        is_log_scale = (g["expression"].min() < 0) or ("COADREAD" in ct)
        if is_log_scale:
            scale = "microarray_log2"
            m_log, w_log = mut, wt
        else:
            scale = "rnaseq_log2_rsem1"
            m_log = np.log2(np.maximum(mut, 0.0) + 1.0)
            w_log = np.log2(np.maximum(wt, 0.0) + 1.0)
        log2fc = float(m_log.mean() - w_log.mean())
        _, pval = mannwhitneyu(mut, wt, alternative="two-sided")
        rows.append({
            "mutation_group": mg,
            "cancer_type": ct,
            "gene": gene,
            "scale": scale,
            "n_mut": int(len(mut)),
            "n_wt": int(len(wt)),
            "mean_log2_mut": round(float(m_log.mean()), 4),
            "mean_log2_wt": round(float(w_log.mean()), 4),
            "log2FC": round(log2fc, 4),
            "p_value": float(pval),
        })

    out = pd.DataFrame(rows)
    out["p_adj"] = bh_adjust(out["p_value"].to_numpy())
    out = out.sort_values(["p_adj", "p_value"]).reset_index(drop=True)
    out.to_csv(OUT_CSV, index=False)

    print(f"Tested comparisons (n_mut >= {MIN_MUT}): {len(out)} (all finite log2FC)")
    print(f"Excluded (<{MIN_MUT} mutants): {len(excluded)} rows (cohorts: {sorted({(e[0], e[1], e[3]) for e in excluded})})")
    print(f"Min raw p = {out['p_value'].min():.4f}, min BH p_adj = {out['p_adj'].min():.4f}, max BH p_adj = {out['p_adj'].max():.4f}")
    print(f"Max |log2FC| = {out['log2FC'].abs().max():.4f}; cells |log2FC|>0.6 = {int((out['log2FC'].abs() > 0.6).sum())}")
    print("\nCohorts included:")
    for (mg, ct, sc), sub in out.groupby(["mutation_group", "cancer_type", "scale"]):
        print(f"  {mg:10s} | {ct:22s} | {sc:18s} | genes={len(sub)} | n_mut={sub['n_mut'].iloc[0]} n_wt={sub['n_wt'].iloc[0]}")
    print(f"\nWrote {OUT_CSV}")


if __name__ == "__main__":
    main()
