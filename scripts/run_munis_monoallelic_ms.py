#!/usr/bin/env python3
"""Run 5-model MUNIS (no-flanks) ensemble on all 25,601 verified mono-allelic MS-eluted 9-mers."""
import csv, json, os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import torch

os.environ["TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD"] = "1"

ROOT = Path(__file__).resolve().parent.parent
MUNIS_DIR = ROOT / ".munis_dl"
sys.path.insert(0, str(MUNIS_DIR))

from munis.model import EnsembleMunisModel
from predict import PredictionDataset

ALLELES = [
    ("HLA-A*02:01", "HLA-A_0201"),
    ("HLA-A*01:01", "HLA-A_0101"),
    ("HLA-A*03:01", "HLA-A_0301"),
    ("HLA-B*07:02", "HLA-B_0702"),
    ("HLA-B*44:03", "HLA-B_4403"),
]


def is_canonical_unified(allele: str, pep: str) -> bool:
    p2, p3, p9 = pep[1], pep[2], pep[8]
    if allele == "HLA-A*02:01":
        return (p2 in "LMIVAT") and (p9 in "LVIM")
    if allele == "HLA-A*01:01":
        return ((p2 in "TS") or (p3 in "DE")) and (p9 in "YF")
    if allele == "HLA-A*03:01":
        return (p2 in "LVIMTAS") and (p9 in "KRYH")
    if allele == "HLA-B*07:02":
        return (p2 == "P") and (p9 in "LIMFV")
    if allele == "HLA-B*44:03":
        return (p2 in "ED") and (p9 in "FWYLIMV")
    raise ValueError(allele)


def wilson_pct(k: int, n: int, z: float = 1.96):
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, c - h) * 100.0, 2), round(min(1.0, c + h) * 100.0, 2)


def main():
    t0 = time.time()
    torch.hub.set_dir(str(MUNIS_DIR / "cache"))
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"MUNIS inference on {device} (CUDA={torch.cuda.is_available()})", flush=True)

    rows = []
    for allele, safe in ALLELES:
        p = ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe}.csv"
        with p.open(encoding="utf-8") as f:
            for r in csv.DictReader(f):
                rows.append({"pep": r["peptide"].strip(), "mhc": allele, "left": "GGGGG", "right": "GGGGG"})
    df = pd.DataFrame(rows)
    print(f"Loaded {len(df):,} mono-allelic MS 9-mers across {len(ALLELES)} alleles", flush=True)

    ckpts = [str(MUNIS_DIR / f"models/no-flanks/model{i}.ckpt") for i in range(1, 6)]
    model = EnsembleMunisModel(ckpts)
    model.eval()
    model.to(device)

    dataset = PredictionDataset(df, batch_size=256, num_workers=0, pin_memory=(device == "cuda"))
    loader = dataset.test_dataloader()

    scores = []
    with torch.no_grad(), torch.amp.autocast("cuda", enabled=(device == "cuda")):
        for i, batch in enumerate(loader):
            seq = batch["seq"].to(device, non_blocking=True)
            prot = batch["prot_seq"].to(device, non_blocking=True)
            prot_type = batch["prot_type"].to(device, non_blocking=True)
            logits = model(seq, prot, prot_type, return_feats=False)
            probs = torch.sigmoid(logits).squeeze(-1).mean(dim=0).float().cpu().numpy()
            scores.append(probs)
            if (i + 1) % 25 == 0 or (i + 1) == len(loader):
                print(f"  Batch {i+1}/{len(loader)} ({time.time()-t0:.1f}s)", flush=True)

    df["munis_score"] = np.concatenate(scores, axis=0)
    df["is_canonical"] = [is_canonical_unified(a, p) for a, p in zip(df["mhc"], df["pep"])]

    csv_out = ROOT / "02_Data/cleaned/ms_monoallelic_munis_scores.csv"
    df[["mhc", "pep", "is_canonical", "munis_score"]].to_csv(csv_out, index=False)
    print(f"Saved {csv_out} ({len(df):,} rows) in {time.time()-t0:.1f}s", flush=True)

    summary = {"predictor": "MUNIS (5-model no-flanks ensemble)", "n_total": int(len(df)), "alleles": {}}
    for allele, _ in ALLELES:
        sub = df[df["mhc"] == allele]
        can = sub[sub["is_canonical"]]["munis_score"].to_numpy()
        nc = sub[~sub["is_canonical"]]["munis_score"].to_numpy()
        can_k = int((can >= 0.5).sum())
        nc_k = int((nc >= 0.5).sum())
        thr95 = float(np.quantile(can, 0.05))
        nc_k95 = int((nc >= thr95).sum())
        entry = {
            "n_total": int(len(sub)),
            "n_canon": int(len(can)),
            "n_noncanon": int(len(nc)),
            "canon_ge05_pct": round(can_k / len(can) * 100.0, 2),
            "canon_ge05_ci95": list(wilson_pct(can_k, len(can))),
            "nc_ge05_pct": round(nc_k / len(nc) * 100.0, 2),
            "nc_ge05_ci95": list(wilson_pct(nc_k, len(nc))),
            "aligned_95_thr": round(thr95, 5),
            "nc_at_canon95_pct": round(nc_k95 / len(nc) * 100.0, 2),
            "nc_at_canon95_ci95": list(wilson_pct(nc_k95, len(nc))),
            "nc_median_score": round(float(np.median(nc)), 4),
        }
        # Contaminant-stratified audit for A*02:01 (P2=P) and B*07:02 (P2 in {F,Y})
        nc_df = sub[~sub["is_canonical"]]
        if allele == "HLA-A*02:01":
            mask_contam = nc_df["pep"].str[1] == "P"
            c_sc = nc_df[mask_contam]["munis_score"].to_numpy()
            g_sc = nc_df[~mask_contam]["munis_score"].to_numpy()
            entry["contaminant_P2_P"] = {"n": int(len(c_sc)), "ge05_pct": round(float((c_sc >= 0.5).mean() * 100), 2), "at_canon95_pct": round(float((c_sc >= thr95).mean() * 100), 2)}
            entry["genuine_nc_excl_P2_P"] = {"n": int(len(g_sc)), "ge05_pct": round(float((g_sc >= 0.5).mean() * 100), 2), "at_canon95_pct": round(float((g_sc >= thr95).mean() * 100), 2)}
        elif allele == "HLA-B*07:02":
            mask_contam = nc_df["pep"].str[1].isin(["F", "Y"])
            c_sc = nc_df[mask_contam]["munis_score"].to_numpy()
            g_sc = nc_df[~mask_contam]["munis_score"].to_numpy()
            entry["contaminant_P2_FY"] = {"n": int(len(c_sc)), "ge05_pct": round(float((c_sc >= 0.5).mean() * 100), 2), "at_canon95_pct": round(float((c_sc >= thr95).mean() * 100), 2)}
            entry["genuine_nc_excl_P2_FY"] = {"n": int(len(g_sc)), "ge05_pct": round(float((g_sc >= 0.5).mean() * 100), 2), "at_canon95_pct": round(float((g_sc >= thr95).mean() * 100), 2)}
        summary["alleles"][allele] = entry
        print(
            f"  {allele:12s} | Canon@0.5={entry['canon_ge05_pct']:5.1f}% | "
            f"NC@0.5={entry['nc_ge05_pct']:5.1f}% | NC@canon95={entry['nc_at_canon95_pct']:5.1f}% (thr={thr95:.3f})",
            flush=True,
        )

    json_out = ROOT / "02_Data/cleaned/ms_monoallelic_munis.json"
    json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote {json_out}", flush=True)


if __name__ == "__main__":
    main()
