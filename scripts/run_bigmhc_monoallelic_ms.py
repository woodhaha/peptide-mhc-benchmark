#!/usr/bin/env python3
"""Run official 7-model BigMHC_EL ensemble on all 25,601 verified mono-allelic MS-eluted 9-mers."""
import csv, json, os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import torch

os.environ["TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD"] = "1"
torch.backends.cudnn.enabled = False  # Avoid Windows cuDNN symbol mismatch on PyTorch 2.10; pure CUDA LSTM kernels

ROOT = Path(__file__).resolve().parent.parent
BIGMHC_DIR = Path(
    os.environ.get(
        "BIGMHC_DIR",
        r"C:\Users\woodh\.gemini\antigravity-cli\brain\1b075ac8-7bc7-4636-982f-1f5fb1d440ba\scratch\bigmhc_minimal",
    )
)
sys.path.insert(0, str(BIGMHC_DIR / "src"))

from bigmhc import BigMHC
from dataset import Dataset
from mhcenc import MHCEncoder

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


def score_dataset(csv_path: Path, device: str, batch_size: int = 2048) -> pd.DataFrame:
    mhcenc = MHCEncoder.read(str(BIGMHC_DIR / "data" / "pseudoseqs.csv"))
    pmhcs = Dataset.readPMHCs(
        fp=str(csv_path),
        allele=0,
        pepcol=1,
        tgtcol=None,
        hdrcnt=1,
        verbose=False,
    )
    ds = Dataset(pmhcs=pmhcs, mhcenc=mhcenc)
    ds.makebats(batch_size, shuffle=False, evendist=False)
    n_batches = len(ds)
    model_dirs = [BIGMHC_DIR / "models" / f"bat{2**x}" for x in range(9, 16)]

    # Pre-materialize batches once in RAM (fast for 25,601 9-mers)
    enc_batches = [ds[i] for i in range(n_batches)]
    raw_batches = [ds.getbat(idx=i, enc=False) for i in range(n_batches)]

    sum_probs = [np.zeros(len(rb), dtype=np.float64) for rb in raw_batches]
    for m_idx, mdir in enumerate(model_dirs):
        mt0 = time.time()
        model = BigMHC.load(str(mdir))
        model.eval()
        model.to(device)
        with torch.no_grad():
            for b_idx, bat in enumerate(enc_batches):
                out, _ = model(mhc=bat.mhc.to(device), pep=bat.pep.to(device))
                sum_probs[b_idx] += torch.sigmoid(out).detach().cpu().numpy().reshape(-1)
        del model
        if device.startswith("cuda"):
            torch.cuda.empty_cache()
        print(f"  Model {m_idx+1}/7 ({mdir.name}) done in {time.time()-mt0:.1f}s", flush=True)

    dfs = []
    for rb, sp in zip(raw_batches, sum_probs):
        rb = rb.copy()
        rb["BigMHC_EL"] = sp / len(model_dirs)
        dfs.append(rb)
    return pd.concat(dfs).sort_index()


def main():
    t0 = time.time()
    device = "cuda:0" if torch.cuda.is_available() else "cpu"
    print(f"BigMHC_EL 7-model inference on {device} (cudnn={torch.backends.cudnn.enabled})", flush=True)

    # 1. Parity check against existing A0201.prd reference (first 5 peptides)
    ref_prd = ROOT / "06_Bioinformatics_Submission/data_package/bigmhc_results/A0201.prd"
    ref_df = pd.read_csv(ref_prd).head(5)
    chk_in = BIGMHC_DIR / "parity_check.csv"
    ref_df[["mhc", "pep"]].to_csv(chk_in, index=False)
    chk_out = score_dataset(chk_in, device=device, batch_size=64)
    max_diff = float(np.max(np.abs(chk_out["BigMHC_EL"].to_numpy() - ref_df["BigMHC_EL"].to_numpy())))
    print(f"Parity check vs A0201.prd (5 peps): max_abs_diff = {max_diff:.2e}", flush=True)
    assert max_diff < 1e-4, f"Parity mismatch: {max_diff}"

    # 2. Score all 25,601 verified mono-allelic MS ligands
    rows = []
    for allele, safe in ALLELES:
        p = ROOT / f"02_Data/cleaned/ms_eluted_monoallelic_{safe}.csv"
        with p.open(encoding="utf-8") as f:
            for r in csv.DictReader(f):
                rows.append({"mhc": allele, "pep": r["peptide"].strip()})

    tmp_in = BIGMHC_DIR / "ms_monoallelic_25601_input.csv"
    pd.DataFrame(rows).to_csv(tmp_in, index=False)
    print(f"Scoring {len(rows):,} mono-allelic MS 9-mers across 5 alleles...", flush=True)

    df = score_dataset(tmp_in, device=device, batch_size=2048)
    assert len(df) == len(rows), f"Expected {len(rows)} rows, got {len(df)}"
    df["is_canonical"] = [is_canonical_unified(a, p) for a, p in zip(df["mhc"], df["pep"])]

    csv_out = ROOT / "02_Data/cleaned/ms_monoallelic_bigmhc_scores.csv"
    df[["mhc", "pep", "is_canonical", "BigMHC_EL"]].to_csv(csv_out, index=False)
    print(f"Saved {csv_out} ({len(df):,} rows) in {time.time()-t0:.1f}s", flush=True)

    summary = {"predictor": "BigMHC_EL (7-model ensemble)", "n_total": int(len(df)), "parity_max_diff": round(max_diff, 8), "alleles": {}}
    for allele, _ in ALLELES:
        sub = df[df["mhc"] == allele]
        can = sub[sub["is_canonical"]]["BigMHC_EL"].to_numpy()
        nc = sub[~sub["is_canonical"]]["BigMHC_EL"].to_numpy()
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
        nc_df = sub[~sub["is_canonical"]]
        if allele == "HLA-A*02:01":
            mask_contam = nc_df["pep"].str[1] == "P"
            c_sc = nc_df[mask_contam]["BigMHC_EL"].to_numpy()
            g_sc = nc_df[~mask_contam]["BigMHC_EL"].to_numpy()
            entry["contaminant_P2_P"] = {"n": int(len(c_sc)), "ge05_pct": round(float((c_sc >= 0.5).mean() * 100), 2), "at_canon95_pct": round(float((c_sc >= thr95).mean() * 100), 2)}
            entry["genuine_nc_excl_P2_P"] = {"n": int(len(g_sc)), "ge05_pct": round(float((g_sc >= 0.5).mean() * 100), 2), "at_canon95_pct": round(float((g_sc >= thr95).mean() * 100), 2)}
        elif allele == "HLA-B*07:02":
            mask_contam = nc_df["pep"].str[1].isin(["F", "Y"])
            c_sc = nc_df[mask_contam]["BigMHC_EL"].to_numpy()
            g_sc = nc_df[~mask_contam]["BigMHC_EL"].to_numpy()
            entry["contaminant_P2_FY"] = {"n": int(len(c_sc)), "ge05_pct": round(float((c_sc >= 0.5).mean() * 100), 2), "at_canon95_pct": round(float((c_sc >= thr95).mean() * 100), 2)}
            entry["genuine_nc_excl_P2_FY"] = {"n": int(len(g_sc)), "ge05_pct": round(float((g_sc >= 0.5).mean() * 100), 2), "at_canon95_pct": round(float((g_sc >= thr95).mean() * 100), 2)}
        summary["alleles"][allele] = entry
        print(
            f"  {allele:12s} | Canon@0.5={entry['canon_ge05_pct']:5.1f}% | "
            f"NC@0.5={entry['nc_ge05_pct']:5.1f}% | NC@canon95={entry['nc_at_canon95_pct']:5.1f}% (thr={thr95:.3f})",
            flush=True,
        )

    json_out = ROOT / "02_Data/cleaned/ms_monoallelic_bigmhc.json"
    json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote {json_out}", flush=True)


if __name__ == "__main__":
    main()
