#!/usr/bin/env python3
"""Unified 5-fold stratified CV for ALL 6 encoding strategies in Table 4.

Fixes Round-1 audit defects:
  1. Evaluates all 6 encodings (BLOSUM62, ESM-2 t6 mean-pool, ESM-2 t6 per-pos,
     ESM-2 t12 per-pos, ESM-2 t12 + L2, ESM-2 t33 650M per-pos) under ONE identical
     5-fold stratified CV protocol (native PyTorch MLP on GPU, Adam lr=0.001, batch=50,
     val_split=0.2, EarlyStopping patience=10, ReduceLROnPlateau patience=5).
  2. Reports sample SD (ddof=1) and paired fold-level t-tests vs BLOSUM62.
  3. Extracts & caches t12 and t33 embeddings locally from HuggingFace cache.

Usage: KERAS_BACKEND=torch python scripts/cv_encodings_unified.py
"""
import json, os, sys, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_rel
from sklearn.metrics import accuracy_score, f1_score
from sklearn.model_selection import StratifiedKFold

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "03_Analysis"))
from blosum_utils import encode_blosum

import torch
torch.backends.cudnn.enabled = False
import keras
from keras import layers, regularizers


def extract_esm_embeddings(peptides, model_name, cache_path, batch_size=256):
    if cache_path.exists():
        arr = np.load(cache_path)
        print(f"  [cache] {model_name}: {arr.shape}", flush=True)
        return arr
    from transformers import AutoTokenizer, AutoModel
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"  [extract] {model_name} on {device} for {len(peptides)} peptides...", flush=True)
    tok = AutoTokenizer.from_pretrained(model_name, local_files_only=True)
    mdl = AutoModel.from_pretrained(model_name, local_files_only=True, attn_implementation="eager")
    if device == "cuda":
        mdl = mdl.half().to(device)
    mdl.eval()
    chunks = []
    with torch.no_grad():
        for i in range(0, len(peptides), batch_size):
            batch = list(peptides[i : i + batch_size])
            enc = tok(batch, return_tensors="pt", padding=True)
            enc = {k: v.to(device) for k, v in enc.items()}
            out = mdl(**enc).last_hidden_state[:, 1:10, :].float().cpu().numpy()  # (B, 9, D)
            chunks.append(out.reshape(len(batch), -1))
    arr = np.concatenate(chunks, axis=0).astype(np.float32)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    np.save(cache_path, arr)
    del mdl
    if device == "cuda":
        torch.cuda.empty_cache()
    print(f"  [saved] {cache_path}: {arr.shape}", flush=True)
    return arr


def run_fold_torch(X_tr, y_tr, X_va, y_va, is_blosum, l2_val, seed):
    """Exact same architecture & training schedule as Keras, GPU-resident for 50x speedup."""
    import torch.nn as nn
    torch.manual_seed(seed); np.random.seed(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    n_val = int(round(len(X_tr) * 0.2))
    # Stratified or tail 20% internal validation split (matching Keras validation_split=0.2)
    X_fit, y_fit = X_tr[:-n_val], y_tr[:-n_val]
    X_es, y_es = X_tr[-n_val:], y_tr[-n_val:]

    dim = X_tr.shape[1]
    if is_blosum:
        net = nn.Sequential(
            nn.Linear(dim, 360), nn.ReLU(), nn.BatchNorm1d(360), nn.Dropout(0.5),
            nn.Linear(360, 180), nn.ReLU(), nn.BatchNorm1d(180), nn.Dropout(0.4),
            nn.Linear(180, 90), nn.ReLU(), nn.Dropout(0.3),
            nn.Linear(90, 45), nn.ReLU(),
            nn.Linear(45, 3),
        ).to(device)
    else:
        net = nn.Sequential(
            nn.Linear(dim, 256), nn.ReLU(), nn.BatchNorm1d(256), nn.Dropout(0.5),
            nn.Linear(256, 128), nn.ReLU(), nn.BatchNorm1d(128), nn.Dropout(0.4),
            nn.Linear(128, 64), nn.ReLU(), nn.Dropout(0.3),
            nn.Linear(64, 3),
        ).to(device)

    opt = torch.optim.Adam(net.parameters(), lr=0.001, weight_decay=l2_val)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, factor=0.5, patience=5)
    crit = nn.CrossEntropyLoss()

    xf = torch.tensor(X_fit, dtype=torch.float32, device=device)
    yf = torch.tensor(y_fit, dtype=torch.long, device=device)
    xe = torch.tensor(X_es, dtype=torch.float32, device=device)
    ye = torch.tensor(y_es, dtype=torch.long, device=device)
    xv = torch.tensor(X_va, dtype=torch.float32, device=device)

    best_loss, best_state, wait = float("inf"), None, 0
    gen = torch.Generator(device=device).manual_seed(seed)
    n_fit = len(X_fit)
    for _ in range(150):
        net.train()
        perm = torch.randperm(n_fit, generator=gen, device=device)
        for i in range(0, n_fit, 50):
            idx = perm[i : i + 50]
            if len(idx) < 2:
                continue
            opt.zero_grad()
            loss = crit(net(xf[idx]), yf[idx])
            loss.backward()
            opt.step()
        net.eval()
        with torch.no_grad():
            vloss = float(crit(net(xe), ye).item())
        sched.step(vloss)
        if vloss < best_loss - 1e-6:
            best_loss = vloss
            best_state = {k: v.detach().cpu().clone() for k, v in net.state_dict().items()}
            wait = 0
        else:
            wait += 1
            if wait >= 10:
                break
    net.load_state_dict(best_state)
    net.eval()
    with torch.no_grad():
        yp = net(xv).argmax(dim=1).cpu().numpy()
    return float(accuracy_score(y_va, yp) * 100.0), float(f1_score(y_va, yp, average="macro"))


def main():
    df = pd.read_csv(ROOT / "02_Data/raw/real_peptides.csv")
    peps = df["peptide"].values
    y = df["label_num"].values.astype(np.int32)
    cache_dir = ROOT / "03_Analysis/models"

    X_blosum = encode_blosum(peps)
    X_t6 = np.load(cache_dir / "esm2_t6_embeddings.npy").astype(np.float32)  # (5190, 2880)
    X_t6_mean = X_t6.reshape(len(peps), 9, 320).mean(axis=1).astype(np.float32)  # (5190, 320)
    X_t12 = extract_esm_embeddings(peps, "facebook/esm2_t12_35M_UR50D", cache_dir / "esm2_t12_embeddings.npy")
    X_t33 = extract_esm_embeddings(peps, "facebook/esm2_t33_650M_UR50D", cache_dir / "esm2_t33_650m_embeddings.npy", batch_size=64)

    configs = [
        ("BLOSUM62", X_blosum, True, 0.0),
        ("ESM-2 t6 mean pool", X_t6_mean, False, 0.0),
        ("ESM-2 t6 per-pos", X_t6, False, 0.0),
        ("ESM-2 t12 per-pos", X_t12, False, 0.0),
        ("ESM-2 t12 + L2", X_t12, False, 1e-3),
        ("ESM-2 t33 (650M) per-pos", X_t33, False, 0.0),
    ]

    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    rows = []
    t0 = time.perf_counter()
    for enc_name, X, is_bl, l2v in configs:
        accs, f1s = [], []
        for fold, (tr, va) in enumerate(skf.split(X_blosum, y), 1):
            acc, mf1 = run_fold_torch(X[tr], y[tr], X[va], y[va], is_bl, l2v, seed=42 + fold)
            accs.append(acc); f1s.append(mf1)
            rows.append({"encoding": enc_name, "dim": int(X.shape[1]), "fold": fold,
                         "accuracy": round(acc, 2), "macro_f1": round(mf1, 4)})
        print(f"  {enc_name:26s} (dim={X.shape[1]:5d}): {np.mean(accs):.2f} ± {np.std(accs, ddof=1):.2f}%  "
              f"folds={[round(a, 1) for a in accs]}", flush=True)

    res_df = pd.DataFrame(rows)
    res_df.to_csv(ROOT / "02_Data/cleaned/esm2_cv_unified_results.csv", index=False)

    bl_accs = res_df[res_df["encoding"] == "BLOSUM62"]["accuracy"].to_numpy()
    summary = {}
    for enc_name, X, _, _ in configs:
        sub = res_df[res_df["encoding"] == enc_name]
        a = sub["accuracy"].to_numpy()
        f = sub["macro_f1"].to_numpy()
        p_vs_bl = 1.0 if enc_name == "BLOSUM62" else float(ttest_rel(a, bl_accs).pvalue)
        summary[enc_name] = {
            "dim": int(X.shape[1]),
            "cv_acc_mean": round(float(a.mean()), 2),
            "cv_acc_sd": round(float(a.std(ddof=1)), 2),
            "folds": [round(float(x), 2) for x in a],
            "macro_f1_mean": round(float(f.mean()), 4),
            "macro_f1_sd": round(float(f.std(ddof=1)), 4),
            "paired_t_p_vs_blosum62": round(p_vs_bl, 4),
        }
    (ROOT / "02_Data/cleaned/esm2_cv_unified_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nElapsed {time.perf_counter()-t0:.1f}s. Saved esm2_cv_unified_results.csv & summary.json", flush=True)


if __name__ == "__main__":
    main()
