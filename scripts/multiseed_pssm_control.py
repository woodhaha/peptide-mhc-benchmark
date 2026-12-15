#!/usr/bin/env python3
"""Five-seed evaluation of the crystallographic HLA-A*02:01 PSSM label-source control.

Reproduces the exact 15,000-peptide PSSM pool from 03_Analysis/R_scripts/run_pssm_cv_iedb.py
(top 2% SB, next 5% WB, balanced downsampling, 90/10 split, rng seed 42) with the verified
symmetric BLOSUM62 encoder (03_Analysis/blosum_utils.py) across the five study training seeds
(0, 1, 42, 123, 2024), providing genuine mean +/- SD (ddof=1) for Table 3 and Figure 1C.
"""
import json, os, sys, time
from pathlib import Path
import numpy as np
import torch
torch.backends.cudnn.enabled = False
os.environ.setdefault("KERAS_BACKEND", "torch")
import keras
from keras import layers
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, f1_score

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "03_Analysis"))
from blosum_utils import AA, encode_blosum, score_pssm_vectorized

SEEDS = [0, 1, 42, 123, 2024]


def build_deep_ffn():
    return keras.Sequential([
        layers.Input((180,)),
        layers.Dense(360, activation="relu"), layers.BatchNormalization(), layers.Dropout(0.5),
        layers.Dense(180, activation="relu"), layers.BatchNormalization(), layers.Dropout(0.4),
        layers.Dense(90, activation="relu"), layers.Dropout(0.3),
        layers.Dense(45, activation="relu"),
        layers.Dense(3, activation="softmax"),
    ], name="Deep_FFN")


def build_cnn():
    return keras.Sequential([
        layers.Input((9, 20, 1)),
        layers.Conv2D(32, (3, 3), activation="relu", padding="same"), layers.Dropout(0.25),
        layers.Flatten(),
        layers.Dense(180, activation="relu"), layers.Dropout(0.4),
        layers.Dense(90, activation="relu"), layers.Dropout(0.3),
        layers.Dense(3, activation="softmax"),
    ], name="CNN")


def main():
    t0 = time.perf_counter()
    rng = np.random.default_rng(42)
    nc = 15000
    gc = rng.integers(0, 20, (nc, 9))
    gp = ["".join(AA[i] for i in r) for r in gc]
    sc = score_pssm_vectorized(gp)
    sbq = np.quantile(sc, 0.98)
    wbq = np.quantile(sc, 0.93)
    pln = np.zeros(nc, dtype=np.int32)
    pln[sc >= wbq] = 1
    pln[sc >= sbq] = 2
    mc = min(int((pln == i).sum()) for i in range(3))
    sel = np.concatenate([rng.choice(np.where(pln == i)[0], mc, replace=False) for i in range(3)])
    sp = [gp[s] for s in sel]
    sl = pln[sel]
    Xp = encode_blosum(sp)
    nt = len(sel) // 10
    ip = rng.permutation(len(sel))
    Xtr, Xte = Xp[ip[nt:]], Xp[ip[:nt]]
    ytr, yte = sl[ip[nt:]], sl[ip[:nt]]
    print(f"PSSM balanced dataset: n={len(sel)} (train={len(ytr)}, test={len(yte)}, per_class={mc})", flush=True)

    results = {
        "pool_size": nc,
        "n_balanced": int(len(sel)),
        "n_train": int(len(ytr)),
        "n_test": int(len(yte)),
        "seeds": SEEDS,
        "models": {},
    }

    for name in ("Deep FFN", "CNN", "Random Forest"):
        accs, f1s = [], []
        for seed in SEEDS:
            if name == "Random Forest":
                rf = RandomForestClassifier(100, random_state=seed, n_jobs=-1)
                rf.fit(Xtr, ytr)
                pred = rf.predict(Xte)
            else:
                keras.backend.clear_session()
                keras.utils.set_random_seed(seed)
                if name == "CNN":
                    m = build_cnn()
                    Xt, Xe = Xtr.reshape(-1, 9, 20, 1), Xte.reshape(-1, 9, 20, 1)
                else:
                    m = build_deep_ffn()
                    Xt, Xe = Xtr, Xte
                m.compile(loss="sparse_categorical_crossentropy",
                          optimizer=keras.optimizers.Adam(0.001), metrics=["accuracy"])
                cbs = [
                    keras.callbacks.EarlyStopping(monitor="val_loss", patience=10, restore_best_weights=True),
                    keras.callbacks.ReduceLROnPlateau(monitor="val_loss", factor=0.5, patience=5, min_lr=1e-6),
                ]
                m.fit(Xt, ytr, epochs=150, batch_size=50, validation_split=0.2, callbacks=cbs, verbose=0)
                pred = np.argmax(m.predict(Xe, verbose=0), axis=1)
            acc = float(accuracy_score(yte, pred))
            mf1 = float(f1_score(yte, pred, average="macro"))
            accs.append(round(acc, 4))
            f1s.append(round(mf1, 4))
            print(f"  {name:15s} seed={seed:4d}: acc={acc*100:.2f}% macro_f1={mf1:.4f}", flush=True)
        results["models"][name] = {
            "accs": accs,
            "mean": round(float(np.mean(accs)), 4),
            "sd": round(float(np.std(accs, ddof=1)), 4),
            "macro_f1_mean": round(float(np.mean(f1s)), 4),
            "macro_f1_sd": round(float(np.std(f1s, ddof=1)), 4),
        }

    out = ROOT / "02_Data/cleaned/pssm_multiseed_results.json"
    out.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nDone in {time.perf_counter()-t0:.1f}s. Summary:")
    for k, v in results["models"].items():
        print(f"  {k:15s}: {v['mean']*100:.1f} +/- {v['sd']*100:.1f}% (macro F1 {v['macro_f1_mean']:.3f})")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
