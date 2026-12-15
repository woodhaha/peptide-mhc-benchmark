#!/usr/bin/env python3
"""Train leak-free allele-rebalanced pan model across multiple seeds.

Fixes prior pre-split upsampling leakage: splits each allele's balanced dataset
into stratified 81% train / 9% val / 10% test BEFORE applying inverse-frequency
allele sample weights strictly inside the training fold. Per-seed Keras RNG is
set inside the seed loop.

Usage (smvt-md env, torch backend):
  KERAS_BACKEND=torch python src/train_pan_multiseed.py --seeds 0,1,42,123,2024
"""
import argparse, json, os
import numpy as np
from sklearn.model_selection import train_test_split

ALLELES = ["HLA-A*02:01", "HLA-A*01:01", "HLA-A*03:01", "HLA-B*07:02", "HLA-B*44:03"]
SAFE = lambda a: a.replace("*", "_").replace(":", "")


def load_splits(seed, mode="weighted"):
    """Load all 5 alleles and perform leak-free per-allele stratified splits.

    mode:
      - 'weighted': full data for every allele, inverse-allele-frequency sample_weight on train only.
      - 'unweighted': full data for every allele, uniform sample_weight (1.0).
      - 'downsampled': downsample each allele's training fold to min_allele_train_n (no leakage).
    """
    rng = np.random.RandomState(seed)
    tr_X, tr_y, tr_w, va_X, va_y, te_X, te_y = [], [], [], [], [], [], []
    per_allele_n = {}
    raw_splits = []
    for i, allele in enumerate(ALLELES):
        f = f"data/train_{SAFE(allele)}.npz"
        d = np.load(f, allow_pickle=True)
        X, y = d["X"].astype(np.float32), d["y"].astype(np.int64)
        aoh = np.zeros((len(X), len(ALLELES)), dtype=np.float32)
        aoh[:, i] = 1.0
        Xa = np.concatenate([X, aoh], axis=1)
        X_tr_full, X_te, y_tr_full, y_te = train_test_split(
            Xa, y, test_size=0.1, stratify=y, random_state=42)
        X_tr, X_va, y_tr, y_va = train_test_split(
            X_tr_full, y_tr_full, test_size=0.1, stratify=y_tr_full, random_state=seed)
        per_allele_n[allele] = {"total": int(len(X)), "train": int(len(X_tr)),
                                "val": int(len(X_va)), "test": int(len(X_te))}
        raw_splits.append((allele, X_tr, y_tr, X_va, y_va, X_te, y_te))

    min_tr = min(len(s[1]) for s in raw_splits)
    total_tr = sum(len(s[1]) for s in raw_splits)
    for allele, X_tr, y_tr, X_va, y_va, X_te, y_te in raw_splits:
        if mode == "downsampled" and len(X_tr) > min_tr:
            idx = rng.choice(len(X_tr), min_tr, replace=False)
            X_tr, y_tr = X_tr[idx], y_tr[idx]
        if mode == "weighted":
            w = np.full(len(X_tr), total_tr / (len(ALLELES) * len(X_tr)), dtype=np.float32)
        else:
            w = np.ones(len(X_tr), dtype=np.float32)
        tr_X.append(X_tr); tr_y.append(y_tr); tr_w.append(w)
        va_X.append(X_va); va_y.append(y_va)
        te_X.append(X_te); te_y.append(y_te)

    Xtr, ytr, wtr = np.concatenate(tr_X), np.concatenate(tr_y), np.concatenate(tr_w)
    perm = rng.permutation(len(Xtr))
    return (Xtr[perm], ytr[perm], wtr[perm],
            np.concatenate(va_X), np.concatenate(va_y),
            np.concatenate(te_X), np.concatenate(te_y), per_allele_n)


def build(dim):
    import keras
    m = keras.Sequential([
        keras.layers.Input(shape=(dim,)),
        keras.layers.Dense(360, activation='relu'),
        keras.layers.BatchNormalization(),
        keras.layers.Dropout(0.4),
        keras.layers.Dense(180, activation='relu'),
        keras.layers.BatchNormalization(),
        keras.layers.Dropout(0.4),
        keras.layers.Dense(90, activation='relu'),
        keras.layers.Dropout(0.3),
        keras.layers.Dense(45, activation='relu'),
        keras.layers.Dense(3, activation='softmax'),
    ])
    m.compile(optimizer=keras.optimizers.Adam(0.001),
              loss='sparse_categorical_crossentropy', metrics=['accuracy'])
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", default="0,1,42,123,2024")
    ap.add_argument("--outdir", default="models")
    ap.add_argument("--mode", choices=["weighted", "unweighted", "downsampled"], default="weighted")
    ap.add_argument("--prefix", default="deep_ffn_pan_seed")
    args = ap.parse_args()
    import keras
    seeds = [int(s) for s in args.seeds.split(",")]
    os.makedirs(args.outdir, exist_ok=True)
    summary = {"mode": args.mode, "seeds": {}}
    for seed in seeds:
        keras.backend.clear_session()
        keras.utils.set_random_seed(seed)
        Xtr, ytr, wtr, Xva, yva, Xte, yte, per_allele_n = load_splits(seed, mode=args.mode)
        summary["per_allele_n"] = per_allele_n
        m = build(Xtr.shape[1])
        cb = [keras.callbacks.EarlyStopping(monitor='val_loss', patience=15, restore_best_weights=True),
              keras.callbacks.ReduceLROnPlateau(monitor='val_loss', factor=0.5, patience=5, min_lr=1e-6)]
        m.fit(Xtr, ytr, sample_weight=wtr, epochs=150, batch_size=256,
              validation_data=(Xva, yva), callbacks=cb, verbose=0)
        acc = float(m.evaluate(Xte, yte, verbose=0)[1])
        path = os.path.join(args.outdir, f"{args.prefix}{seed}.keras") if len(seeds) > 1 else os.path.join(args.outdir, f"{args.prefix}.keras")
        m.save(path)
        summary["seeds"][str(seed)] = round(acc, 4)
        print(f"[{args.mode}] seed={seed}: test_acc={acc:.4f} -> {path}", flush=True)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
