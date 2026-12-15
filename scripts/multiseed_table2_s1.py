#!/usr/bin/env python3
"""Unified 5-seed benchmark for Table 2 & Table S1 with paired statistics.

Produces:
  - 02_Data/cleaned/multiseed_results.json (accuracy + per-class F1 + WB precision, 5-seed mean +/- SD, ddof=1)
  - 02_Data/cleaned/multiseed_paired_stats.json (exact params, paired bootstrap 95% CIs, Holm-adjusted McNemar tests, 5-seed paired t-tests)

Usage: KERAS_BACKEND=torch python scripts/multiseed_table2_s1.py
"""
import json, os, sys, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, ttest_rel
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, f1_score, precision_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "03_Analysis"))
from blosum_utils import encode_blosum

import torch
torch.backends.cudnn.enabled = False
import keras
from keras import layers

SEEDS = [0, 1, 42, 123, 2024]


def build_ffn_nielsen():
    return keras.Sequential([
        layers.Input((180,)), layers.Dense(180, activation="relu"), layers.Dropout(0.4),
        layers.Dense(90, activation="relu"), layers.Dropout(0.3),
        layers.Dense(3, activation="softmax")], name="FFN_Nielsen")


def build_deep_ffn():
    return keras.Sequential([
        layers.Input((180,)), layers.Dense(360, activation="relu"), layers.BatchNormalization(), layers.Dropout(0.5),
        layers.Dense(180, activation="relu"), layers.BatchNormalization(), layers.Dropout(0.4),
        layers.Dense(90, activation="relu"), layers.Dropout(0.3),
        layers.Dense(45, activation="relu"), layers.Dense(3, activation="softmax")], name="Deep_FFN")


def build_cnn():
    return keras.Sequential([
        layers.Input((9, 20, 1)), layers.Conv2D(32, (3, 3), activation="relu", padding="same"), layers.Dropout(0.25),
        layers.Flatten(), layers.Dense(180, activation="relu"), layers.Dropout(0.4),
        layers.Dense(90, activation="relu"), layers.Dropout(0.3),
        layers.Dense(3, activation="softmax")], name="CNN")


def build_lstm():
    return keras.Sequential([
        layers.Input((9, 20)), layers.LSTM(64), layers.Dropout(0.3),
        layers.Dense(32, activation="relu"), layers.Dense(3, activation="softmax")], name="LSTM")


def build_resnet():
    inputs = layers.Input((180,))
    x = layers.Dense(128, activation="relu")(inputs); skip = x
    x = layers.Dense(128, activation="relu")(x); x = layers.BatchNormalization()(x); x = layers.add([x, skip])
    x = layers.Dense(64, activation="relu")(x); skip2 = x
    x = layers.Dense(64, activation="relu")(x); x = layers.BatchNormalization()(x); x = layers.add([x, skip2])
    x = layers.Dropout(0.3)(x); x = layers.Dense(3, activation="softmax")(x)
    return keras.Model(inputs, x, name="ResNet")


def reshape(X, mode):
    if mode == "cnn": return X.reshape(-1, 9, 20, 1)
    if mode == "lstm": return X.reshape(-1, 9, 20)
    return X


def exact_mcnemar(y_true, p1, p2):
    c1 = (p1 == y_true)
    c2 = (p2 == y_true)
    b = int(np.sum(c1 & ~c2))
    c = int(np.sum(~c1 & c2))
    p = float(binomtest(min(b, c), b + c, 0.5).pvalue) if (b + c) > 0 else 1.0
    return {"b": b, "c": c, "p": round(p, 4)}


def holm_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    adj = np.empty(n, dtype=float)
    running = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, p[idx] * (n - rank))
        running = max(running, val)
        adj[idx] = running
    return adj


def train_lstm_torch(X_tr, y_tr, X_te, seed):
    """Exact same LSTM(64)->Dropout(0.3)->Dense(32,relu)->Dense(3) (23,939 params), fast native PyTorch."""
    import torch.nn as nn
    torch.manual_seed(seed); np.random.seed(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    n_val = int(round(len(X_tr) * 0.2))
    Xtr_s, ytr_s = X_tr[:-n_val].reshape(-1, 9, 20), y_tr[:-n_val]
    Xva_s, yva_s = X_tr[-n_val:].reshape(-1, 9, 20), y_tr[-n_val:]
    Xte_s = X_te.reshape(-1, 9, 20)

    class LSTMNet(nn.Module):
        def __init__(self):
            super().__init__()
            self.lstm = nn.LSTM(20, 64, batch_first=True)
            self.drop = nn.Dropout(0.3)
            self.fc1 = nn.Linear(64, 32)
            self.fc2 = nn.Linear(32, 3)
        def forward(self, x):
            out, _ = self.lstm(x)
            h = self.drop(out[:, -1, :])
            return self.fc2(torch.relu(self.fc1(h)))

    net = LSTMNet().to(device)
    opt = torch.optim.Adam(net.parameters(), lr=0.001)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, factor=0.5, patience=5)
    crit = nn.CrossEntropyLoss()
    xt_v = torch.tensor(Xva_s, dtype=torch.float32, device=device)
    yt_v = torch.tensor(yva_s, dtype=torch.long, device=device)
    best_loss, best_state, wait = float("inf"), None, 0
    rng = np.random.RandomState(seed)
    for ep in range(150):
        net.train()
        perm = rng.permutation(len(Xtr_s))
        for i in range(0, len(Xtr_s), 50):
            idx = perm[i : i + 50]
            xb = torch.tensor(Xtr_s[idx], dtype=torch.float32, device=device)
            yb = torch.tensor(ytr_s[idx], dtype=torch.long, device=device)
            opt.zero_grad(); loss = crit(net(xb), yb); loss.backward(); opt.step()
        net.eval()
        with torch.no_grad():
            vloss = float(crit(net(xt_v), yt_v).item())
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
        logits = net(torch.tensor(Xte_s, dtype=torch.float32, device=device)).cpu().numpy()
    return np.argmax(logits, axis=1)


def main():
    df = pd.read_csv(ROOT / "02_Data/raw/real_peptides.csv")
    X = encode_blosum(df["peptide"].values)
    tr_mask = (df["data_type"] == "train").values
    X_tr, X_te = X[tr_mask], X[~tr_mask]
    y_tr = df["label_num"].values[tr_mask].astype(np.int32)
    y_te = df["label_num"].values[~tr_mask].astype(np.int32)
    print(f"Split: train={len(y_tr)} (NB={(y_tr==0).sum()}, WB={(y_tr==1).sum()}, SB={(y_tr==2).sum()}), "
          f"test={len(y_te)} (NB={(y_te==0).sum()}, WB={(y_te==1).sum()}, SB={(y_te==2).sum()})", flush=True)

    specs = [
        ("CNN", build_cnn, "cnn"),
        ("Deep FFN", build_deep_ffn, "ffn"),
        ("FFN (Nielsen)", build_ffn_nielsen, "ffn"),
        ("LSTM", build_lstm, "lstm"),
        ("ResNet", build_resnet, "ffn"),
    ]
    params = {}
    for name, fn, _ in specs:
        keras.backend.clear_session()
        params[name] = int(fn().count_params())
    params["Random Forest"] = None

    metrics = {name: {"accs": [], "nb_f1": [], "wb_f1": [], "sb_f1": [], "wb_prec": [], "preds": {}} for name, _, _ in specs}
    metrics["Random Forest"] = {"accs": [], "nb_f1": [], "wb_f1": [], "sb_f1": [], "wb_prec": [], "preds": {}}

    t0 = time.perf_counter()
    for seed in SEEDS:
        for name, fn, mode in specs:
            if mode == "lstm":
                yp = train_lstm_torch(X_tr, y_tr, X_te, seed)
            else:
                keras.backend.clear_session()
                keras.utils.set_random_seed(seed)
                np.random.seed(seed)
                m = fn()
                m.compile(loss="sparse_categorical_crossentropy", optimizer=keras.optimizers.Adam(0.001), metrics=["accuracy"])
                cb = [
                    keras.callbacks.EarlyStopping(monitor="val_loss", patience=10, restore_best_weights=True),
                    keras.callbacks.ReduceLROnPlateau(monitor="val_loss", factor=0.5, patience=5),
                ]
                m.fit(reshape(X_tr, mode), y_tr, epochs=150, batch_size=50, validation_split=0.2, callbacks=cb, verbose=0)
                yp = np.argmax(m.predict(reshape(X_te, mode), verbose=0), axis=1)
            acc = float(accuracy_score(y_te, yp))
            f1s = f1_score(y_te, yp, average=None, labels=[0, 1, 2])
            wb_p = float(precision_score(y_te, yp, average=None, labels=[0, 1, 2])[1])
            d = metrics[name]
            d["accs"].append(acc); d["nb_f1"].append(float(f1s[0])); d["wb_f1"].append(float(f1s[1]))
            d["sb_f1"].append(float(f1s[2])); d["wb_prec"].append(wb_p); d["preds"][seed] = yp
            print(f"  seed={seed:4d} {name:14s} acc={acc*100:.2f}% NB={f1s[0]:.3f} WB={f1s[1]:.3f} SB={f1s[2]:.3f}", flush=True)

        rf = RandomForestClassifier(n_estimators=100, random_state=seed, n_jobs=-1)
        rf.fit(X_tr, y_tr)
        yp = rf.predict(X_te)
        acc = float(accuracy_score(y_te, yp))
        f1s = f1_score(y_te, yp, average=None, labels=[0, 1, 2])
        wb_p = float(precision_score(y_te, yp, average=None, labels=[0, 1, 2])[1])
        d = metrics["Random Forest"]
        d["accs"].append(acc); d["nb_f1"].append(float(f1s[0])); d["wb_f1"].append(float(f1s[1]))
        d["sb_f1"].append(float(f1s[2])); d["wb_prec"].append(wb_p); d["preds"][seed] = yp

    # Summarize (ddof=1) + bootstrap 95% CI on seed-42 & 5-seed ensemble
    rng = np.random.RandomState(42)
    B = 5000
    boot_idx = rng.randint(0, len(y_te), size=(B, len(y_te)))

    out_summary = {}
    for name, d in sorted(metrics.items(), key=lambda kv: -np.mean(kv[1]["accs"])):
        # 5-seed mean per-sample accuracy vector -> paired bootstrap across test peptides
        correct_mat = np.stack([(d["preds"][s] == y_te).astype(float) for s in SEEDS], axis=0)  # (5, 519)
        per_sample_mean = correct_mat.mean(axis=0)
        boot_means = per_sample_mean[boot_idx].mean(axis=1)
        ci_lo, ci_hi = np.percentile(boot_means, [2.5, 97.5])
        out_summary[name] = {
            "params": params[name],
            "mean": round(float(np.mean(d["accs"])), 4),
            "sd": round(float(np.std(d["accs"], ddof=1)), 4),
            "accs": [round(a, 4) for a in d["accs"]],
            "boot_ci95": [round(float(ci_lo), 4), round(float(ci_hi), 4)],
            "nb_f1_mean": round(float(np.mean(d["nb_f1"])), 4),
            "nb_f1_sd": round(float(np.std(d["nb_f1"], ddof=1)), 4),
            "wb_f1_mean": round(float(np.mean(d["wb_f1"])), 4),
            "wb_f1_sd": round(float(np.std(d["wb_f1"], ddof=1)), 4),
            "sb_f1_mean": round(float(np.mean(d["sb_f1"])), 4),
            "sb_f1_sd": round(float(np.std(d["sb_f1"], ddof=1)), 4),
            "wb_prec_mean": round(float(np.mean(d["wb_prec"])), 4),
            "wb_prec_sd": round(float(np.std(d["wb_prec"], ddof=1)), 4),
        }

    # Pairwise tests among top 4 (CNN, Deep FFN, FFN (Nielsen), LSTM)
    top4 = ["CNN", "Deep FFN", "FFN (Nielsen)", "LSTM"]
    pairs = []
    raw_p = []
    for i in range(len(top4)):
        for j in range(i + 1, len(top4)):
            a, b = top4[i], top4[j]
            mc42 = exact_mcnemar(y_te, metrics[a]["preds"][42], metrics[b]["preds"][42])
            tstat, tp = ttest_rel(metrics[a]["accs"], metrics[b]["accs"])
            ca = np.stack([(metrics[a]["preds"][s] == y_te).astype(float) for s in SEEDS]).mean(axis=0)
            cb_v = np.stack([(metrics[b]["preds"][s] == y_te).astype(float) for s in SEEDS]).mean(axis=0)
            diff_boot = (ca - cb_v)[boot_idx].mean(axis=1)
            dlo, dhi = np.percentile(diff_boot, [2.5, 97.5])
            pairs.append({
                "pair": f"{a} vs {b}",
                "seed42_mcnemar": mc42,
                "paired_t_5seed": {"t": round(float(tstat), 3), "p": round(float(tp), 4)},
                "mean_diff_pp": round(float((np.mean(metrics[a]["accs"]) - np.mean(metrics[b]["accs"])) * 100), 2),
                "diff_boot_ci95_pp": [round(float(dlo * 100), 2), round(float(dhi * 100), 2)],
            })
            raw_p.append(mc42["p"])
    adj_p = holm_adjust(raw_p)
    for row, ap in zip(pairs, adj_p):
        row["seed42_mcnemar"]["p_holm"] = round(float(ap), 4)

    (ROOT / "02_Data/cleaned/multiseed_results.json").write_text(json.dumps(out_summary, indent=2), encoding="utf-8")
    (ROOT / "02_Data/cleaned/multiseed_paired_stats.json").write_text(json.dumps({"pairs_top4": pairs}, indent=2), encoding="utf-8")
    print(f"\nElapsed {time.perf_counter()-t0:.1f}s. Summary:")
    for k, v in out_summary.items():
        print(f"  {k:14s} ({str(v['params']):>9s} params): {v['mean']*100:.1f}±{v['sd']*100:.1f}% "
              f"CI[{v['boot_ci95'][0]*100:.1f},{v['boot_ci95'][1]*100:.1f}] | "
              f"NB={v['nb_f1_mean']:.3f} WB={v['wb_f1_mean']:.3f} SB={v['sb_f1_mean']:.3f} (WBp={v['wb_prec_mean']:.3f})")
    print("\nTop-4 pairwise tests:")
    for p in pairs:
        print(" ", p)


if __name__ == "__main__":
    main()
