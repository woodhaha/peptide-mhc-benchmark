#!/usr/bin/env python3
"""Regenerate Figure 6 (t-SNE of Deep FFN penultimate layer) — split across two envs.

Mode --extract (run in smvt-md: keras + torch backend, no matplotlib):
    loads Deep_FFN.keras, extracts 45-dim penultimate features + predictions,
    saves 06_Logs/tsne_features.npz.

Mode --plot (run in pythoncore-3.14-64: matplotlib + sklearn, no keras):
    loads the npz, runs t-SNE, plots the by-class panel to the submission dir.
"""
import os, sys, argparse
import numpy as np

sys.path.insert(0, "03_Analysis")

def do_extract():
    os.environ["KERAS_BACKEND"] = "torch"
    import pandas as pd
    import keras
    from blosum_utils import encode_blosum

    model = keras.saving.load_model("03_Analysis/models/Deep_FFN.keras", compile=False)
    feat_model = keras.Sequential(model.layers[:-1], name="feature_extractor")

    df = pd.read_csv("02_Data/raw/real_peptides.csv")
    peptides = df["peptide"].values
    X = encode_blosum(peptides)
    y = df["label_num"].values.astype(np.int32)
    train_mask = (df["data_type"] == "train").values
    X_test, y_test = X[~train_mask], y[~train_mask]

    test_feats = feat_model.predict(X_test, verbose=0)
    y_pred_probs = model.predict(X_test, verbose=0)
    y_pred = np.argmax(y_pred_probs, axis=1)
    correct = (y_pred == y_test).astype(int)

    np.savez("06_Logs/tsne_features.npz", feats=test_feats, y_test=y_test, y_pred=y_pred, correct=correct)
    print(f"saved 06_Logs/tsne_features.npz  feats={test_feats.shape}")

def do_plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sklearn.manifold import TSNE

    d = np.load("06_Logs/tsne_features.npz")
    feats, y_test, y_pred, correct = d["feats"], d["y_test"], d["y_pred"], d["correct"]

    tsne = TSNE(n_components=2, perplexity=30, max_iter=1000, random_state=42, verbose=0)
    coords = tsne.fit_transform(feats)

    CLASS_COLORS = ["#377EB8", "#FF7F00", "#4DAF4A"]  # NB, WB, SB
    CLASS_LABELS = ["Non-Binder", "Weak Binder", "Strong Binder"]

    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    for cls in range(3):
        mask = y_test == cls
        ax.scatter(coords[mask, 0], coords[mask, 1],
                   c=CLASS_COLORS[cls], label=CLASS_LABELS[cls],
                   s=14, alpha=0.7, edgecolors="none")
    ax.set_title("t-SNE by True Class", fontsize=13, fontweight="bold", pad=12)
    ax.set_xlabel("t-SNE Dimension 1", fontsize=11)
    ax.set_ylabel("t-SNE Dimension 2", fontsize=11)
    ax.legend(loc="best", fontsize=10, markerscale=2)
    ax.set_facecolor("white")
    fig.tight_layout()
    out = "06_Bioinformatics_Submission/figures/Figure6"
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
    print(f"saved {out}.pdf/.png")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["extract", "plot"])
    a = ap.parse_args()
    (do_extract if a.mode == "extract" else do_plot)()
