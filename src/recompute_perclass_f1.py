#!/usr/bin/env python3
"""Recompute per-class F1 (NB/WB/SB) for the 5 Keras architectures.

Loads the final models in 03_Analysis/models/, encodes the 519-peptide test set
with the correct per-model encoding, and reports per-class precision/recall/F1.

Runtime: smvt-md (keras + torch backend). RF (.rds) handled separately in R.
"""
import os, sys
import numpy as np
import pandas as pd

os.environ["KERAS_BACKEND"] = "torch"
sys.path.insert(0, "03_Analysis")
import keras
from blosum_utils import encode_blosum, encode_blosum_image, encode_blosum_lstm

df = pd.read_csv("02_Data/raw/real_peptides.csv")
peptides = df["peptide"].values
y_test = df["label_num"].values.astype(np.int32)
test_mask = (df["data_type"] != "train").values
pep_test = peptides[test_mask]
y_test = y_test[test_mask]
print(f"test peptides: {len(pep_test)}")

# model -> (path, encoder)
MODELS = [
    ("Deep FFN", "03_Analysis/models/Deep_FFN.keras", encode_blosum),
    ("FFN (Nielsen)", "03_Analysis/models/FFN_Jessen.keras", encode_blosum),
    ("CNN", "03_Analysis/models/CNN.keras", encode_blosum_image),
    ("LSTM", "03_Analysis/models/LSTM.keras", encode_blosum_lstm),
    ("ResNet", "03_Analysis/models/ResNet.keras", encode_blosum),
]

def per_class_f1(y_true, y_pred):
    rows = {}
    for cls, name in [(0, "NB"), (1, "WB"), (2, "SB")]:
        tp = ((y_pred == cls) & (y_true == cls)).sum()
        fp = ((y_pred == cls) & (y_true != cls)).sum()
        fn = ((y_true == cls) & (y_pred != cls)).sum()
        prec = tp / (tp + fp) if tp + fp else 0
        rec = tp / (tp + fn) if tp + fn else 0
        f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0
        rows[name] = (prec, rec, f1)
    acc = (y_true == y_pred).mean()
    return rows, acc

print(f"\n{'Model':<14}{'Acc':>7}{'NB_F1':>8}{'WB_F1':>8}{'SB_F1':>8}   (WB prec)")
for name, path, enc in MODELS:
    X = enc(pep_test)
    model = keras.models.load_model(path, compile=False)
    probs = model.predict(X, verbose=0)
    y_pred = np.argmax(probs, axis=1)
    rows, acc = per_class_f1(y_test, y_pred)
    print(f"{name:<14}{acc:>7.4f}{rows['NB'][2]:>8.3f}{rows['WB'][2]:>8.3f}{rows['SB'][2]:>8.3f}   (WB prec {rows['WB'][0]:.3f})")
