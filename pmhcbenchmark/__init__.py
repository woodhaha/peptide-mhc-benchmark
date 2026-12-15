"""Peptide-MHC-I binding prediction with a per-allele Deep FFN (BLOSUM62).

Scores 9-mer peptides for five common HLA class I alleles using pure-NumPy
inference (`pmhcbenchmark/data/pmhc_models.npz`). The score is
P(weak binder) + P(strong binder); >= 0.5 is classified as a binder.

Reference: "The Non-Canonical Frontier of Peptide-MHC-I Binding:
A Benchmark-Hygiene Audit with Five-Allele Generalization" (Zhuang et al., 2026).
"""
from .numpy_model import NumpyModel, load_numpy_models
from .predictor import ALLELES, load_predictor, predict

__version__ = "1.0.0"
__all__ = ["predict", "load_predictor", "load_numpy_models", "NumpyModel", "ALLELES", "__version__"]
