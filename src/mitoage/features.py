"""Leakage-safe feature transformers (everything learned is fitted on training folds only)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin

from . import config as C


def _as_frame(X, columns=None) -> pd.DataFrame:
    return X if isinstance(X, pd.DataFrame) else pd.DataFrame(X, columns=columns)


class ExpressionFilter(BaseEstimator, TransformerMixin):
    """Keep genes expressed in the TRAINING samples.

    A gene is kept if log2(TPM+1) >= min_expr in at least min_frac of training samples.
    """

    def __init__(self, min_expr: float = 1.0, min_frac: float = 0.2):
        self.min_expr = min_expr
        self.min_frac = min_frac

    def fit(self, X, y=None):
        X = _as_frame(X)
        frac = (X >= self.min_expr).mean(axis=0)
        self.genes_ = list(X.columns[frac >= self.min_frac])
        return self

    def transform(self, X):
        return _as_frame(X)[self.genes_]

    def get_feature_names_out(self, input_features=None):
        return np.asarray(self.genes_)


class GeneSubset(BaseEstimator, TransformerMixin):
    """Keep only genes from a fixed list (e.g. MitoCarta). No learning."""

    def __init__(self, genes=None):
        self.genes = genes

    def fit(self, X, y=None):
        X = _as_frame(X)
        wanted = set(self.genes or [])
        self.genes_ = [g for g in X.columns if g in wanted]
        if not self.genes_:
            raise ValueError("GeneSubset: none of the requested genes are in X")
        return self

    def transform(self, X):
        return _as_frame(X)[self.genes_]

    def get_feature_names_out(self, input_features=None):
        return np.asarray(self.genes_)


class PathwayScorer(BaseEstimator, TransformerMixin):
    """Pathway score = mean z-score of the pathway's genes.

    Gene means/SDs come from the training samples only; pathways with fewer than
    min_genes measured genes are dropped.
    """

    def __init__(self, pathways=None, min_genes: int = C.MIN_PATHWAY_GENES):
        self.pathways = pathways
        self.min_genes = min_genes

    def fit(self, X, y=None):
        X = _as_frame(X)
        cols = set(X.columns)
        self.members_ = {}
        for name, genes in (self.pathways or {}).items():
            present = sorted(g for g in genes if g in cols)
            if len(present) >= self.min_genes:
                self.members_[name] = present
        if not self.members_:
            raise ValueError("PathwayScorer: no pathway has enough measured genes")
        used = sorted(set().union(*self.members_.values()))
        self.mean_ = X[used].mean()
        self.std_ = X[used].std(ddof=0).replace(0, 1.0)
        return self

    def transform(self, X):
        X = _as_frame(X)
        Z = (X[self.mean_.index] - self.mean_) / self.std_
        scores = {name: Z[genes].mean(axis=1) for name, genes in self.members_.items()}
        return pd.DataFrame(scores, index=X.index)

    def get_feature_names_out(self, input_features=None):
        return np.asarray(list(self.members_))


def score_pathways(X: pd.DataFrame, pathways, min_genes: int = C.MIN_PATHWAY_GENES) -> pd.DataFrame:
    """Descriptive pathway scores on ALL samples (for statistics/plots, not for CV models)."""
    return PathwayScorer(pathways, min_genes).fit_transform(X)
