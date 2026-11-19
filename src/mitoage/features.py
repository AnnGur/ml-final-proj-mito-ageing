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
        X = X[[c for c in X.columns if not str(c).startswith(COV_PREFIX)]]  # never filter covariate columns in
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


COV_PREFIX = "cov__"
COV_NUM = ["rin", "ischemic_min"]
COV_CAT = ["sex", "hardy"]


def add_covariates(X: pd.DataFrame, meta: pd.DataFrame, extra_num=(), extra_cat=()) -> pd.DataFrame:
    """Append donor covariates to the expression matrix as 'cov__*' columns (missing hardy -> 'missing').

    extra_num / extra_cat: additional meta columns (e.g. batch, composition) treated as numeric / categorical.
    """
    cov = meta[COV_NUM + list(extra_num) + COV_CAT + list(extra_cat)].copy()
    for c in COV_CAT + list(extra_cat):
        cov[c] = cov[c].astype(object).where(cov[c].notna(), "missing")
    cov.columns = [COV_PREFIX + c for c in cov.columns]
    return X.join(cov)


class WithCovariates(BaseEstimator, TransformerMixin):
    """Apply expression feature steps to gene columns and append encoded covariates.

    Gene columns = everything not starting with 'cov__'. Covariates: numeric ones median-imputed,
    categorical ones one-hot encoded; all learned on the training fold only.
    """

    def __init__(self, steps=None):
        self.steps = steps

    def fit(self, X, y=None):
        from sklearn.base import clone
        from sklearn.pipeline import Pipeline
        X = _as_frame(X)
        self.cov_cols_ = [c for c in X.columns if c.startswith(COV_PREFIX)]
        self.gene_cols_ = [c for c in X.columns if not c.startswith(COV_PREFIX)]
        self.genes_pipe_ = Pipeline([(n, clone(s)) for n, s in self.steps]).fit(X[self.gene_cols_], y) \
            if self.steps else None
        cov = X[self.cov_cols_]
        # categorical = text columns (sex, hardy, any extra like center); numeric = everything else
        cat = [c for c in self.cov_cols_ if not pd.api.types.is_numeric_dtype(cov[c])]
        num = [c for c in self.cov_cols_ if c not in cat]
        self.num_median_ = cov[num].astype(float).median()
        self.levels_ = {c: sorted(cov[c].astype(str).unique())[1:] for c in cat}  # drop first level
        return self

    def _cov(self, X):
        cov = X[self.cov_cols_]
        out = cov[list(self.num_median_.index)].astype(float).fillna(self.num_median_)
        for c, levels in self.levels_.items():
            v = cov[c].astype(str)
            for lv in levels:
                out[f"{c}={lv}"] = (v == lv).astype(float)
        return out

    def transform(self, X):
        X = _as_frame(X)
        cov = self._cov(X)
        if self.genes_pipe_ is None:
            return cov
        feats = self.genes_pipe_.transform(X[self.gene_cols_])
        feats = _as_frame(feats, self.genes_pipe_.get_feature_names_out())
        feats.index = X.index
        return pd.concat([feats, cov], axis=1)

    def get_feature_names_out(self, input_features=None):
        names = list(self.genes_pipe_.get_feature_names_out()) if self.genes_pipe_ is not None else []
        names += list(self.num_median_.index)
        names += [f"{c}={lv}" for c, levels in self.levels_.items() for lv in levels]
        return np.asarray(names)


def score_pathways(X: pd.DataFrame, pathways, min_genes: int = C.MIN_PATHWAY_GENES) -> pd.DataFrame:
    """Descriptive pathway scores on ALL samples (for statistics/plots, not for CV models)."""
    return PathwayScorer(pathways, min_genes).fit_transform(X)
