"""Mitochondrial age estimate: predict age (10-year GTEx brackets) from mitochondrial features only.

Uses every donor aged 20-79 (not just the young/old extremes). Models are sklearn regressors that predict age in
years, so they share one nested-CV loop and one MAE scorer:

- OrdinalLogistic: cumulative ("Frank & Hall") ordinal model. One L2 logistic regression per bracket boundary
  estimates P(age > boundary); the bracket probabilities follow from their differences and the prediction is the
  expected bracket midpoint. Respects that brackets are ordered without pretending midpoints are exact ages.
- Ridge / elastic net on the bracket midpoint, RBF support-vector regression, histogram gradient boosting.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.base import BaseEstimator, RegressorMixin, clone
from sklearn.dummy import DummyRegressor
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import ElasticNet, LogisticRegression, Ridge
from sklearn.model_selection import GridSearchCV, KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR

from . import config as C, modeling as M

MIDS = np.array(sorted(C.AGE_MIDPOINTS.values()), dtype=float)   # 24.5 ... 74.5


class OrdinalLogistic(BaseEstimator, RegressorMixin):
    """Cumulative-logit ordinal model over the GTEx age brackets; predict() returns expected age in years."""

    def __init__(self, C: float = 0.1, mids=tuple(MIDS)):
        self.C = C
        self.mids = mids

    def fit(self, X, y):
        mids = np.asarray(self.mids, float)
        self.thresholds_ = (mids[:-1] + mids[1:]) / 2
        y = np.asarray(y, float)
        self.models_ = []
        for t in self.thresholds_:
            yy = (y > t).astype(int)
            if yy.min() == yy.max():                       # boundary with no donors on one side
                self.models_.append(float(yy[0]))
            else:
                self.models_.append(LogisticRegression(C=self.C, max_iter=5000).fit(X, yy))
        return self

    def cumulative(self, X) -> np.ndarray:
        """P(age > boundary k), forced to be non-increasing in k."""
        cols = [np.full(len(X), m) if isinstance(m, float) else m.predict_proba(X)[:, 1] for m in self.models_]
        cum = np.column_stack(cols)
        return np.minimum.accumulate(cum, axis=1)

    def predict_proba(self, X) -> np.ndarray:
        cum = self.cumulative(X)
        n = cum.shape[0]
        upper = np.column_stack([np.ones(n), cum])
        lower = np.column_stack([cum, np.zeros(n)])
        return np.clip(upper - lower, 0, 1)

    def predict(self, X) -> np.ndarray:
        return self.predict_proba(X) @ np.asarray(self.mids, float)

    def coef_mean(self) -> np.ndarray:
        """Average coefficient over the bracket boundaries (positive = older)."""
        return np.mean([m.coef_[0] for m in self.models_ if not isinstance(m, float)], axis=0)


# model name -> (estimator, inner grid on the 'model__' step)
MODELS = {
    "median_baseline": (DummyRegressor(strategy="median"), {}),
    "ordinal_logistic": (OrdinalLogistic(), {"model__C": [0.001, 0.01, 0.1, 1.0, 10.0]}),
    "ridge": (Ridge(), {"model__alpha": [1, 10, 100, 1000, 10000]}),
    "elastic_net": (ElasticNet(l1_ratio=0.5, max_iter=20000), {"model__alpha": [0.03, 0.1, 0.3, 1.0]}),
    "svr_rbf": (SVR(epsilon=2.0), {"model__C": [1, 10, 100]}),
    "hist_gbm": (HistGradientBoostingRegressor(max_iter=200, learning_rate=0.05, random_state=C.RANDOM_STATE),
                 {"model__max_leaf_nodes": [7, 15], "model__min_samples_leaf": [20, 40]}),
}


def make_pipeline(feature_set: str, model: str, mito_genes=None, pathways=None) -> tuple[Pipeline, dict]:
    est, grid = MODELS[model]
    steps = M.feature_steps(feature_set, mito_genes, pathways) + [("scale", StandardScaler()), ("model", clone(est))]
    return Pipeline(steps), grid


def fit_tuned(feature_set, model, X, y, mito_genes=None, pathways=None, inner_splits=3):
    pipe, grid = make_pipeline(feature_set, model, mito_genes, pathways)
    if not grid:
        return pipe.fit(X, y), {}
    gs = GridSearchCV(pipe, grid, scoring="neg_mean_absolute_error", n_jobs=-1,
                      cv=KFold(inner_splits, shuffle=True, random_state=C.RANDOM_STATE)).fit(X, y)
    return gs.best_estimator_, gs.best_params_


def nested_cv_predictions(X, y, brackets, groups, feature_set, model, mito_genes=None, pathways=None, n_splits=5):
    """Out-of-fold age predictions with tuning inside each outer fold. Folds stratified by bracket, grouped by donor."""
    pred = pd.Series(np.nan, index=X.index)
    params = []
    for tr, te in M.cv_splitter("classification", n_splits).split(X, brackets, groups):
        fitted, p = fit_tuned(feature_set, model, X.iloc[tr], y.iloc[tr], mito_genes, pathways)
        pred.iloc[te] = fitted.predict(X.iloc[te])
        params.append(p)
    return pred, params


def to_bracket(age_pred) -> np.ndarray:
    """Nearest bracket midpoint."""
    a = np.asarray(age_pred, float)[:, None]
    return MIDS[np.abs(a - MIDS[None, :]).argmin(axis=1)]


def age_metrics(y_true, y_pred) -> dict:
    y_true, y_pred = np.asarray(y_true, float), np.asarray(y_pred, float)
    b = to_bracket(y_pred)
    return {"mae_years": float(np.mean(np.abs(y_true - y_pred))),
            "spearman": float(spearmanr(y_true, y_pred)[0]),
            "bracket_exact": float(np.mean(b == y_true)),
            "bracket_within_one": float(np.mean(np.abs(b - y_true) <= 10.1))}


# ---------------------------------------------------------------- cross-lab robustness (notebook 10)
from sklearn.base import TransformerMixin  # noqa: E402
from sklearn.model_selection import cross_val_predict  # noqa: E402

from .features import ExpressionFilter, GeneSubset  # noqa: E402

MT_PREFIX = "MT-"


class RowNormalize(BaseEstimator, TransformerMixin):
    """Within-sample normalisation of the selected genes (no learning).

    'none'   - unchanged log2(TPM+1)
    'center' - subtract each sample's mean over the selected genes: relative levels inside the mitochondrial
               programme, insensitive to a lab- or library-wide shift in mitochondrial share
    'rank'   - each gene's percentile rank within the sample: also insensitive to non-linear scale differences
    """

    def __init__(self, kind: str = "none"):
        self.kind = kind

    def fit(self, X, y=None):
        return self

    def transform(self, X):
        X = X if isinstance(X, pd.DataFrame) else pd.DataFrame(X)
        if self.kind == "center":
            return X.sub(X.mean(axis=1), axis=0)
        if self.kind == "rank":
            return X.rank(axis=1, pct=True)
        return X


def mito_gene_set(mito_genes, nuclear_only: bool = False) -> list[str]:
    g = sorted(mito_genes)
    return [x for x in g if not x.upper().startswith(MT_PREFIX)] if nuclear_only else g


def variant_pipeline(genes, norm: str = "none", model: str = "ordinal_logistic") -> tuple[Pipeline, dict]:
    est, grid = MODELS[model]
    pipe = Pipeline([("filter", ExpressionFilter()), ("subset", GeneSubset(genes)), ("norm", RowNormalize(norm)),
                     ("scale", StandardScaler()), ("model", clone(est))])
    return pipe, grid


def fit_variant(genes, norm, X, y, model="ordinal_logistic", inner_splits=3):
    pipe, grid = variant_pipeline(genes, norm, model)
    gs = GridSearchCV(pipe, grid, scoring="neg_mean_absolute_error", n_jobs=-1,
                      cv=KFold(inner_splits, shuffle=True, random_state=C.RANDOM_STATE)).fit(X, y)
    return gs.best_estimator_, gs.best_params_


def nested_cv_variant(X, y, brackets, groups, genes, norm, model="ordinal_logistic", n_splits=5, correct_bias=False):
    """Out-of-fold predictions for a gene-set / normalisation variant.

    correct_bias=True returns (pred, corrected, residual). From the outer-training donors' own inner out-of-fold
    predictions a line pred = a + b * age is fitted; for the test fold:
      corrected = (pred - a) / b      inverts the compression (unbiased in age, but noise is multiplied by 1 / b)
      residual  = pred - (a + b * age) the "age gap" used in ageing-clock work: independent of age, noise not inflated
    """
    pred = pd.Series(np.nan, index=X.index)
    corr = pd.Series(np.nan, index=X.index)
    resid = pd.Series(np.nan, index=X.index)
    for tr, te in M.cv_splitter("classification", n_splits).split(X, brackets, groups):
        fitted, params = fit_variant(genes, norm, X.iloc[tr], y.iloc[tr], model)
        p_te = fitted.predict(X.iloc[te])
        pred.iloc[te] = p_te
        if correct_bias:
            inner = cross_val_predict(clone(fitted), X.iloc[tr], y.iloc[tr],
                                      cv=KFold(3, shuffle=True, random_state=C.RANDOM_STATE))
            b, a = np.polyfit(y.iloc[tr].values, inner, 1)          # inner_pred = a + b * age
            corr.iloc[te] = (p_te - a) / b if b > 1e-3 else p_te
            resid.iloc[te] = p_te - (a + b * y.iloc[te].values)
    return (pred, corr, resid) if correct_bias else pred


def bootstrap_paired(y, pred, base, groups, n_boot: int = 2000, seed: int = C.RANDOM_STATE) -> dict:
    """Donor-level bootstrap: MAE of pred, MAE of base, their difference (base - pred) and Spearman of pred."""
    y, pred, base = (np.asarray(v, float) for v in (y, pred, base))
    donors = pd.Index(groups).unique()
    idx_by_donor = pd.Series(np.arange(len(y))).groupby(np.asarray(groups)).apply(list)
    rng = np.random.default_rng(seed)
    gains, maes, rhos = [], [], []
    for _ in range(n_boot):
        pick = rng.choice(donors, len(donors), replace=True)
        ii = np.concatenate([idx_by_donor[d] for d in pick])
        e_p, e_b = np.abs(y[ii] - pred[ii]).mean(), np.abs(y[ii] - base[ii]).mean()
        maes.append(e_p); gains.append(e_b - e_p); rhos.append(spearmanr(y[ii], pred[ii])[0])
    q = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))  # noqa: E731
    return {"mae": float(np.abs(y - pred).mean()), "mae_ci": q(maes),
            "gain_vs_base": float(np.abs(y - base).mean() - np.abs(y - pred).mean()), "gain_ci": q(gains),
            "p_gain_le_0": float(np.mean(np.asarray(gains) <= 0)),
            "spearman": float(spearmanr(y, pred)[0]), "spearman_ci": q(rhos)}
