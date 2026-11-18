"""Model zoo (all course models that fit tabular expression data), pipelines and CV.

Every learned step (gene filter, pathway z-scores, scaling, PCA, the model) lives
inside one sklearn Pipeline, so cross-validation refits it on each training fold.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.dummy import DummyClassifier, DummyRegressor
from sklearn.ensemble import (BaggingClassifier, BaggingRegressor, GradientBoostingClassifier,
                              GradientBoostingRegressor, HistGradientBoostingClassifier,
                              HistGradientBoostingRegressor, RandomForestClassifier,
                              RandomForestRegressor, StackingClassifier)
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, WhiteKernel, ConstantKernel
from sklearn.inspection import permutation_importance
from sklearn.linear_model import (ElasticNet, HuberRegressor, Lasso, LinearRegression,
                                  LogisticRegression, QuantileRegressor, Ridge)
from sklearn.model_selection import StratifiedGroupKFold, GroupKFold, cross_validate
from sklearn.neighbors import KNeighborsClassifier, KNeighborsRegressor
from sklearn.neural_network import MLPClassifier, MLPRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import SplineTransformer, StandardScaler
from sklearn.svm import SVC, SVR
from sklearn.tree import DecisionTreeClassifier, DecisionTreeRegressor

from . import config as C
from .features import ExpressionFilter, GeneSubset, PathwayScorer

RS = C.RANDOM_STATE

try:
    from xgboost import XGBClassifier, XGBRegressor
except Exception:  # optional: pip install ".[boost]"
    XGBClassifier = XGBRegressor = None
try:
    from lightgbm import LGBMClassifier, LGBMRegressor
except Exception:
    LGBMClassifier = LGBMRegressor = None


# ============================================================ model registries
# Each entry: (lecture, needs_scaling, factory). Factories return a fresh estimator.

def _logreg(**kw):
    return LogisticRegression(class_weight="balanced", max_iter=5000, **kw)


CLASSIFIERS = {
    # baseline
    "dummy_majority":   ("baseline", False, lambda: DummyClassifier(strategy="most_frequent")),
    # L2-L3: linear / logistic models with regularization
    "logreg_l2":        ("L3", True,  lambda: _logreg(C=0.1)),
    "logreg_l1":        ("L3", True,  lambda: _logreg(C=0.1, penalty="l1", solver="liblinear")),
    "logreg_elasticnet":("L3", True,  lambda: _logreg(C=0.1, penalty="elasticnet", solver="saga", l1_ratio=0.5)),
    # L4: dimensionality reduction + geometric models
    "pca_logreg":       ("L4", True,  lambda: Pipeline([("pca", PCA(n_components=0.9, random_state=RS)),
                                                         ("clf", _logreg(C=1.0))])),
    "knn":              ("L4", True,  lambda: KNeighborsClassifier(n_neighbors=15, weights="distance")),
    "svm_linear":       ("L4", True,  lambda: SVC(kernel="linear", C=0.1, class_weight="balanced", random_state=RS)),
    "svm_poly":         ("L4", True,  lambda: SVC(kernel="poly", degree=2, C=1.0, class_weight="balanced", random_state=RS)),
    "svm_rbf":          ("L4", True,  lambda: SVC(kernel="rbf", C=1.0, gamma="scale", class_weight="balanced", random_state=RS)),
    # L5: trees and ensembles
    "decision_tree":    ("L5", False, lambda: DecisionTreeClassifier(max_depth=4, min_samples_leaf=10,
                                                                     class_weight="balanced", random_state=RS)),
    "bagging_trees":    ("L5", False, lambda: BaggingClassifier(DecisionTreeClassifier(class_weight="balanced"),
                                                                n_estimators=300, n_jobs=-1, random_state=RS)),
    "random_forest":    ("L5", False, lambda: RandomForestClassifier(n_estimators=500, max_features="sqrt",
                                                                     min_samples_leaf=3, class_weight="balanced",
                                                                     n_jobs=-1, random_state=RS)),
    "gradient_boosting":("L5", False, lambda: GradientBoostingClassifier(n_estimators=300, learning_rate=0.05,
                                                                         max_depth=2, subsample=0.8, random_state=RS)),
    "hist_gbm":         ("L5", False, lambda: HistGradientBoostingClassifier(learning_rate=0.05, max_depth=3,
                                                                             class_weight="balanced", random_state=RS)),
    # L6: neural network
    "mlp":              ("L6", True,  lambda: MLPClassifier(hidden_layer_sizes=(64,), alpha=1e-2, max_iter=2000,
                                                            early_stopping=True, random_state=RS)),
    # L5 bonus: stacking with out-of-fold base predictions (sklearn does this internally with cv=5)
    "stacking":         ("L5", True,  lambda: StackingClassifier(
        estimators=[("lr", _logreg(C=0.1)),
                    ("svm", SVC(kernel="rbf", class_weight="balanced", probability=True, random_state=RS)),
                    ("rf", RandomForestClassifier(n_estimators=300, class_weight="balanced", n_jobs=-1, random_state=RS))],
        final_estimator=LogisticRegression(max_iter=2000), cv=5, n_jobs=-1)),
}
if XGBClassifier is not None:
    CLASSIFIERS["xgboost"] = ("L5", False, lambda: XGBClassifier(
        n_estimators=400, learning_rate=0.05, max_depth=3, subsample=0.8, colsample_bytree=0.5,
        eval_metric="logloss", n_jobs=-1, random_state=RS))
if LGBMClassifier is not None:
    CLASSIFIERS["lightgbm"] = ("L5", False, lambda: LGBMClassifier(
        n_estimators=400, learning_rate=0.05, num_leaves=15, min_child_samples=10,
        subsample=0.8, subsample_freq=1, colsample_bytree=0.5, class_weight="balanced",
        verbose=-1, random_state=RS))


def _gam_like():
    """Additive spline model (GAM-style): one smooth spline basis per feature + ridge."""
    return Pipeline([("splines", SplineTransformer(n_knots=5, degree=3)), ("ridge", Ridge(alpha=10.0))])


def _gp():
    kernel = ConstantKernel(1.0) * RBF(length_scale=10.0) + WhiteKernel(1.0)
    return GaussianProcessRegressor(kernel=kernel, normalize_y=True, random_state=RS)


# Secondary task: regression on age-bracket midpoint (ordinal check)
REGRESSORS = {
    "dummy_mean":       ("baseline", False, lambda: DummyRegressor()),
    "linear_ols":       ("L2", True,  lambda: LinearRegression()),           # pathway features only (p << n)
    "ridge":            ("L2", True,  lambda: Ridge(alpha=10.0)),
    "lasso":            ("L2", True,  lambda: Lasso(alpha=0.1, max_iter=20000)),
    "elastic_net":      ("L2", True,  lambda: ElasticNet(alpha=0.1, l1_ratio=0.5, max_iter=20000)),
    "huber_robust":     ("L3", True,  lambda: HuberRegressor(alpha=1.0, max_iter=2000)),
    "quantile_median":  ("L3", True,  lambda: QuantileRegressor(quantile=0.5, alpha=0.1, solver="highs")),
    "pls":              ("L3", True,  lambda: PLSRegression(n_components=5)),
    "pcr":              ("L3", True,  lambda: Pipeline([("pca", PCA(n_components=0.9, random_state=RS)),
                                                        ("ols", LinearRegression())])),
    "gam_splines":      ("L3", True,  _gam_like),
    "gaussian_process": ("L3", True,  _gp),
    "knn":              ("L4", True,  lambda: KNeighborsRegressor(n_neighbors=15, weights="distance")),
    "svr_rbf":          ("L4", True,  lambda: SVR(kernel="rbf", C=10.0, epsilon=1.0)),
    "decision_tree":    ("L5", False, lambda: DecisionTreeRegressor(max_depth=4, min_samples_leaf=10, random_state=RS)),
    "bagging_trees":    ("L5", False, lambda: BaggingRegressor(DecisionTreeRegressor(), n_estimators=300,
                                                               n_jobs=-1, random_state=RS)),
    "random_forest":    ("L5", False, lambda: RandomForestRegressor(n_estimators=500, min_samples_leaf=3,
                                                                    n_jobs=-1, random_state=RS)),
    "gradient_boosting":("L5", False, lambda: GradientBoostingRegressor(n_estimators=300, learning_rate=0.05,
                                                                        max_depth=2, subsample=0.8, random_state=RS)),
    "hist_gbm":         ("L5", False, lambda: HistGradientBoostingRegressor(learning_rate=0.05, max_depth=3,
                                                                            random_state=RS)),
    "mlp":              ("L6", True,  lambda: MLPRegressor(hidden_layer_sizes=(64,), alpha=1e-2, max_iter=3000,
                                                           early_stopping=True, random_state=RS)),
}
if XGBRegressor is not None:
    REGRESSORS["xgboost"] = ("L5", False, lambda: XGBRegressor(
        n_estimators=400, learning_rate=0.05, max_depth=3, subsample=0.8, colsample_bytree=0.5,
        n_jobs=-1, random_state=RS))
if LGBMRegressor is not None:
    REGRESSORS["lightgbm"] = ("L5", False, lambda: LGBMRegressor(
        n_estimators=400, learning_rate=0.05, num_leaves=15, min_child_samples=10,
        subsample=0.8, subsample_freq=1, colsample_bytree=0.5, verbose=-1, random_state=RS))

# Models too slow or ill-posed on ~15k genes: run them on mito_genes / pathways only
SLOW_ON_ALL_GENES = {"svm_poly", "gradient_boosting", "stacking", "linear_ols", "quantile_median",
                     "gaussian_process", "gam_splines", "huber_robust", "logreg_elasticnet"}

FEATURE_SETS = ("all_genes", "mito_genes", "pathways")


def model_table(task: str = "classification") -> pd.DataFrame:
    reg = CLASSIFIERS if task == "classification" else REGRESSORS
    return pd.DataFrame([(k, v[0], v[1], k in SLOW_ON_ALL_GENES) for k, v in reg.items()],
                        columns=["model", "lecture", "needs_scaling", "skip_on_all_genes"])


# ============================================================ pipelines
def feature_steps(feature_set: str, mito_genes=None, pathways=None, min_expr=1.0, min_frac=0.2):
    steps = [("filter", ExpressionFilter(min_expr=min_expr, min_frac=min_frac))]
    if feature_set == "all_genes":
        pass
    elif feature_set == "mito_genes":
        steps.append(("mito", GeneSubset(sorted(mito_genes))))
    elif feature_set == "pathways":
        steps.append(("pathways", PathwayScorer(pathways)))
    else:
        raise ValueError(f"feature_set must be one of {FEATURE_SETS}")
    return steps


def make_pipeline(feature_set: str, model: str, task: str = "classification",
                  mito_genes=None, pathways=None, **filter_kw) -> Pipeline:
    reg = CLASSIFIERS if task == "classification" else REGRESSORS
    _, needs_scaling, factory = reg[model]
    steps = feature_steps(feature_set, mito_genes, pathways, **filter_kw)
    if needs_scaling:
        steps.append(("scale", StandardScaler()))
    steps.append(("model", factory()))
    return Pipeline(steps)


# ============================================================ splits
def holdout_split(y: pd.Series, groups: pd.Series, test_frac: float = 0.2, stratify: bool = True):
    """Donor-level hold-out: returns (train_index, test_index) labels. Use once at the end."""
    n_splits = int(round(1 / test_frac))
    if stratify:
        splitter = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=RS)
        tr, te = next(splitter.split(np.zeros(len(y)), y, groups))
    else:
        tr, te = next(GroupKFold(n_splits=n_splits).split(np.zeros(len(y)), y, groups))
    return y.index[tr], y.index[te]


def cv_splitter(task: str = "classification", n_splits: int = 5):
    if task == "classification":
        return StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=RS)
    return GroupKFold(n_splits=n_splits)


SCORING = {
    "binary": {"roc_auc": "roc_auc", "balanced_accuracy": "balanced_accuracy", "f1_macro": "f1_macro"},
    "multiclass": {"balanced_accuracy": "balanced_accuracy", "f1_macro": "f1_macro",
                   "roc_auc_ovr": "roc_auc_ovr_weighted"},
    "regression": {"mae": "neg_mean_absolute_error", "r2": "r2"},
}


# ============================================================ model comparison
def compare_models(X, y, groups, feature_sets=FEATURE_SETS, models=None, task="classification",
                   mito_genes=None, pathways=None, n_splits=5, verbose=True) -> pd.DataFrame:
    """Cross-validate every (feature set x model) with the SAME donor-grouped folds."""
    reg = CLASSIFIERS if task == "classification" else REGRESSORS
    models = models or list(reg)
    if task == "classification":
        kind = "binary" if pd.Series(y).nunique() == 2 else "multiclass"
    else:
        kind = "regression"
    scoring = SCORING[kind]
    cv = cv_splitter(task, n_splits)
    folds = list(cv.split(X, y, groups))
    rows = []
    for fs in feature_sets:
        for m in models:
            if fs == "all_genes" and m in SLOW_ON_ALL_GENES:
                continue
            pipe = make_pipeline(fs, m, task, mito_genes, pathways)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    res = cross_validate(pipe, X, y, cv=folds, scoring=scoring, n_jobs=1, error_score="raise")
                except Exception as exc:
                    if verbose:
                        print(f"  {fs:>10} | {m:<18} FAILED: {exc}")
                    continue
            row = {"feature_set": fs, "model": m, "lecture": reg[m][0],
                   "fit_time_s": res["fit_time"].mean()}
            for name in scoring:
                vals = res[f"test_{name}"]
                if name == "mae":
                    vals = -vals
                row[f"{name}_mean"], row[f"{name}_sd"] = vals.mean(), vals.std()
            rows.append(row)
            if verbose:
                key = list(scoring)[0]
                print(f"  {fs:>10} | {m:<18} {key}={row[f'{key}_mean']:.3f} ± {row[f'{key}_sd']:.3f}")
    out = pd.DataFrame(rows)
    sort_key = f"{list(scoring)[0]}_mean"
    return out.sort_values(sort_key, ascending=(kind == "regression")).reset_index(drop=True)


# ============================================================ interpretation
def transformed_importance(fitted: Pipeline, X_test, y_test, scoring="roc_auc", n_repeats=30) -> pd.DataFrame:
    """Permutation importance of the MODEL's inputs (genes or pathway scores) on held-out data.

    Permutes features after the fitted preprocessing, so with feature_set='pathways'
    the importances are per pathway, not per gene.
    """
    prep, model = fitted[:-1], fitted[-1]
    Xt = prep.transform(X_test)
    names = list(Xt.columns) if hasattr(Xt, "columns") else list(prep.get_feature_names_out())
    r = permutation_importance(model, np.asarray(Xt), y_test, scoring=scoring,
                               n_repeats=n_repeats, random_state=RS, n_jobs=-1)
    return (pd.DataFrame({"feature": names, "importance": r.importances_mean, "sd": r.importances_std})
            .sort_values("importance", ascending=False).reset_index(drop=True))


def fit_on(pipe: Pipeline, X, y):
    return clone(pipe).fit(X, y)
