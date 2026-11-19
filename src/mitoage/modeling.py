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
from .features import ExpressionFilter, GeneSubset, PathwayScorer, WithCovariates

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
    "huber_robust":     ("L3", True,  lambda: HuberRegressor(alpha=1.0, max_iter=2000)),  # pathways only
    # alpha=0.1 zeroed every coefficient (intercept-only median); 0.005 keeps a sparse model
    "quantile_median":  ("L3", True,  lambda: QuantileRegressor(quantile=0.5, alpha=0.005, solver="highs")),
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
                     "gaussian_process", "gam_splines", "huber_robust", "logreg_elasticnet",
                     "hist_gbm"}  # hist_gbm: ~10 min/fold on all genes, same AUC as lightgbm
# Unpenalised / weakly penalised models that are ill-posed when features ~ samples (MitoCarta genes ~ 1000)
PATHWAYS_ONLY = {"linear_ols", "huber_robust"}

FEATURE_SETS = ("all_genes", "mito_genes", "pathways")


def model_table(task: str = "classification") -> pd.DataFrame:
    reg = CLASSIFIERS if task == "classification" else REGRESSORS
    return pd.DataFrame([(k, v[0], v[1], k in SLOW_ON_ALL_GENES, k in PATHWAYS_ONLY) for k, v in reg.items()],
                        columns=["model", "lecture", "needs_scaling", "skip_on_all_genes", "pathways_only"])


# ============================================================ pipelines
def feature_steps(feature_set: str, mito_genes=None, pathways=None, min_expr=1.0, min_frac=0.2):
    """Expression feature steps. feature_set 'covariates' = no expression features.

    A '+cov' suffix (e.g. 'pathways+cov') appends sex, death type, RIN and ischemic time
    (needs X built with features.add_covariates).
    """
    if feature_set.endswith("+cov") or feature_set == "covariates":
        base = feature_set[:-4] if feature_set.endswith("+cov") else None
        inner = feature_steps(base, mito_genes, pathways, min_expr, min_frac) if base else None
        return [("features", WithCovariates(inner))]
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
            if fs.startswith("all_genes") and m in SLOW_ON_ALL_GENES:
                continue
            if m in PATHWAYS_ONLY and not fs.startswith("pathways"):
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
    if out.empty:
        return out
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


# ============================================================ nested tuning
# Grids are for the 'model' step of make_pipeline. lightgbm is skipped on all genes (too slow).
TUNING_GRIDS = {
    "logreg": ("logreg_l2", [{"model__C": [0.001, 0.01, 0.1, 1.0]},
                             {"model__penalty": ["l1"], "model__solver": ["liblinear"], "model__C": [0.01, 0.1, 1.0]}]),
    "svm_linear": ("svm_linear", {"model__C": [0.0003, 0.003, 0.03, 0.3]}),
    "svm_rbf": ("svm_rbf", {"model__C": [0.3, 1.0, 3.0, 10.0]}),
    "lightgbm": ("lightgbm", {"model__num_leaves": [7, 15], "model__learning_rate": [0.05, 0.1],
                              "model__min_child_samples": [10, 30], "model__n_estimators": [300]}),
}


def nested_cv(X, y, groups, feature_set: str, family: str, mito_genes=None, pathways=None,
              n_outer: int = 5, n_inner: int = 3) -> dict:
    """Nested CV: inner GridSearchCV (ROC AUC) picks hyperparameters, then a decision threshold is tuned
    for balanced accuracy on inner CV predictions; the outer donor-grouped folds score both.

    Returns mean/sd outer AUC, balanced accuracy at the default threshold and at the tuned threshold,
    and the chosen parameters per outer fold.
    """
    from sklearn.metrics import balanced_accuracy_score, roc_auc_score
    from sklearn.model_selection import GridSearchCV, StratifiedKFold, TunedThresholdClassifierCV
    base, grid = TUNING_GRIDS[family]
    outer = list(cv_splitter("classification", n_outer).split(X, y, groups))
    inner = StratifiedKFold(n_inner, shuffle=True, random_state=RS)   # one sample per donor within a tissue
    auc, bal_default, bal_tuned, params, thresholds = [], [], [], [], []
    for tr, te in outer:
        pipe = make_pipeline(feature_set, base, mito_genes=mito_genes, pathways=pathways)
        gs = GridSearchCV(pipe, grid, scoring="roc_auc", cv=inner, n_jobs=-1, refit=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gs.fit(X.iloc[tr], y.iloc[tr])
            tt = TunedThresholdClassifierCV(clone(gs.best_estimator_), scoring="balanced_accuracy", cv=inner,
                                            random_state=RS).fit(X.iloc[tr], y.iloc[tr])
        s = continuous_score(gs.best_estimator_, X.iloc[te])
        auc.append(roc_auc_score(y.iloc[te], s))
        bal_default.append(balanced_accuracy_score(y.iloc[te], gs.best_estimator_.predict(X.iloc[te])))
        bal_tuned.append(balanced_accuracy_score(y.iloc[te], tt.predict(X.iloc[te])))
        params.append({k.replace("model__", ""): v for k, v in gs.best_params_.items()})
        thresholds.append(float(tt.best_threshold_))
    return {"feature_set": feature_set, "family": family,
            "auc_mean": np.mean(auc), "auc_sd": np.std(auc),
            "bal_acc_default": np.mean(bal_default), "bal_acc_tuned_threshold": np.mean(bal_tuned),
            "params": params, "thresholds": thresholds}


# ============================================================ uncertainty
def continuous_score(fitted: Pipeline, X) -> np.ndarray:
    """Ranking score for ROC AUC (decision_function if available, else P(class 1))."""
    if hasattr(fitted, "decision_function"):
        return np.asarray(fitted.decision_function(X))
    return fitted.predict_proba(X)[:, 1]


def bootstrap_auc(y_true, score, n_boot: int = 2000, seed: int = RS) -> tuple[float, float, float]:
    """ROC AUC with a percentile bootstrap 95% CI over test donors (stratified by class)."""
    from sklearn.metrics import roc_auc_score
    y_true, score = np.asarray(y_true), np.asarray(score)
    rng = np.random.default_rng(seed)
    pos, neg = np.flatnonzero(y_true == 1), np.flatnonzero(y_true == 0)
    aucs = np.empty(n_boot)
    for b in range(n_boot):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        aucs[b] = roc_auc_score(y_true[idx], score[idx])
    return roc_auc_score(y_true, score), *np.percentile(aucs, [2.5, 97.5])


def paired_fold_gain(X, y, groups, base_fs: str, added_fs: str, model: str = "logreg_l2",
                     mito_genes=None, pathways=None, n_splits=5) -> pd.DataFrame:
    """Per-fold ROC AUC of base_fs vs added_fs on IDENTICAL donor-grouped folds (paired comparison)."""
    from sklearn.metrics import roc_auc_score
    folds = list(cv_splitter("classification", n_splits).split(X, y, groups))
    rows = []
    for k, (tr, te) in enumerate(folds):
        row = {"fold": k}
        for fs in (base_fs, added_fs):
            p = make_pipeline(fs, model, mito_genes=mito_genes, pathways=pathways).fit(X.iloc[tr], y.iloc[tr])
            row[fs] = roc_auc_score(y.iloc[te], continuous_score(p, X.iloc[te]))
        rows.append(row)
    out = pd.DataFrame(rows)
    out["gain"] = out[added_fs] - out[base_fs]
    return out


def coef_stability(X, y, feature_set="pathways", model="logreg_l2", n_boot: int = 100,
                   mito_genes=None, pathways=None, seed: int = RS) -> pd.DataFrame:
    """Refit a linear model on bootstrap resamples of donors; summarise standardized coefficients.

    sign_agreement = share of resamples where the coefficient has the same sign as its median.
    Positive coefficient = higher score in OLD donors.
    """
    rng = np.random.default_rng(seed)
    coefs = []
    for _ in range(n_boot):
        idx = rng.choice(len(y), len(y))
        if pd.Series(y.iloc[idx]).nunique() < 2:
            continue
        p = make_pipeline(feature_set, model, mito_genes=mito_genes, pathways=pathways).fit(X.iloc[idx], y.iloc[idx])
        names = p[:-1].get_feature_names_out()
        coefs.append(pd.Series(np.ravel(p[-1].coef_), index=names))
    C_ = pd.concat(coefs, axis=1)
    med = C_.median(axis=1)
    return (pd.DataFrame({"coef_median": med,
                          "ci_low": C_.quantile(0.025, axis=1), "ci_high": C_.quantile(0.975, axis=1),
                          "sign_agreement": (np.sign(C_).eq(np.sign(med), axis=0)).mean(axis=1),
                          "n_boot": C_.notna().sum(axis=1)})
            .sort_values("coef_median", key=np.abs, ascending=False))
