"""Reusable GTEx age-group scorer: fit once on GTEx, save, and score new bulk RNA-seq samples.

Typical use
-----------
>>> from mitoage import scoring
>>> scorer = scoring.load_scorer("models/gtex_muscle_skeletal_mito_genes.joblib")
>>> out = scoring.score_samples(tpm, scorer)          # tpm: samples x gene symbols, TPM or log2(TPM+1)
>>> out[["score", "p_old"]]

What the score means
--------------------
A GTEx-trained classifier of young (20-39) vs old (60-79) donors. ``score`` is the decision value (higher = more
like old GTEx donors); use it to *rank* samples or compare groups (AUC, correlation with age). ``p_old`` is the
model's probability under GTEx conditions; across labs it is not calibrated, so do not read it as an individual's
probability of being old.

Validated only for skeletal muscle (GTEx gastrocnemius -> living vastus lateralis, GSE97084 and GSE164471). It
separates age groups; it does not estimate an individual's age and did not detect training-induced change.
"""
from __future__ import annotations

from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.model_selection import GridSearchCV, StratifiedKFold

from . import config as C, io, labels, modeling as M

MODELS_DIR = C.ROOT / "models"


def fit_scorer(tissue: str = "muscle_skeletal", feature_set: str = "mito_genes", family: str = "logreg") -> dict:
    """Fit on all GTEx young/old donors of `tissue` (3-fold grid search on ROC AUC, as notebook 07).

    Returns a scorer dict: the fitted pipeline plus what is needed to apply it to new data.
    """
    pathways, mito_genes = io.load_mito_pathways(), io.load_mitocarta_genes()
    X, meta = io.build_dataset(tissue)
    y = labels.age_binary(meta)
    keep = y.notna()
    X, y = X[keep], y[keep].astype(int)
    base, grid = M.TUNING_GRIDS[family]
    gs = GridSearchCV(M.make_pipeline(feature_set, base, mito_genes=mito_genes, pathways=pathways), grid,
                      scoring="roc_auc", cv=StratifiedKFold(3, shuffle=True, random_state=C.RANDOM_STATE),
                      n_jobs=-1).fit(X, y)
    pipe = gs.best_estimator_
    genes = list(pipe[0].genes_)                       # genes kept by the expression filter = model input
    return {
        "pipeline": pipe,
        "genes": genes,
        "gene_means": X[genes].mean().astype("float32"),   # neutral fill for genes missing in new data
        "tissue": tissue, "feature_set": feature_set, "family": family,
        "params": gs.best_params_, "cv_auc_inner": float(gs.best_score_),
        "n_young": int((y == 0).sum()), "n_old": int((y == 1).sum()),
        "scale": "log2(TPM+1), gene symbols", "classes": {"0": "young 20-39", "1": "old 60-79"},
    }


def save_scorer(scorer: dict, path=None) -> Path:
    path = Path(path or MODELS_DIR / f"gtex_{scorer['tissue']}_{scorer['feature_set']}.joblib")
    path.parent.mkdir(parents=True, exist_ok=True)
    joblib.dump(scorer, path, compress=3)
    return path


def load_scorer(path) -> dict:
    return joblib.load(path)


def to_log_tpm(expr: pd.DataFrame) -> pd.DataFrame:
    """Accept TPM or log2(TPM+1); return log2(TPM+1). Upper-cases gene symbols and sums duplicates."""
    expr = expr.T.groupby(expr.columns.astype(str).str.upper()).sum().T
    if np.nanmax(expr.values) > 50:                    # log2(TPM+1) never exceeds ~20
        expr = np.log2(expr.clip(lower=0) + 1)
    return expr


def prepare(expr: pd.DataFrame, scorer: dict) -> tuple[pd.DataFrame, dict]:
    """Align new data to the model's genes; missing genes get the GTEx mean (neutral). Returns (X, coverage)."""
    X = to_log_tpm(expr)
    genes = scorer["genes"]
    gtex_upper = pd.Index(genes).str.upper()
    X = X.reindex(columns=gtex_upper)
    X.columns = genes
    missing = X.columns[X.isna().all()]
    X = X.fillna(scorer["gene_means"])
    cov = {"model_genes": len(genes), "missing": len(missing), "coverage": 1 - len(missing) / len(genes)}
    return X.astype("float32"), cov


def score_samples(expr: pd.DataFrame, scorer: dict, restandardise: bool = False,
                  min_coverage: float = 0.8) -> pd.DataFrame:
    """Score samples (rows) of a TPM or log2(TPM+1) matrix with gene-symbol columns.

    restandardise=True z-scores model features within this cohort (label-free alignment to a new lab). Only
    use it for a cohort with a mix of ages and >= ~20 samples: it removes any shift common to all samples, so in
    an all-old or all-young cohort it would remove the signal itself.
    """
    X, cov = prepare(expr, scorer)
    if cov["coverage"] < min_coverage:
        raise ValueError(f"only {cov['coverage']:.0%} of model genes found; check gene symbols / species")
    pipe = scorer["pipeline"]
    if restandardise:
        F = np.asarray(pipe[:-2].transform(X), float)      # features before the final scaler + model
        sd = F.std(0)
        Z = (F - F.mean(0)) / np.where(sd > 0, sd, 1)
        score = pipe[-1].decision_function(Z)
        p = pipe[-1].predict_proba(Z)[:, 1]
    else:
        score = M.continuous_score(pipe, X)
        p = pipe.predict_proba(X)[:, 1]
    out = pd.DataFrame({"score": score, "p_old": p}, index=X.index)
    out.attrs.update(cov)
    return out
