"""Leakage-safe feature transformers: learned on training samples only, covariates handled separately."""
import numpy as np
import pandas as pd
import pytest

from mitoage import features as F


def expr(n=40, genes=("G1", "G2", "G3", "LOW"), seed=0):
    rng = np.random.default_rng(seed)
    X = pd.DataFrame(rng.normal(5, 1, (n, len(genes))), columns=list(genes), index=[f"s{i}" for i in range(n)])
    X["LOW"] = 0.0                                   # never expressed
    return X


def test_expression_filter_drops_unexpressed_and_ignores_covariates():
    X = expr()
    X["cov__rin"] = 7.0
    f = F.ExpressionFilter(min_expr=1, min_frac=0.2).fit(X)
    assert f.genes_ == ["G1", "G2", "G3"]
    assert list(f.transform(X).columns) == ["G1", "G2", "G3"]


def test_expression_filter_learns_from_training_rows_only():
    X = expr()
    X.loc[X.index[:10], "LOW"] = 5.0                 # expressed only in the first 10 samples (25%)
    assert "LOW" in F.ExpressionFilter(min_frac=0.2).fit(X).genes_
    assert "LOW" not in F.ExpressionFilter(min_frac=0.2).fit(X.iloc[10:]).genes_


def test_gene_subset_keeps_only_requested_genes_and_errors_when_none():
    X = expr()
    assert F.GeneSubset(["G2", "MISSING"]).fit(X).genes_ == ["G2"]
    with pytest.raises(ValueError):
        F.GeneSubset(["NOPE"]).fit(X)


def test_pathway_scorer_uses_training_statistics():
    X = expr(genes=("A", "B", "C", "D", "E", "LOW"))
    pw = {"P1": {"A", "B", "C", "D", "E"}, "TOO_SMALL": {"A"}}
    sc = F.PathwayScorer(pw, min_genes=3).fit(X)
    assert list(sc.members_) == ["P1"]
    out = sc.transform(X)
    assert np.isclose(out["P1"].mean(), 0, atol=1e-9)          # training data centred by training means
    shifted = sc.transform(X + 10)                               # new data: training means are NOT re-learned
    assert np.allclose(shifted["P1"] - out["P1"], (10 / sc.std_).mean())   # shift / training SD, per gene


def test_add_covariates_and_with_covariates_encoding():
    X = expr()
    meta = pd.DataFrame({"rin": np.r_[np.full(39, 7.0), np.nan], "ischemic_min": 300.0,
                         "sex": ["male", "female"] * 20, "hardy": ["ventilator"] * 30 + [None] * 10}, index=X.index)
    Xc = F.add_covariates(X, meta)
    assert {"cov__rin", "cov__ischemic_min", "cov__sex", "cov__hardy"} <= set(Xc.columns)
    assert (Xc["cov__hardy"] == "missing").sum() == 10
    wc = F.WithCovariates([("filter", F.ExpressionFilter())]).fit(Xc)
    out = wc.transform(Xc)
    assert out.isna().sum().sum() == 0                              # numeric NaN imputed with the training median
    assert "cov__sex=male" in out.columns and "cov__sex=female" not in out.columns   # first level dropped
    assert {"G1", "G2", "G3"} <= set(out.columns) and "LOW" not in out.columns
