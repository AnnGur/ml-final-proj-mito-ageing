"""Model helpers: donor-grouped splits, ordinal age model, metrics, bootstrap, association tests, scorer input."""
import numpy as np
import pandas as pd

from mitoage import mitoclock as MC, modeling as M, scoring, stats


def test_holdout_and_cv_never_split_a_donor():
    rng = np.random.default_rng(0)
    donors = pd.Series(np.repeat([f"D{i}" for i in range(50)], 2))   # two samples per donor
    y = pd.Series(np.repeat(rng.integers(0, 2, 50), 2))
    tr, te = M.holdout_split(y, donors)
    assert not set(donors[tr]) & set(donors[te])
    for a, b in M.cv_splitter("classification", 5).split(np.zeros(len(y)), y, donors):
        assert not set(donors.iloc[a]) & set(donors.iloc[b])


def synthetic_ages(n=600, p=30, seed=0):
    rng = np.random.default_rng(seed)
    mids = MC.MIDS
    y = rng.choice(mids, n)
    X = rng.normal(0, 1, (n, p))
    X[:, 0] += (y - y.mean()) / 10                 # one informative feature
    return pd.DataFrame(X), pd.Series(y)


def test_ordinal_logistic_probabilities_and_order():
    X, y = synthetic_ages()
    m = MC.OrdinalLogistic(C=1.0).fit(X, y)
    cum = m.cumulative(X)
    assert (np.diff(cum, axis=1) <= 1e-12).all()                    # P(age > boundary) non-increasing
    prob = m.predict_proba(X)
    assert np.allclose(prob.sum(axis=1), 1) and (prob >= 0).all()
    pred = m.predict(X)
    assert pred.min() >= MC.MIDS.min() and pred.max() <= MC.MIDS.max()
    from scipy.stats import spearmanr
    assert spearmanr(pred, y)[0] > 0.5                              # recovers the age ordering
    assert m.coef_mean()[0] > 0 and abs(m.coef_mean()[1:]).max() < m.coef_mean()[0]


def test_age_metrics_and_brackets():
    y = np.array([24.5, 44.5, 74.5])
    met = MC.age_metrics(y, y)
    assert met["mae_years"] == 0 and met["bracket_exact"] == 1 and met["bracket_within_one"] == 1
    assert list(MC.to_bracket([20, 50, 90])) == [24.5, 54.5, 74.5]


def test_bootstrap_paired_detects_a_real_gain():
    rng = np.random.default_rng(1)
    y = rng.choice(MC.MIDS, 300)
    good, bad = y + rng.normal(0, 3, 300), np.full(300, np.median(y))
    out = MC.bootstrap_paired(y, good, bad, [f"D{i}" for i in range(300)], n_boot=300)
    assert out["gain_vs_base"] > 0 and out["gain_ci"][0] > 0 and out["p_gain_le_0"] == 0


def test_row_normalize():
    X = pd.DataFrame([[1.0, 2.0, 3.0], [11.0, 12.0, 13.0]])
    c = MC.RowNormalize("center").transform(X)
    assert np.allclose(c.values[0], c.values[1])                    # a constant shift disappears
    r = MC.RowNormalize("rank").transform(X)
    assert np.allclose(r.values[0], [1 / 3, 2 / 3, 1])


def test_multilevel_categorical_uses_joint_test():
    rng = np.random.default_rng(2)
    n = 400
    meta = pd.DataFrame({"hardy": rng.choice(["fast_natural", "intermediate", "slow", "ventilator"], n),
                         "age_mid": rng.choice(MC.MIDS, n), "sex": rng.choice(["male", "female"], n),
                         "rin": rng.normal(7, 1, n), "ischemic_min": rng.normal(500, 100, n)})
    scores = pd.DataFrame({"P": rng.normal(0, 1, n) + (meta["hardy"] == "ventilator") * 1.0})
    tab = stats.pathway_associations(scores, meta, term="C(hardy)")
    assert "joint F" in tab["term"].iloc[0] and "ventilator" in tab["term"].iloc[0]
    assert tab["p"].iloc[0] < 1e-6


def test_scorer_input_detects_scale_and_reports_coverage():
    tpm = pd.DataFrame({"g1": [100.0, 3.0], "G2": [0.0, 1000.0]}, index=["a", "b"])
    log = scoring.to_log_tpm(tpm)
    assert list(log.columns) == ["G1", "G2"] and np.isclose(log.loc["b", "G2"], np.log2(1001))
    assert np.allclose(scoring.to_log_tpm(log), log)               # already log scale: unchanged
    scorer = {"genes": ["G1", "G2", "G3"], "gene_means": pd.Series({"G1": 1.0, "G2": 2.0, "G3": 3.0})}
    X, cov = scoring.prepare(tpm, scorer)
    assert cov["missing"] == 1 and np.isclose(cov["coverage"], 2 / 3) and (X["G3"] == 3.0).all()
