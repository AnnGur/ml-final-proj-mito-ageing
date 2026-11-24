"""Conformal prediction sets: coverage guarantee on exchangeable synthetic data, set shapes."""
import numpy as np

from mitoage import conformal as CP


def synthetic(n, K=6, seed=0, sharp=2.0):
    """Probabilities from a softmax around a noisy guess; the true bracket is drawn from those probabilities, so the
    model is calibrated only when sharp == 1 (sharp > 1 = overconfident)."""
    rng = np.random.default_rng(seed)
    centre = rng.uniform(0, K - 1, n)
    logits = -np.abs(np.arange(K)[None, :] - centre[:, None])
    true_p = np.exp(logits) / np.exp(logits).sum(1, keepdims=True)
    y = np.array([rng.choice(K, p=p) for p in true_p])
    model_p = np.exp(sharp * logits) / np.exp(sharp * logits).sum(1, keepdims=True)
    return model_p, y


def test_quantile_finite_sample():
    assert CP.conformal_quantile(np.arange(1, 11), 0.1) == 10
    assert CP.conformal_quantile(np.arange(1, 5), 0.1) == np.inf      # too few points for 90%


def test_split_conformal_reaches_target_coverage_even_when_model_is_overconfident():
    P_cal, y_cal = synthetic(2000, seed=1, sharp=3.0)
    P_te, y_te = synthetic(4000, seed=2, sharp=3.0)
    naive = CP.evaluate(CP.predict_sets(P_te, CP.calibrate(P_cal, y_cal, 0.1, "naive"), "naive"), y_te)
    assert naive["coverage"] < 0.85                                    # overconfident model under-covers
    for method in ["lac", "ordinal", "class"]:
        q = CP.calibrate(P_cal, y_cal, 0.1, method)
        ev = CP.evaluate(CP.predict_sets(P_te, q, method), y_te)
        assert 0.88 <= ev["coverage"] <= 0.93, (method, ev)


def test_ordinal_sets_are_contiguous_and_never_empty():
    P, y = synthetic(500, seed=3)
    q = CP.calibrate(P, y, 0.2, "ordinal")
    S = CP.predict_sets(P, q, "ordinal")
    assert S.sum(1).min() >= 1
    for row in S:
        idx = np.flatnonzero(row)
        assert np.all(np.diff(idx) == 1)
    labels = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]
    assert CP.describe_set(np.array([0, 1, 1, 0, 0, 0], bool), labels) == "30-49"
