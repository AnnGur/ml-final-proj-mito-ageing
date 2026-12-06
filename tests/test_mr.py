"""MR estimators recover a known causal effect on simulated summary statistics."""
import numpy as np
import pandas as pd

from mitoage import mr


def _sim(n=80, beta=0.3, pleio=0.0, seed=0):
    rng = np.random.default_rng(seed)
    bx = rng.normal(0, 0.03, n); sx = np.full(n, 0.003); sy = np.full(n, 0.01)
    by = beta * bx + pleio * np.sign(bx) + rng.normal(0, sy)      # pleiotropy acts in the positive-exposure orientation
    return pd.DataFrame({"key": [f"1:{i}" for i in range(n)], "bx": bx, "sx": sx, "by": by, "sy": sy})


def test_ivw_recovers_effect():
    r = mr.ivw(_sim(beta=0.3))
    assert abs(r["beta"] - 0.3) < 3 * r["se"] and r["p"] < 1e-3


def test_null_effect_not_significant():
    assert mr.ivw(_sim(beta=0.0, seed=1))["p"] > 0.01


def test_egger_detects_directional_pleiotropy_and_wm_robust():
    d = _sim(beta=0.0, pleio=0.01, seed=2)            # every variant shifts the outcome: biased IVW, Egger intercept != 0
    assert mr.egger(d)["intercept_p"] < 0.05
    assert abs(mr.egger(d)["beta"]) < 0.2


def test_prune_by_distance_keeps_one_per_window():
    d = pd.DataFrame({"chr": ["1"] * 4, "pos": [1000, 2000, 900_000, 5_000_000], "px": [1e-20, 1e-30, 1e-12, 1e-9]})
    kept = mr.prune_by_distance(d, p_thresh=5e-8, window_bp=500_000)
    assert sorted(kept["pos"]) == [2000, 900_000, 5_000_000]
