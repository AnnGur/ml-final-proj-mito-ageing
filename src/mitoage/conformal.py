"""Conformal prediction sets for the ordinal mitochondrial age model (notebook 19).

The ordinal model gives each sample a probability for each 10-year bracket. Split conformal prediction turns these
into sets of brackets that contain the true bracket with a chosen probability (e.g. 90%), whatever the model's own
calibration, provided new samples are exchangeable with the calibration samples:

1. fit the model on a proper training set;
2. compute a nonconformity score s_i for each calibration sample's true bracket;
3. q = the ceil((n + 1)(1 - alpha)) / n empirical quantile of the scores;
4. a new sample's set = every bracket whose score would be <= q.

Scores implemented (P = n x K matrix of bracket probabilities, brackets ordered by age):

- 'lac'      : 1 - P[true]. Smallest sets on average; a set can skip a bracket (rare in practice).
- 'ordinal'  : contiguous interval grown from the most likely bracket, each step adding whichever neighbour has the
               larger probability; the score is the probability mass accumulated when the true bracket joins. Sets are
               always an interval of brackets ("40-59").
- 'class'    : class-conditional (Mondrian) LAC: a separate threshold per true bracket, so coverage holds within
               each bracket, not just on average. Costs larger sets in the brackets the model finds hard.
- 'naive'    : no calibration: the 'ordinal' interval grown until it holds 1 - alpha of the model's own probability.
               Shows what the model's probabilities promise before conformal correction.
"""
from __future__ import annotations

import numpy as np


def conformal_quantile(scores, alpha: float) -> float:
    """Finite-sample-corrected (1 - alpha) quantile; +inf when n is too small for the requested coverage."""
    s = np.sort(np.asarray(scores, float))
    n = len(s)
    k = int(np.ceil((n + 1) * (1 - alpha)))
    return float(s[k - 1]) if k <= n else np.inf


def ordinal_order(P) -> np.ndarray:
    """For each row, the order in which brackets join a contiguous interval grown from the mode (n x K ints)."""
    P = np.asarray(P, float)
    n, K = P.shape
    order = np.empty((n, K), int)
    for i in range(n):
        lo = hi = int(np.argmax(P[i]))
        order[i, 0] = lo
        for step in range(1, K):
            left = P[i, lo - 1] if lo > 0 else -1.0
            right = P[i, hi + 1] if hi < K - 1 else -1.0
            if right > left:
                hi += 1; order[i, step] = hi
            else:
                lo -= 1; order[i, step] = lo
    return order


def _ordinal_cummass(P) -> np.ndarray:
    """cum[i, k] = probability mass of the interval at the moment bracket k joins it."""
    P = np.asarray(P, float)
    order = ordinal_order(P)
    cum = np.empty_like(P)
    rows = np.arange(len(P))[:, None]
    cum[rows, order] = np.cumsum(P[rows, order], axis=1)
    return cum


def scores(P, y_idx, method: str) -> np.ndarray:
    """Nonconformity of the true bracket (y_idx = integer bracket index per sample)."""
    P, y_idx = np.asarray(P, float), np.asarray(y_idx, int)
    r = np.arange(len(P))
    if method in ("lac", "class"):
        return 1 - P[r, y_idx]
    if method == "ordinal":
        return _ordinal_cummass(P)[r, y_idx]
    raise ValueError(method)


def calibrate(P_cal, y_cal, alpha: float, method: str, K: int | None = None):
    """Threshold(s) from calibration data: a float, or an array of K thresholds for 'class'."""
    if method == "naive":
        return 1 - alpha
    s = scores(P_cal, y_cal, method)
    if method == "class":
        K = K or np.asarray(P_cal).shape[1]
        y_cal = np.asarray(y_cal, int)
        return np.array([conformal_quantile(s[y_cal == k], alpha) if np.any(y_cal == k) else np.inf for k in range(K)])
    return conformal_quantile(s, alpha)


def predict_sets(P, q, method: str) -> np.ndarray:
    """Boolean n x K matrix: bracket k is in sample i's set."""
    P = np.asarray(P, float)
    if method == "lac":
        return (1 - P) <= q
    if method == "class":
        return (1 - P) <= np.asarray(q)[None, :]
    cum = _ordinal_cummass(P)
    if method == "ordinal":
        S = cum <= q
    elif method == "naive":
        # grow until the interval holds q of the mass: include every bracket up to the first that reaches q
        order = ordinal_order(P)
        S = np.zeros_like(P, bool)
        for i in range(len(P)):
            for k in order[i]:
                S[i, k] = True
                if cum[i, k] >= q - 1e-12:
                    break
        return S
    else:
        raise ValueError(method)
    S[np.arange(len(P)), P.argmax(1)] = True        # never return an empty set
    return S


def evaluate(S, y_idx) -> dict:
    S, y_idx = np.asarray(S, bool), np.asarray(y_idx, int)
    covered = S[np.arange(len(S)), y_idx]
    size = S.sum(1)
    return {"coverage": float(covered.mean()), "mean_size": float(size.mean()),
            "share_single_bracket": float((size == 1).mean()), "n": int(len(S))}


def describe_set(row, labels) -> str:
    """'40-59' for a contiguous set, '20-29, 50-59' otherwise."""
    idx = np.flatnonzero(row)
    if len(idx) and np.all(np.diff(idx) == 1):
        return f"{labels[idx[0]].split('-')[0]}-{labels[idx[-1]].split('-')[1]}"
    return ", ".join(labels[i] for i in idx)
