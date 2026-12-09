"""Two-sample Mendelian randomization from GWAS summary statistics (alcohol consumption -> blood mtDNA copy number).

Inputs come from scripts/fetch_mr_data.py (data/processed/mr/). No LD reference panel is available offline, so
instruments are pruned by genomic distance (greedy, lowest p first), not by r2 clumping.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from . import config as C

MR_DIR = C.DATA_PROCESSED / "mr"
P_GWS = 5e-8
# ADH1B / ADH1C / ADH cluster (GRCh37): the strongest alcohol variants, with known pleiotropy via flushing and diet
ADH_REGION = ("4", 99_000_000, 100_600_000)
MHC_REGION = ("6", 25_000_000, 34_000_000)


def load_pairs(directory=None) -> pd.DataFrame:
    """Exposure candidates joined to the outcome at the same chr:pos, alleles harmonised to the exposure effect allele.

    Drops variants whose alleles do not match as the same pair, and strand-ambiguous (A/T, C/G) variants.
    """
    d0 = MR_DIR if directory is None else directory
    e = pd.read_csv(d0 / "exposure_candidates.tsv.gz", sep="\t", dtype={"chr": str})
    o = pd.read_csv(d0 / "outcome_at_candidates.tsv.gz", sep="\t")
    o = o.drop_duplicates("key", keep=False)                      # ambiguous positions with several outcome rows
    d = e.merge(o, on="key", suffixes=("_x", "_y"))
    d = d.rename(columns={"beta_x": "bx", "se_x": "sx", "p_x": "px", "beta_y": "by", "se_y": "sy", "p_y": "py"})
    same = (d["effect_allele_x"] == d["effect_allele_y"]) & (d["other_allele_x"] == d["other_allele_y"])
    flip = (d["effect_allele_x"] == d["other_allele_y"]) & (d["other_allele_x"] == d["effect_allele_y"])
    d = d[same | flip].copy()
    d.loc[flip[d.index], "by"] *= -1
    pal = d["effect_allele_x"].str.cat(d["other_allele_x"]).isin(["AT", "TA", "CG", "GC"])
    d = d[~pal]
    d["pos"] = d["pos"].astype(int)
    d["F"] = (d["bx"] / d["sx"]) ** 2
    return d.reset_index(drop=True)


def prune_by_distance(d: pd.DataFrame, p_thresh: float = P_GWS, window_bp: int = 500_000) -> pd.DataFrame:
    """Greedy: take the lowest-p variant under p_thresh, drop all within +/- window_bp on that chromosome, repeat."""
    cand = d[d["px"] < p_thresh].sort_values("px")
    chosen = []
    taken: dict[str, list[int]] = {}
    for i, r in cand.iterrows():
        if any(abs(r["pos"] - q) < window_bp for q in taken.get(r["chr"], [])):
            continue
        taken.setdefault(r["chr"], []).append(r["pos"]); chosen.append(i)
    return d.loc[chosen].sort_values(["chr", "pos"]).reset_index(drop=True)


def drop_region(d: pd.DataFrame, region: tuple) -> pd.DataFrame:
    chrom, lo, hi = region
    return d[~((d["chr"] == chrom) & d["pos"].between(lo, hi))].reset_index(drop=True)


def wald_ratios(d: pd.DataFrame) -> pd.DataFrame:
    out = d.copy()
    out["ratio"] = out["by"] / out["bx"]
    out["ratio_se"] = out["sy"] / out["bx"].abs()                 # first-order delta method (no exposure-error term)
    return out


def ivw(d: pd.DataFrame) -> dict:
    """Inverse-variance weighted, multiplicative random effects (residual SE scaled up if Q > df)."""
    w = d["bx"] ** 2 / d["sy"] ** 2
    beta = (d["bx"] * d["by"] / d["sy"] ** 2).sum() / w.sum()
    n = len(d)
    resid = (d["by"] - beta * d["bx"]) / d["sy"]
    Q = float((resid ** 2).sum())
    se_fixed = 1 / np.sqrt(w.sum())
    phi = max(1.0, Q / (n - 1)) if n > 1 else 1.0
    se = se_fixed * np.sqrt(phi)
    p = 2 * stats.t.sf(abs(beta / se), df=max(n - 1, 1))
    return {"method": "IVW (random effects)", "n_snps": n, "beta": float(beta), "se": float(se), "p": float(p),
            "Q": Q, "Q_p": float(stats.chi2.sf(Q, n - 1)) if n > 1 else np.nan, "I2_GX": np.nan}


def egger(d: pd.DataFrame) -> dict:
    """MR-Egger: orient so the exposure effect is positive, weighted regression with a free intercept."""
    s = np.sign(d["bx"]); bx, by = d["bx"] * s, d["by"] * s
    wts = 1 / d["sy"] ** 2
    X = np.column_stack([np.ones(len(d)), bx.to_numpy()])
    W = np.diag(wts.to_numpy())
    cov = np.linalg.inv(X.T @ W @ X)
    coef = cov @ X.T @ W @ by.to_numpy()
    res = by.to_numpy() - X @ coef
    n = len(d)
    sigma2 = max(1.0, float((wts.to_numpy() * res ** 2).sum() / (n - 2))) if n > 2 else 1.0
    se = np.sqrt(np.diag(cov) * sigma2)
    t = coef / se
    p = 2 * stats.t.sf(np.abs(t), df=max(n - 2, 1))
    return {"method": "MR-Egger", "n_snps": n, "beta": float(coef[1]), "se": float(se[1]), "p": float(p[1]),
            "intercept": float(coef[0]), "intercept_se": float(se[0]), "intercept_p": float(p[0])}


def weighted_median(d: pd.DataFrame, n_boot: int = 1000, seed: int = C.RANDOM_STATE) -> dict:
    r = wald_ratios(d)

    def wm(ratio, w):
        o = np.argsort(ratio); ratio, w = ratio[o], w[o] / w.sum()
        cum = np.cumsum(w) - 0.5 * w
        k = np.searchsorted(cum, 0.5)
        if k == 0: return ratio[0]
        return ratio[k - 1] + (ratio[k] - ratio[k - 1]) * (0.5 - cum[k - 1]) / (cum[k] - cum[k - 1])

    ratio, se = r["ratio"].to_numpy(), r["ratio_se"].to_numpy()
    w = 1 / se ** 2
    est = wm(ratio, w)
    rng = np.random.default_rng(seed)
    bx, sx, by, sy = (d[c].to_numpy() for c in ["bx", "sx", "by", "sy"])
    boots = []
    for _ in range(n_boot):
        bxb, byb = rng.normal(bx, sx), rng.normal(by, sy)
        rb = byb / bxb; wb = 1 / (sy / np.abs(bxb)) ** 2
        boots.append(wm(rb, wb))
    se_b = float(np.std(boots, ddof=1))
    p = 2 * stats.norm.sf(abs(est / se_b))
    return {"method": "Weighted median", "n_snps": len(d), "beta": float(est), "se": se_b, "p": float(p)}


def leave_one_out(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for i in range(len(d)):
        o = ivw(d.drop(index=i))
        rows.append({"dropped": d.loc[i, "key"], "beta": o["beta"], "se": o["se"], "p": o["p"]})
    return pd.DataFrame(rows)


def summarise(d: pd.DataFrame) -> pd.DataFrame:
    """All three estimators on one instrument set."""
    res = [ivw(d)]
    if len(d) >= 4:
        res += [egger(d), weighted_median(d)]
    out = pd.DataFrame(res)
    out["ci_low"] = out["beta"] - 1.96 * out["se"]; out["ci_high"] = out["beta"] + 1.96 * out["se"]
    return out
