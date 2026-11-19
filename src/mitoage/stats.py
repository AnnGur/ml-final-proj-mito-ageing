"""Association statistics: pathway score ~ age + sex + death type + sample quality."""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

DEFAULT_COVARIATES = ["C(sex)", "C(hardy)", "rin", "ischemic_min"]


def _fit_term(df: pd.DataFrame, formula: str, term: str):
    fit = smf.ols(formula, data=df).fit()
    matches = [p for p in fit.params.index if p == term or p.startswith(term)]
    if not matches:
        return None
    if len(matches) == 1:
        t = matches[0]
        return {"term": t, "coef": fit.params[t], "se": fit.bse[t], "p": fit.pvalues[t], "n": int(fit.nobs)}
    # Multi-level categorical (e.g. death type): joint F-test over all its dummies for p; report the
    # ventilator contrast (largest, most relevant level) as the effect size if present, else the first level.
    names = list(fit.params.index)
    R = np.zeros((len(matches), len(names)))
    for i, m in enumerate(matches):
        R[i, names.index(m)] = 1.0
    ftest = fit.f_test(R)
    t = next((m for m in matches if m.endswith("[T.ventilator]")), matches[0])
    return {"term": f"{term} joint F; coef = {t}", "coef": fit.params[t], "se": fit.bse[t],
            "p": float(ftest.pvalue), "n": int(fit.nobs)}


def pathway_associations(scores: pd.DataFrame, meta: pd.DataFrame, term: str = "age_mid",
                         covariates=DEFAULT_COVARIATES) -> pd.DataFrame:
    """One OLS per pathway: score ~ term + covariates. Returns effect of `term`, BH-FDR.

    term examples: 'age_mid' (years, continuous), 'old' (binary 0/1), 'C(sex)', 'C(hardy)'.
    """
    rhs = " + ".join([term] + [c for c in covariates if c != term])
    rows = []
    for pw in scores.columns:
        df = meta.assign(score=scores[pw]).dropna(subset=["score"])
        res = _fit_term(df, f"score ~ {rhs}", term)
        if res:
            rows.append({"pathway": pw, **res})
    out = pd.DataFrame(rows)
    if len(out):
        out["fdr"] = multipletests(out["p"], method="fdr_bh")[1]
        out = out.sort_values("p").reset_index(drop=True)
    return out


def ageing_direction(scores: pd.DataFrame, meta: pd.DataFrame, covariates=DEFAULT_COVARIATES) -> pd.Series:
    """Per-pathway age effect (score SD units per 10 years), adjusted for covariates."""
    tab = pathway_associations(scores, meta, term="age_mid", covariates=covariates)
    return tab.set_index("pathway")["coef"].mul(10).rename("age_effect_per_decade")


def mixed_model_age(scores_long: pd.DataFrame, pathway: str, covariates=("C(sex)", "C(tissue)")):
    """Pooled across tissues: score ~ age_mid + covariates + (1 | donor). L3 mixed effects."""
    df = scores_long[scores_long["pathway"] == pathway].dropna(subset=["score", "age_mid"])
    formula = "score ~ age_mid + " + " + ".join(covariates)
    return smf.mixedlm(formula, df, groups=df["donor"]).fit()


def group_summary(scores: pd.DataFrame, meta: pd.DataFrame, by: str) -> pd.DataFrame:
    """Mean pathway score per group (e.g. sex, hardy)."""
    return scores.join(meta[[by]]).groupby(by).mean().T
