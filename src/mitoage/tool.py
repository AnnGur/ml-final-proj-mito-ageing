"""Muscle mitochondrial-age scoring and trial planning: a command-line tool built on this project's models.

What it is for: comparing groups and following change within people in a muscle study (vastus lateralis or similar
skeletal-muscle biopsies, bulk RNA-seq). What it is not for: telling one person their age (calibrated ranges are wide
and fail across laboratories, notebook 19) or diagnosing sarcopenia (notebook 20).

Score samples
    uv run python -m mitoage.tool score counts.csv --samples sheet.csv --subject subject --time time \\
        --before pre --after post [--group arm] --out results/my_study

  counts.csv   genes in rows (gene symbols or Ensembl IDs, first column), samples in columns. Raw counts, TPM or
               log2(TPM + 1); the scale is detected (override with --scale).
  sheet.csv    optional: one row per sample, first column = the sample names used in counts.csv.

  Writes scores.csv (every sample), and with --subject/--time also changes.csv (per person) and summary.csv (per group,
  and between groups when --group has two levels). summary.txt repeats the key numbers in words, with the guardrails.
  In summary.csv, p_t is a paired t-test (within a group) or Welch's t-test (between groups); p_rank is Wilcoxon's
  signed-rank or Mann-Whitney test.

Plan a trial
    uv run python -m mitoage.tool power --preset "12-14 weeks of training, older adults"
    uv run python -m mitoage.tool power --design two-arms --effect 0.6 --power 0.9
    uv run python -m mitoage.tool power --design paired --n 12          # smallest detectable effect with 12 people

Scores
  living_model   living-muscle young-vs-older classifier on within-sample-centred MitoCarta genes (notebook 17);
                 higher = older-looking. Changes are also given as a share of the older - young gap in independent
                 living cohorts (median 4.9 units; range in models/tool_reference.json).
  gtex_mito_age  ordinal mitochondrial age from GTEx muscle (notebook 9), in years, compressed towards middle age;
                 changes are years on this scale (older - young gap in living cohorts: median about 21).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy import stats

from . import config as C, modeling as M, scoring

MODELS = C.ROOT / "models"
MIN_COVERAGE = 0.8
GUARDRAILS = [
    "Scores rank samples within this dataset and follow change within a person. They are not a person's age.",
    "Absolute levels shift between laboratories and library protocols: compare only samples processed together.",
    "Validated for skeletal-muscle biopsies (vastus lateralis). Other tissues are not supported.",
]


# ------------------------------------------------------------------ input
def read_expression(path) -> pd.DataFrame:
    """Genes in rows, samples in columns; first column = gene IDs. CSV, TSV or Excel, optionally gzipped."""
    path = Path(path)
    name = path.name.lower()
    if name.endswith((".xlsx", ".xls")):
        df = pd.read_excel(path, index_col=0)
    else:
        sep = "\t" if any(name.endswith(s) for s in (".tsv", ".tsv.gz", ".txt", ".txt.gz")) else ","
        df = pd.read_csv(path, sep=sep, index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all")
    df.index = df.index.astype(str)
    return df


def detect_scale(df: pd.DataFrame) -> str:
    v = df.to_numpy(dtype=float)
    v = v[np.isfinite(v)]
    if v.max() <= 50:
        return "log2tpm"
    integer = np.mean(np.isclose(v, np.round(v))) > 0.99
    return "counts" if integer and v.max() > 1000 else "tpm"


def _lengths() -> pd.DataFrame:
    return pd.read_csv(MODELS / "gene_lengths.tsv.gz", sep="\t")


def to_log_tpm(df: pd.DataFrame, scale: str | None = None) -> tuple[pd.DataFrame, dict]:
    """genes x samples (any scale) -> samples x gene symbols, log2(TPM + 1). Returns the matrix and notes."""
    scale = scale or detect_scale(df)
    ids = df.index.to_series().str.split(".").str[0]
    ann = _lengths()
    is_ensg = ids.str.startswith("ENSG").mean() > 0.5
    if is_ensg:
        m = ann.drop_duplicates("ensg").set_index("ensg")
        symbol, length = m["symbol"].reindex(ids.values).values, m["length"].reindex(ids.values).values
    else:
        m = ann.groupby("symbol")["length"].max()
        symbol, length = ids.values, m.reindex(ids.values).values
    notes = {"scale": scale, "gene_ids": "Ensembl" if is_ensg else "symbols", "genes_in": int(len(df))}
    X = df.copy()
    X.index = pd.Index(symbol, dtype=object)
    if scale == "counts":
        ok = pd.notna(length) & pd.notna(symbol)
        notes["genes_with_length"] = float(np.mean(ok))
        rpk = X[ok].div(pd.Series(length, index=X.index)[ok].clip(lower=1) / 1000, axis=0)
        tpm = rpk.div(rpk.sum(axis=0), axis=1) * 1e6
        out = np.log2(tpm.groupby(level=0).sum().T + 1)
    elif scale == "tpm":
        X = X[pd.notna(X.index)]
        out = np.log2(X.groupby(level=0).sum().T.clip(lower=0) + 1)
    elif scale == "log2tpm":
        X = X[pd.notna(X.index)]
        out = X.groupby(level=0).mean().T
    else:
        raise ValueError(f"unknown scale {scale!r} (counts, tpm or log2tpm)")
    out.columns = out.columns.astype(str)
    return out.astype("float32"), notes


# ------------------------------------------------------------------ scoring
def load_models() -> dict:
    return {"living": joblib.load(MODELS / "living_muscle_mito_combined.joblib"),
            "gtex": joblib.load(MODELS / "mitoage_muscle_mito_genes_ordinal_logistic.joblib"),
            "reference": json.loads((MODELS / "tool_reference.json").read_text())}


def score(X: pd.DataFrame, models: dict | None = None, min_coverage: float = MIN_COVERAGE) -> tuple[pd.DataFrame, dict]:
    """X: samples x symbols, log2(TPM+1). Returns per-sample scores and gene coverage of each model."""
    models = models or load_models()
    liv = models["living"]
    G = list(liv["genes"])
    present = [g for g in G if g in X.columns]
    cov_l = len(present) / len(G)
    Z = X[present].sub(X[present].mean(axis=1), axis=0).reindex(columns=G).fillna(0.0)
    Xg, cov_g = scoring.prepare(X, models["gtex"])
    cov = {"living_model": cov_l, "gtex_mito_age": cov_g["coverage"]}
    bad = {k: v for k, v in cov.items() if v < min_coverage}
    if bad:
        raise ValueError(f"too few model genes found ({', '.join(f'{k} {v:.0%}' for k, v in bad.items())}; need "
                         f"{min_coverage:.0%}). Check that the file is human, with gene symbols or Ensembl IDs.")
    out = pd.DataFrame({"living_model": liv["pipeline"].decision_function(Z.values),
                        "gtex_mito_age": models["gtex"]["pipeline"].predict(Xg)}, index=X.index)
    return out, cov


# ------------------------------------------------------------------ change within people
SCORES = ["living_model", "gtex_mito_age"]
REF_KEY = {"living_model": "living model", "gtex_mito_age": "GTEx mito age"}


def paired_changes(scores: pd.DataFrame, sheet: pd.DataFrame, subject: str, time: str, before: str, after: str,
                   group: str | None = None) -> pd.DataFrame:
    S = scores.join(sheet, how="inner")
    a = S[S[time].astype(str) == str(before)].set_index(subject)
    b = S[S[time].astype(str) == str(after)].set_index(subject)
    common = a.index.intersection(b.index)
    if len(common) == 0:
        raise ValueError(f"no {subject!r} has both {time} = {before!r} and {time} = {after!r}")
    d = (b.loc[common, SCORES] - a.loc[common, SCORES])
    if group:
        d[group] = a.loc[common, group].values
    return d


def _ci_t(x: np.ndarray) -> tuple[float, float]:
    n = len(x)
    if n < 2:
        return (np.nan, np.nan)
    h = stats.t.ppf(0.975, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return float(x.mean() - h), float(x.mean() + h)


def summarise_changes(d: pd.DataFrame, reference: dict, group: str | None = None) -> pd.DataFrame:
    rows = []
    groups = [(None, d)] if not group else [(g, d[d[group] == g]) for g in sorted(d[group].dropna().unique())]
    for g, dd in groups:
        for s in SCORES:
            x = dd[s].to_numpy(float)
            gap = reference["scores"][REF_KEY[s]]["older_young_gap_median"]
            lo, hi = _ci_t(x)
            rows.append({"group": g if g is not None else "all", "score": s, "n": len(x), "mean_change": x.mean(),
                         "ci_low": lo, "ci_high": hi,
                         "dz": x.mean() / x.std(ddof=1) if len(x) > 1 else np.nan,
                         "p_t": stats.ttest_1samp(x, 0).pvalue if len(x) > 1 else np.nan,
                         "p_rank": stats.wilcoxon(x).pvalue if len(x) > 5 else np.nan,
                         "pct_of_older_young_gap": 100 * x.mean() / gap,
                         "pct_ci_low": 100 * lo / gap, "pct_ci_high": 100 * hi / gap})
    if group and d[group].nunique() == 2:
        g1, g2 = sorted(d[group].dropna().unique())
        for s in SCORES:
            x1, x2 = d.loc[d[group] == g1, s].to_numpy(float), d.loc[d[group] == g2, s].to_numpy(float)
            t = stats.ttest_ind(x1, x2, equal_var=False)
            pooled = np.sqrt((x1.var(ddof=1) + x2.var(ddof=1)) / 2)
            diff = x1.mean() - x2.mean()
            se = np.sqrt(x1.var(ddof=1) / len(x1) + x2.var(ddof=1) / len(x2))
            gap = reference["scores"][REF_KEY[s]]["older_young_gap_median"]
            rows.append({"group": f"{g1} − {g2}", "score": s, "n": len(x1) + len(x2), "mean_change": diff,
                         "ci_low": diff - 1.96 * se, "ci_high": diff + 1.96 * se, "dz": diff / pooled,
                         "p_t": float(t.pvalue), "p_rank": stats.mannwhitneyu(x1, x2).pvalue,
                         "pct_of_older_young_gap": 100 * diff / gap,
                         "pct_ci_low": 100 * (diff - 1.96 * se) / gap, "pct_ci_high": 100 * (diff + 1.96 * se) / gap})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ sample size
def sample_size(design: str, effect: float | None = None, n: int | None = None, alpha: float = 0.05,
                power: float = 0.8) -> dict:
    """Paired: effect = dz (mean change / SD of change); two arms: effect = d (difference / SD). Give `effect` to get
    n (people, or per arm), or `n` to get the smallest detectable effect."""
    from statsmodels.stats.power import TTestIndPower, TTestPower
    P = TTestPower() if design == "paired" else TTestIndPower()
    if effect is not None:
        k = float(np.ceil(P.solve_power(effect_size=abs(effect), alpha=alpha, power=power)))
        return {"design": design, "effect_size": abs(effect), "alpha": alpha, "power": power,
                ("n_people" if design == "paired" else "n_per_arm"): int(max(k, 2))}
    if n is not None:
        kw = {"nobs": n} if design == "paired" else {"nobs1": n}
        e = float(P.solve_power(alpha=alpha, power=power, **kw))
        return {"design": design, "n": n, "alpha": alpha, "power": power, "smallest_detectable_effect": round(e, 3)}
    raise ValueError("give an effect size or n")


# ------------------------------------------------------------------ command line
def _summary_text(notes, cov, summ, n_samples) -> str:
    lines = [f"Samples scored: {n_samples}. Input: {notes['scale']}, gene {notes['gene_ids']}.",
             f"Model genes found: living model {cov['living_model']:.0%}, GTEx mitochondrial age {cov['gtex_mito_age']:.0%}."]
    if summ is not None:
        for _, r in summ.iterrows():
            unit = "years" if r["score"] == "gtex_mito_age" else "units"
            lines.append(f"[{r['group']}] {r['score']}: change {r['mean_change']:+.2f} {unit} (95% CI {r['ci_low']:+.2f} to "
                         f"{r['ci_high']:+.2f}), {r['pct_of_older_young_gap']:+.0f}% of the older-young gap, "
                         f"effect size {r['dz']:+.2f}, n = {r['n']}, p = {r['p_t']:.3g}. "
                         f"Negative = younger-looking.")
    lines.append("")
    lines += [f"Note: {g}" for g in GUARDRAILS]
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m mitoage.tool", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sc = sub.add_parser("score", help="score muscle RNA-seq samples; with --subject/--time, change within people")
    sc.add_argument("expression"); sc.add_argument("--samples"); sc.add_argument("--subject"); sc.add_argument("--time")
    sc.add_argument("--before"); sc.add_argument("--after"); sc.add_argument("--group")
    sc.add_argument("--scale", choices=["counts", "tpm", "log2tpm"]); sc.add_argument("--out", default="mitoage_out")
    pw = sub.add_parser("power", help="sample size for a trial with mitochondrial age as the endpoint")
    pw.add_argument("--design", choices=["paired", "two-arms"], default="paired")
    pw.add_argument("--effect", type=float); pw.add_argument("--n", type=int); pw.add_argument("--preset")
    pw.add_argument("--alpha", type=float, default=0.05); pw.add_argument("--power", type=float, default=0.8)
    a = ap.parse_args(argv)

    if a.cmd == "power":
        ref = json.loads((MODELS / "tool_reference.json").read_text())
        if a.preset:
            if a.preset not in ref["presets"]:
                print("presets:\n  " + "\n  ".join(ref["presets"])); return 2
            pr = ref["presets"][a.preset]
            design = "paired" if pr["design"] == "paired" else "two-arms"
            res = sample_size(design, effect=pr["effect_size"], alpha=a.alpha, power=a.power)
            res["preset"] = a.preset; res["effect_source"] = pr["source"]
        else:
            res = sample_size(a.design, effect=a.effect, n=a.n, alpha=a.alpha, power=a.power)
        print(json.dumps(res, indent=2)); return 0

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    X, notes = to_log_tpm(read_expression(a.expression), a.scale)
    models = load_models()
    scores, cov = score(X, models)
    summ = None
    if a.samples:
        sheet = pd.read_csv(a.samples, sep=None, engine="python", index_col=0)
        sheet.index = sheet.index.astype(str)
        scores = scores.join(sheet, how="left")
        if a.subject and a.time:
            d = paired_changes(scores[SCORES], sheet, a.subject, a.time, a.before, a.after, a.group)
            d.to_csv(out / "changes.csv")
            summ = summarise_changes(d, models["reference"], a.group)
            summ.to_csv(out / "summary.csv", index=False)
    scores.to_csv(out / "scores.csv")
    text = _summary_text(notes, cov, summ, len(X))
    (out / "summary.txt").write_text(text)
    print(text, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
