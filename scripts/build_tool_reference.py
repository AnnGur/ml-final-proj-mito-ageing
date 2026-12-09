"""Build the small reference files the scoring tool (src/mitoage/tool.py) ships with, from this project's results.

  models/gene_lengths.tsv.gz   gene symbol, Ensembl ID and length (Ensembl 82, from the GSE164471 annotation),
                               used to turn raw counts into TPM
  models/tool_reference.json   per score: the older - young difference in each living cohort (to express a change as a
                               share of the older-young gap), and preset effect sizes for the sample-size calculator

    uv run python scripts/build_tool_reference.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mitoage import cohorts as K, config as C  # noqa: E402


def older_young(S: pd.DataFrame, name: str):
    if name == "GSE164471":
        a = pd.to_numeric(S["age"]); y = pd.Series(np.select([a < 40, a >= 60], [0, 1], -1), index=S.index)
    elif name == "GSE97084":
        S = S[S.time == "pre"]; y = (S["age"] == "Old").astype(int)
    elif name == "MASTERS":
        S = S[S.batch.astype(str).isin(["1", "1.0"]) & S.time.isin(["pre", "once"])]; y = (S["age_group"] == "older").astype(int)
    elif name == "GSE167186":
        S = S[S.group.isin(["young", "old healthy"])]; y = (S["group"] == "old healthy").astype(int)
    elif name == "GSE113165":
        S = S[S.time == "pre"]; y = (S["age_group"] == "older").astype(int)
    k = y >= 0
    return S[k], y[k]


def main() -> None:
    ann = K.annotation().reset_index()[["symbol", "ensg", "length"]]
    ann.to_csv(C.ROOT / "models" / "gene_lengths.tsv.gz", sep="\t", index=False)

    s22 = pd.read_csv(C.TABLES / "22_scores_with_fibre.csv", index_col=[0, 1], low_memory=False)
    ref = {"scores": {}, "presets": {}}
    s23 = pd.read_csv(C.TABLES / "23_scores_per_sample.csv", index_col=[0, 1], low_memory=False).loc["GSE9103"]
    s23 = s23[(s23["trained"] == 0) & (s23["qc_fail"].astype(str) != "True")]
    # The tool scores with the combined living-muscle model, so its reference gap uses only cohorts that model never saw
    # (notebook 22 scored GSE164471, GSE97084 and MASTERS with leave-one-cohort-out models, on a slightly different scale).
    cohorts = {"living model": ["GSE167186", "GSE113165"], "GTEx mito age": ["GSE164471", "GSE97084", "MASTERS", "GSE167186", "GSE113165"]}
    for score, cs in cohorts.items():
        gaps = {}
        for c in cs:
            S, y = older_young(s22.loc[c], c)
            gaps[c] = float(S.loc[y == 1, score].mean() - S.loc[y == 0, score].mean())
        o = s23["age_group"] == "older"
        gaps["GSE9103 (arrays, sedentary)"] = float(s23.loc[o, score].mean() - s23.loc[~o, score].mean())
        ref["scores"][score] = {"older_young_gap_by_cohort": gaps, "older_young_gap_median": float(np.median(list(gaps.values())))}

    ev = pd.read_csv(C.TABLES / "24_contrasts_composition_adjusted.csv")
    pick = {"12-14 weeks of training, older adults": "MASTERS older, 14 wk + placebo",
            "12 weeks of training, older adults (GSE97084)": "GSE97084 older, 12 wk",
            "14 days of leg immobilisation": "Immobilisation 14 d, young",
            "5 days of bed rest, older adults": "Bed rest 5 d, older",
            "35 days of bed rest vs bed rest with exercise": None}
    for label, contrast in pick.items():
        if contrast is None:
            continue
        r = ev[(ev.contrast == contrast) & (ev.score == "living model")].iloc[0]
        ref["presets"][label] = {"design": "paired", "effect_size": round(float(abs(r["raw"])), 2), "source": contrast}
    br = pd.read_csv(C.TABLES / "21_bed_rest_effects.csv")
    arm = br[br.contrast.str.startswith("bed rest only − ") & (br.score == "living model")].iloc[0]
    ref["presets"]["35 days of bed rest vs bed rest with exercise"] = {"design": "two arms", "effect_size": round(float(abs(arm["dz"])), 2),
                                                                     "source": "GSE186045 arm difference"}
    (C.ROOT / "models" / "tool_reference.json").write_text(json.dumps(ref, indent=2))
    print(json.dumps(ref, indent=2))


if __name__ == "__main__":
    main()
