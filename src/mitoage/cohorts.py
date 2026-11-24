"""Living-muscle cohorts for clinical and inactivity tests (notebooks 19-21). Output on the GTEx log2(TPM+1) scale.

Sarcopenia (all vastus lateralis):
- GSE111016 / GSE111010 / GSE111006 (Migliavacca et al. 2019, Nature Communications): older men from Singapore
  (Chinese descent), Jamaica (Afro-Caribbean) and Hertfordshire UK (Caucasian), with and without sarcopenia
  (EWGSOP: low muscle mass plus low strength or low physical performance). Raw counts, Ensembl IDs.
- GSE167186 (Perez et al. 2022): young healthy, old healthy and sarcopenic adults with grip strength, leg press,
  isokinetic knee strength, 6-minute walk speed, timed up-and-go and SPPB. Raw counts, gene symbols.

Inactivity (vastus lateralis, before and after bed rest):
- GSE113165 (Mahmassani et al. 2019): 5 days of bed rest, 9 young and 19 older adults; older adults split into
  high and low "susceptibility" (muscle loss). Raw counts, Ensembl IDs.
- GSE186045 (Krainski et al. 2014 cohort): 35 days of head-down bed rest, randomised to bed rest only or bed rest
  with an exercise countermeasure (rowing + resistance), adults 20-54. TPM of coding genes.

Counts are converted to TPM with the Ensembl 82 transcript lengths and gene names shipped with GSE164471, as for
notebook 16. Sample metadata come from GEO's sample records (scripts/download_data.sh saves them as samples.txt).
"""
from __future__ import annotations

import re
from functools import lru_cache

import numpy as np
import pandas as pd

from . import config as C

SARC = C.DATA_RAW / "sarcopenia"
INACT = C.DATA_RAW / "inactivity"


@lru_cache(maxsize=1)
def annotation() -> pd.DataFrame:
    """Ensembl ID -> gene symbol and transcript length (bp), from the GSE164471 annotation."""
    f = C.DATA_RAW / "external" / "gse164471" / "GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz"
    df = pd.read_csv(f, usecols=["Tracking_ID", "HG19en82 Gene Name", "HG19en82 Gene Length"])
    df = df.rename(columns={"Tracking_ID": "ensg", "HG19en82 Gene Name": "symbol", "HG19en82 Gene Length": "length"})
    df["length"] = pd.to_numeric(df["length"], errors="coerce")
    df["symbol"] = df["symbol"].astype(object)
    return df.dropna().drop_duplicates("ensg").set_index("ensg")


def _log_tpm(counts: pd.DataFrame, length: pd.Series, symbol: pd.Series) -> tuple[pd.DataFrame, float]:
    """counts: genes x samples (index aligned with length and symbol). Returns samples x symbols and the share of
    genes that had a length."""
    ok = length.notna() & symbol.notna()
    rpk = counts.loc[ok].div(length[ok].clip(lower=1) / 1000, axis=0)
    tpm = rpk.div(rpk.sum(axis=0), axis=1) * 1e6
    tpm.index = symbol[ok].astype(str).values
    tpm = tpm.groupby(level=0).sum().T
    return np.log2(tpm + 1).astype("float32"), float(ok.mean())


def counts_by_ensg(counts: pd.DataFrame) -> tuple[pd.DataFrame, float]:
    ann = annotation()
    ensg = counts.index.to_series().str.split(".").str[0]
    return _log_tpm(counts.set_axis(ensg.values), ann["length"].reindex(ensg.values).set_axis(ensg.values),
                    ann["symbol"].reindex(ensg.values).set_axis(ensg.values))


def counts_by_symbol(counts: pd.DataFrame) -> tuple[pd.DataFrame, float]:
    ann = annotation()
    length = ann.groupby("symbol")["length"].max()
    sym = counts.index.to_series().astype(str)
    return _log_tpm(counts.set_axis(sym.values), length.reindex(sym.values).set_axis(sym.values),
                    sym.where(sym.isin(length.index)).set_axis(sym.values))


def geo_samples(path) -> pd.DataFrame:
    """Parse GEO sample records (SOFT text, plain): one row per GSM with title and characteristics."""
    rows, cur = [], None
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip()}; rows.append(cur)
        elif cur is None:
            continue
        elif line.startswith("!Sample_title"):
            cur["title"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_characteristics_ch1"):
            kv = line.split("=", 1)[1].strip()
            if ":" in kv:
                k, v = kv.split(":", 1)
                cur[k.strip()] = v.strip()
    return pd.DataFrame(rows)


def _num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce")


# ------------------------------------------------------------------ sarcopenia
MIGLIAVACCA = {"GSE111016": ("sss", "Singapore"), "GSE111010": ("jss", "Jamaica"), "GSE111006": ("hss", "Hertfordshire")}


def migliavacca(gse: str):
    """Returns (X samples x symbols, meta[cohort, sarcopenia, low_mass, low_function, sex, age], share with length)."""
    code, place = MIGLIAVACCA[gse]
    d = SARC / gse
    counts = pd.read_csv(d / f"{gse}_allSamplesCounts_htseqcov1_{code}_forGEO.csv.gz", index_col=0)
    X, ok = counts_by_ensg(counts)
    s = geo_samples(d / "samples.txt")
    s["sample"] = s["title"].str.replace(r"\s*\[.*\]$", "", regex=True)
    s = s.set_index("sample").reindex(X.index)
    assert s["gsm"].notna().all(), f"{gse}: sample names do not match GEO titles"
    yes = lambda c: (s[c].str.lower() == "yes").astype(float).where(s[c].notna()) if c in s else np.nan  # noqa: E731
    meta = pd.DataFrame({"cohort": place, "sarcopenia": yes("sarcopenia status"),
                         "low_mass": yes("low muscle mass"),
                         "low_function": yes("low muscle strength and/or low physical performance"),
                         "sex": s["Sex"].str.lower(), "age": _num(s["age (yr)"]), "gsm": s["gsm"]}, index=X.index)
    return X, meta, ok


GSE167186_MEASURES = {"grip strength (kg)": "grip_kg", "leg press (kg)": "leg_press_kg", "biodex (kg)": "knee_strength",
                      "6 min walk test (m/s)": "walk_speed", "time up and go (s)": "tug_s", "sppb": "sppb"}


def gse167186():
    """Bulk samples only. Returns (X, meta[group young/old healthy/sarcopenia, age, function measures], share)."""
    d = SARC / "GSE167186"
    counts = pd.read_csv(d / "GSE167186_counts.csv.gz", index_col=0)
    X, ok = counts_by_symbol(counts)
    s = geo_samples(d / "samples.txt").set_index("title").reindex(X.index)
    assert s["gsm"].notna().all()
    meta = pd.DataFrame({"group": s["group"].map({"Young Healthy": "young", "Old Healthy": "old healthy",
                                                  "Sarcopenia": "sarcopenia"}),
                         "age": _num(s["age"]), "gsm": s["gsm"]}, index=X.index)
    meta["sarcopenia"] = meta["group"].map({"sarcopenia": 1.0, "old healthy": 0.0})      # NaN for young
    for k, v in GSE167186_MEASURES.items():
        meta[v] = _num(s[k]) if k in s else np.nan
    meta["sex"] = np.where(X["XIST"] - X["RPS4Y1"] > 0, "female", "male")   # not in GEO; predicted
    return X, meta, ok


# ------------------------------------------------------------------ inactivity
def gse113165():
    """5-day bed rest. Returns (X, meta[subject, time pre/post, age_group young/older, sex, susceptibility], share)."""
    d = INACT / "GSE113165"
    counts = pd.read_csv(d / "GSE113165_counts.txt.gz", sep="\t", index_col=0)
    X, ok = counts_by_ensg(counts)
    s = geo_samples(d / "samples.txt").set_index("hci_id").reindex(X.index)
    assert s["gsm"].notna().all()
    meta = pd.DataFrame({"subject": s["subject"], "time": s["time"].map({"pre bed rest": "pre", "post bed rest": "post"}),
                         "age_group": s["age"].map({"young": "young", "old": "older"}), "sex": s["Sex"].str.lower(),
                         "susceptibility": s["susceptibility"].where(s["susceptibility"].isin(["high", "low"])),
                         "gsm": s["gsm"]}, index=X.index)
    return X, meta, ok


def gse186045():
    """35-day bed rest +/- exercise. TPM of coding genes (renormalised to sum to 1e6 over the genes present).
    Returns (X, meta[subject, time pre/post, arm bed rest only / bed rest + exercise, sex, age])."""
    d = INACT / "GSE186045"
    raw = pd.read_excel(d / "GSE186045_tpm_table.xlsx", header=None)
    hdr = raw.iloc[1].tolist()
    df = raw.iloc[2:].set_axis(hdr, axis=1)
    samples = [c for c in hdr if isinstance(c, str) and re.fullmatch(r"\w+-(PRE|POST)", c)]
    tpm = df[samples].astype(float).set_axis(df["Gene Name"].astype(str).values).groupby(level=0).sum()
    tpm = tpm.div(tpm.sum(axis=0), axis=1) * 1e6
    X = np.log2(tpm.T + 1).astype("float32")
    s = geo_samples(d / "samples.txt")
    s["subject"] = s["subject id"]
    arm = s[s["sample regimen"].str.startswith("post")].set_index("subject")["sample intervention"]
    info = s.drop_duplicates("subject").set_index("subject")
    subj = X.index.str.rsplit("-", n=1).str[0]
    meta = pd.DataFrame({"subject": subj, "time": X.index.str.rsplit("-", n=1).str[1].str.lower(),
                         "arm": arm.reindex(subj).map({"Control": "bed rest only", "Exercise": "bed rest + exercise"}).values,
                         "sex": info["Sex"].str.lower().reindex(subj).values,
                         "age": _num(info["subject age at sample biopsy"]).reindex(subj).values}, index=X.index)
    return X, meta
