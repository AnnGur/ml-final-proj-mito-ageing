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


# ------------------------------------------------------------------ Affymetrix arrays (notebook 23)
# Lanza et al. 2008 (GSE9103): young and older adults, sedentary or endurance-trained for years.
# Abadi et al. 2009 (GSE14901): young adults, leg immobilised in a brace for 48 h and 14 days.
# Both on HG-U133 Plus 2 (GPL570), submitter-processed values on a linear scale. To score them with models trained on
# RNA-seq log2(TPM+1), each array is put on that scale one sample at a time:
#   1. log2, probes collapsed to genes (the highest-mean probe of each gene symbol, single-gene probes only);
#   2. quantile mapping: within each sample the genes keep their rank, and the values are replaced by the sorted
#      log2(TPM+1) values of the mean living-muscle RNA-seq profile (GSE164471) over the same genes.
# Step 2 uses no other sample, so it cannot mix groups; it removes array-specific compression of the scale.
LONGTERM = C.DATA_RAW / "longterm"


@lru_cache(maxsize=1)
def gpl570_symbols() -> pd.Series:
    f = C.DATA_RAW / "external" / "gpl570" / "GPL570.txt.gz"
    rows, on = [], False
    import gzip
    with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                on = True; header = next(fh).rstrip("\n").split("\t"); continue
            if line.startswith("!platform_table_end"):
                break
            if on:
                rows.append(line.rstrip("\n").split("\t"))
    df = pd.DataFrame(rows, columns=header)
    sym = df.set_index("ID")["Gene Symbol"].str.strip()
    return sym[(sym != "") & ~sym.str.contains("///", regex=False)]


def series_matrix(path) -> pd.DataFrame:
    """GEO series matrix -> probes x GSM (float)."""
    df = pd.read_csv(path, sep="\t", comment="!", index_col=0)
    df.index = df.index.astype(str).str.strip('"')
    return df.apply(pd.to_numeric, errors="coerce")


def array_to_genes(values: pd.DataFrame) -> pd.DataFrame:
    """probes x samples, linear scale -> samples x symbols, log2 (highest-mean probe per gene)."""
    sym = gpl570_symbols()
    L = np.log2(values.clip(lower=1)).reindex(sym.index)
    # dChip masks a few outlier probe values per array: keep probes missing in <= 10% of arrays and fill the gaps with
    # the probe's median over the study (0.5% of values in GSE9103, none in GSE14901)
    L = L[L.isna().mean(axis=1) <= 0.1]
    L = L.T.fillna(L.median(axis=1)).T
    s = sym.reindex(L.index)
    best = L.mean(axis=1).groupby(s).idxmax()
    G = L.loc[best.values]
    G.index = best.index
    return G.T


@lru_cache(maxsize=1)
def rnaseq_reference() -> pd.Series:
    """Mean log2(TPM+1) per gene over the living-muscle RNA-seq cohort GSE164471 (the quantile-mapping target)."""
    from . import human_exercise as H
    X, _ = H.gse164471_expression()
    return X.mean().astype(float)


def quantile_map(G: pd.DataFrame, reference: pd.Series | None = None) -> pd.DataFrame:
    """Each sample's genes get the reference's sorted values in their own rank order (genes shared with it only)."""
    ref = rnaseq_reference() if reference is None else reference
    genes = G.columns[G.notna().all()].intersection(ref.index)
    target = np.sort(ref[genes].values)
    ranks = G[genes].rank(axis=1, method="first").astype(int).values - 1
    return pd.DataFrame(target[ranks], index=G.index, columns=genes).astype("float32")


def gse9103():
    """Lanza 2008. Returns (X on the RNA-seq scale, meta[age_group young/older, trained 0/1, group, qc_fail])."""
    d = LONGTERM / "GSE9103"
    X = quantile_map(array_to_genes(series_matrix(d / "GSE9103_series_matrix.txt.gz")))
    s = geo_samples(d / "samples.txt").set_index("gsm").reindex(X.index)
    code = s["title"].str.extract(r"\((\w+?)\d+\)")[0]          # YS / YT / OS / OT
    meta = pd.DataFrame({"code": s["title"].str.extract(r"\((\w+)\)")[0],
                         "age_group": code.str[0].map({"Y": "young", "O": "older"}),
                         "trained": code.str[1].map({"S": 0, "T": 1})}, index=X.index)
    meta["group"] = meta["age_group"] + " " + meta["trained"].map({0: "sedentary", 1: "trained"})
    meta["qc_fail"] = meta["code"].isin(["YT2", "YS1", "OT1"])   # failed the authors' QC (GEO series description)
    return X, meta


def gse14901():
    """Abadi 2009. Returns (X on the RNA-seq scale, meta[subject, time 0 / 2 d / 14 d, sex])."""
    d = C.DATA_RAW / "inactivity" / "GSE14901"
    X = quantile_map(array_to_genes(series_matrix(d / "GSE14901_series_matrix.txt.gz")))
    s = geo_samples(d / "samples.txt").set_index("gsm").reindex(X.index)
    meta = pd.DataFrame({"subject": s["title"].str.extract(r"_(D\d+)$")[0],
                         "time": s["time"].map({"0": "0 d", "2 days": "2 d", "14 days": "14 d"}),
                         "sex": s["gender"].str.lower()}, index=X.index)
    return X, meta


def gse28422():
    """Raue 2012 (prospective test, notebook 30). Returns (X on the RNA-seq scale, meta[age_group young/old, sex,
    state untrained/trained, timepoint rest/acute, visit T1-T4]). No subject IDs in GEO."""
    d = C.DATA_RAW / "prospective" / "GSE28422"
    X = quantile_map(array_to_genes(series_matrix(d / "GSE28422_series_matrix.txt.gz")))
    s = geo_samples(d / "samples.txt").set_index("gsm").reindex(X.index)
    meta = pd.DataFrame({"title": s["title"], "visit": s["title"].str.extract(r"^(T\d)")[0],
                         "age_group": s["age"].str.lower(), "sex": s["gender"].str.lower(),
                         "state": s["training state"].str.lower(),
                         "timepoint": s["time point"].map({"Basal": "rest", "4hrs post exercise": "acute"})}, index=X.index)
    return X, meta
