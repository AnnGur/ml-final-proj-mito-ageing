"""Intervention datasets in older adults' vastus lateralis, on the GTEx log2(TPM+1) scale.

- GSE157585 (MASTERS trial, Kulkarni et al. 2020): adults >= 65 before and after 14 weeks of progressive resistance
  training with metformin (metPRT) or placebo (plaPRT), plus 21 young adults sampled once. Raw counts.
- GSE133261 (Elhassan et al. 2019): 12 aged men, nicotinamide riboside (NR, an NAD+ precursor) 1 g/day for 21 days
  vs placebo, randomised double-blind crossover, plus an untreated baseline. DESeq2-normalised counts.

Neither file has gene lengths, so TPM uses the transcript lengths shipped with GSE164471 (Ensembl 82), matched by
Ensembl gene ID. Genes without a length are dropped (a few percent, mostly non-coding).
"""
from __future__ import annotations

import gzip
import re
from functools import lru_cache

import numpy as np
import pandas as pd

from . import config as C

DIR = C.DATA_RAW / "interventions"


@lru_cache(maxsize=1)
def gene_lengths() -> pd.Series:
    """Transcript length (bp) per Ensembl gene ID, from the GSE164471 annotation."""
    f = C.DATA_RAW / "external" / "gse164471" / "GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz"
    df = pd.read_csv(f, usecols=["Tracking_ID", "HG19en82 Gene Length"])
    return df.set_index("Tracking_ID")["HG19en82 Gene Length"].astype(float)


def _to_log_tpm(counts: pd.DataFrame, ensg: pd.Series, symbol: pd.Series) -> tuple[pd.DataFrame, float]:
    """counts: genes x samples. Returns samples x symbols log2(TPM+1) and the share of genes that had a length."""
    length = ensg.map(gene_lengths())
    ok = length.notna().values
    rpk = counts.loc[ok].div(length[ok].values / 1000, axis=0)
    tpm = rpk.div(rpk.sum(axis=0), axis=1) * 1e6
    tpm.index = symbol[ok].astype(str).values
    tpm = tpm[tpm.index.notna() & (tpm.index != "nan") & (tpm.index != "")].groupby(level=0).sum().T
    return np.log2(tpm + 1).astype("float32"), float(ok.mean())


def _soft_samples(path) -> pd.DataFrame:
    rows, cur = [], None
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("^SAMPLE"):
                cur = {"gsm": line.split("=", 1)[1].strip()}; rows.append(cur)
            elif cur is not None and line.startswith("!Sample_title"):
                cur["title"] = line.split("=", 1)[1].strip()
            elif cur is not None and line.startswith("!Sample_characteristics_ch1"):
                k, v = line.split("=", 1)[1].strip().split(":", 1)
                cur[k.strip()] = v.strip()
    return pd.DataFrame(rows)


def gse157585_expression():
    """MASTERS. Returns (X samples x symbols, meta[id, subject, group (young/plaPRT/metPRT), time (pre/post/once),
    batch], share of genes with a length)."""
    d = DIR / "gse157585"
    counts = pd.read_csv(d / "GSE157585_Kulkarni_Peck_et_al_MASTERS_raw_counts.txt.gz", sep="\t", index_col=0)
    ids = counts.index.to_series()
    ensg = ids.str.split("_", n=1).str[0].str.split(".").str[0]
    sym = ids.str.split("_", n=1).str[1]
    X, ok = _to_log_tpm(counts, ensg, sym)
    soft = _soft_samples(d / "GSE157585_family.soft.gz")
    soft["id"] = soft["title"].str.split(":").str[0].str.strip()
    # sample names match GEO titles exactly; note P_001 and P_1 are different people
    meta = soft.set_index("id").reindex(X.index)
    assert meta["gsm"].notna().all() and X.index.is_unique
    arm = meta["study arm"]
    meta = pd.DataFrame({
        "group": arm.map({"plaPRT": "placebo + training", "metPRT": "metformin + training", "Young": "young"}),
        "time": meta["biopsy"].map({"1": "pre", "3": "post", "0": "once"}),
        "batch": meta["batch"], "gsm": meta["gsm"]}, index=X.index)
    meta["subject"] = [i.rsplit("_", 1)[0] if g != "young" else i for i, g in zip(meta.index, meta["group"])]
    meta["age_group"] = np.where(meta["group"] == "young", "young", "older")
    return X, meta, ok


def gse133261_expression():
    """NR crossover. Returns (X samples x symbols, meta[subject, condition (baseline/placebo/NR)], share with length).

    Values are DESeq2-normalised counts converted to TPM with transcript lengths (size factors cancel within sample).
    """
    d = DIR / "gse133261"
    df = pd.read_csv(d / "GSE133261_Lavery_Normalised_counts_Deseq2.txt.gz", sep="\t")
    samples = [c for c in df.columns if re.fullmatch(r"P\d+V\d", c)]
    X, ok = _to_log_tpm(df[samples], df["ensembl_gene_id"], df["hgnc_symbol"])
    soft = _soft_samples(d / "GSE133261_family.soft.gz").set_index("title").reindex(X.index)
    meta = pd.DataFrame({"subject": soft["patient_number"],
                         "condition": soft["treatment"].map({"CTL": "baseline", "Placebo": "placebo", "Treatment": "NR"}),
                         "gsm": soft["gsm"]}, index=X.index)
    return X, meta, ok
