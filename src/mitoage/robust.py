"""Extra covariates for robustness checks: technical batch, cell composition, mitochondrial content.

All values are per-sample transforms with no parameters learned across samples (so they can be
computed once, before any split, without leakage); scaling happens inside the model pipelines.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config as C

# GTEx sample attributes used as technical covariates
TECH_FIELDS = {"SMCENTER": "center", "SMEXNCRT": "exonic_rate", "SMNABTCHD": "isolation_date", "SMGEBTCHD": "seq_date"}

# Canonical marker genes per cell type / tissue component (log2 TPM mean = abundance proxy).
# Generic across tissues; cell types absent from a tissue simply score near zero.
MARKERS = {
    "fibre_type1": ["MYH7", "TNNT1", "TNNI1", "MYL3"],
    "fibre_type2": ["MYH2", "MYH1", "ACTN3", "TNNT3"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
    "immune": ["PTPRC", "CD68", "CD163", "LYZ"],
    "adipocyte": ["ADIPOQ", "PLIN1", "LEP", "CIDEA"],
    "fibroblast": ["DCN", "LUM", "COL1A2", "PDGFRA"],
    "smooth_muscle": ["ACTA2", "MYH11", "CNN1", "TAGLN"],
    "erythrocyte": ["HBB", "HBA1", "HBA2"],
    "epithelial": ["KRT5", "KRT14", "SFTPC", "EPCAM"],
}
COMP_COLS = [f"comp_{k}" for k in MARKERS]
TECH_NUM = ["exonic_rate", "isolation_days", "seq_days"]
EXTRA_NUM = TECH_NUM + COMP_COLS + ["mt_frac"]


def technical(sample_ids) -> pd.DataFrame:
    """center, exonic_rate, isolation_days, seq_days (days since the earliest date) per sample."""
    sa = pd.read_csv(C.SAMPLES_FILE, sep="\t", usecols=lambda c: c in ["SAMPID", *TECH_FIELDS])
    sa = sa.set_index("SAMPID").reindex(sample_ids).rename(columns=TECH_FIELDS)
    out = pd.DataFrame(index=sa.index)
    out["center"] = sa["center"].fillna("missing").astype(str)
    out["exonic_rate"] = pd.to_numeric(sa["exonic_rate"], errors="coerce")
    for col, new in [("isolation_date", "isolation_days"), ("seq_date", "seq_days")]:
        d = pd.to_datetime(sa[col], format="%m/%d/%Y", errors="coerce")
        out[new] = (d - pd.Timestamp("2010-01-01")).dt.days.astype(float)
    return out


def composition(X: pd.DataFrame, min_markers: int = 2) -> pd.DataFrame:
    """Mean log2(TPM+1) of each cell type's markers present in X (cell types with < min_markers dropped)."""
    out = {}
    for cell, genes in MARKERS.items():
        g = [x for x in genes if x in X.columns]
        if len(g) >= min_markers:
            out[f"comp_{cell}"] = X[g].mean(axis=1)
    return pd.DataFrame(out, index=X.index)


def mt_fraction(X: pd.DataFrame) -> pd.Series:
    """Share of TPM from mtDNA-encoded genes (MT-*), logit-transformed. X is log2(TPM+1)."""
    tpm = np.power(2.0, X) - 1
    mt = tpm[[c for c in X.columns if c.startswith("MT-")]].sum(axis=1)
    frac = (mt / tpm.sum(axis=1)).clip(1e-4, 1 - 1e-4)
    return np.log(frac / (1 - frac)).rename("mt_frac")


def extended_meta(X: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """meta + technical + composition + mt_frac, aligned to X's samples."""
    ext = meta.join(technical(X.index)).join(composition(X)).join(mt_fraction(X))
    return ext


# covariate sets for the sensitivity ladder (names as in extended_meta; categorical in C())
BASE = ["C(sex)", "C(hardy)", "rin", "ischemic_min"]


def covariate_ladder(ext: pd.DataFrame) -> dict[str, list[str]]:
    """Nested covariate sets: base -> +batch -> +composition -> +mitochondrial content."""
    comp = [c for c in COMP_COLS if c in ext.columns and ext[c].std() > 0]
    batch = ["C(center)", *TECH_NUM]
    return {"base": BASE, "+batch": BASE + batch, "+batch+composition": BASE + batch + comp,
            "+batch+composition+mt": BASE + batch + comp + ["mt_frac"]}


def fill_numeric(ext: pd.DataFrame, cols) -> pd.DataFrame:
    """Median-fill numeric covariates (for descriptive OLS on all samples; models impute per fold)."""
    ext = ext.copy()
    for c in cols:
        if c in ext.columns and pd.api.types.is_numeric_dtype(ext[c]):
            ext[c] = ext[c].fillna(ext[c].median())
    return ext
