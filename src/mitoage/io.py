"""Loading GTEx, MitoCarta and building per-tissue datasets."""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config as C


# ---------------------------------------------------------------- GTEx metadata
def donor_id(sample_id: str) -> str:
    """GTEX-1117F-0226-SM-5GZZ7 -> GTEX-1117F"""
    return "-".join(sample_id.split("-")[:2])


def load_subjects() -> pd.DataFrame:
    """Open-access donor table: SUBJID, SEX, AGE (bracket), DTHHRDY (Hardy scale)."""
    df = pd.read_csv(C.SUBJECTS_FILE, sep="\t")
    df["sex"] = df["SEX"].map(C.SEX)
    df["age_bracket"] = df["AGE"]
    df["age_mid"] = df["AGE"].map(C.AGE_MIDPOINTS)
    df["hardy"] = df["DTHHRDY"].map(C.HARDY)  # NaN if missing
    return df.rename(columns={"SUBJID": "donor"})[
        ["donor", "sex", "age_bracket", "age_mid", "hardy"]
    ]


def load_samples() -> pd.DataFrame:
    """Sample table: tissue, RNA integrity (RIN), ischemic time (minutes)."""
    cols = ["SAMPID", "SMTSD", "SMRIN", "SMTSISCH", "SMAFRZE"]
    df = pd.read_csv(C.SAMPLES_FILE, sep="\t", usecols=lambda c: c in cols)
    df = df.rename(columns={"SAMPID": "sample", "SMTSD": "tissue", "SMRIN": "rin",
                            "SMTSISCH": "ischemic_min", "SMAFRZE": "freeze"})
    df["donor"] = df["sample"].map(donor_id)
    return df


# ---------------------------------------------------------------- expression
def read_gct(path) -> pd.DataFrame:
    """Read a GTEx .gct(.gz). Returns samples x genes (gene symbols), TPM values.

    Duplicate gene symbols (a few Ensembl IDs share one symbol) are summed.
    """
    df = pd.read_csv(path, sep="\t", skiprows=2)
    df = df.drop(columns=[c for c in ("id",) if c in df.columns])
    gene_symbol = df.pop("Description")
    df = df.drop(columns="Name")
    df.index = gene_symbol
    df = df.groupby(level=0).sum()
    return df.T


def load_tissue_tpm(tissue: str, use_cache: bool = True) -> pd.DataFrame:
    """Samples x genes TPM for one tissue key from config.TISSUES (cached as parquet)."""
    cache = C.DATA_PROCESSED / f"tpm_{tissue}.parquet"
    if use_cache and cache.exists():
        return pd.read_parquet(cache)
    path = C.GTEX_DIR / f"gene_tpm_v8_{tissue}.gct.gz"
    if not path.exists():
        raise FileNotFoundError(f"{path} not found. Run: bash scripts/download_data.sh")
    tpm = read_gct(path).astype("float32")
    C.DATA_PROCESSED.mkdir(parents=True, exist_ok=True)
    tpm.to_parquet(cache)
    return tpm


def build_dataset(tissue: str, min_rin: float | None = None):
    """Log2(TPM+1) expression + aligned metadata for one tissue.

    Returns
    -------
    X : DataFrame, samples x genes, log2(TPM + 1)
    meta : DataFrame indexed like X: donor, sex, age_bracket, age_mid, hardy, rin, ischemic_min
    """
    tpm = load_tissue_tpm(tissue)
    meta = pd.DataFrame({"sample": tpm.index, "donor": tpm.index.map(donor_id)})
    meta = meta.merge(load_subjects(), on="donor", how="left")
    meta = meta.merge(load_samples()[["sample", "rin", "ischemic_min"]], on="sample", how="left")
    meta = meta.set_index("sample").loc[tpm.index]
    if min_rin is not None:
        keep = meta["rin"] >= min_rin
        tpm, meta = tpm.loc[keep], meta.loc[keep]
    X = np.log2(tpm + 1)
    return X, meta


# ---------------------------------------------------------------- MitoCarta
def load_mito_pathways(path=None) -> dict[str, set[str]]:
    """Parse MitoPathways3.0 .gmx (one gene set per column) -> {pathway: genes}."""
    path = path or C.MITOPATHWAYS_FILE
    gmx = pd.read_csv(path, sep="\t", dtype=str)
    gmx = gmx.iloc[1:]  # second line holds descriptions
    sets = {}
    for name in gmx.columns:
        genes = set(gmx[name].dropna().str.strip())
        genes.discard("")
        if genes:
            sets[name.strip()] = genes
    return sets


def load_mitocarta_genes() -> set[str]:
    """The 1,136 MitoCarta3.0 human genes (falls back to the union of pathways)."""
    try:
        df = pd.read_excel(C.MITOCARTA_FILE, sheet_name="A Human MitoCarta3.0")
        return set(df["Symbol"].dropna().astype(str))
    except Exception as exc:  # missing xlrd, changed sheet name, ...
        print(f"MitoCarta .xls not read ({exc}); using union of MitoPathways genes")
        return set().union(*load_mito_pathways().values())
