"""MoTrPAC (rat endurance training) transcriptomics: pathway-level exercise response.

Two inputs:
- standard DA (main paper, unadjusted): data/raw/motrpac/standard_da/TRNSCRPT_<TISSUE>_DA.(rda|csv)
  -> primary comparison with GTEx ageing
- mitochondria-content-adjusted DA (Zenodo, mito paper): TRNSCRPT_timeweise_dea.RData
  -> secondary: changes beyond the amount of mitochondria
Rat Ensembl IDs are mapped to human symbols with MoTrPAC's RAT_TO_HUMAN_GENE (RGD orthologs).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import config as C

_CANDIDATES = {
    "tissue": ["tissue_abbr", "tissue", "tissue_code"],
    "gene": ["feature_ID", "gene_symbol", "feature"],
    "logfc": ["shrunk_logFC", "logFC", "log2FoldChange"],
    "sex": ["sex"],
    "group": ["comparison_group", "group", "time_point"],
    "p": ["p_value", "p_value.x", "pvalue"],
}


def _read_any(path: Path) -> dict[str, pd.DataFrame]:
    if path.suffix == ".csv":
        return {path.stem: pd.read_csv(path)}
    import pyreadr
    return dict(pyreadr.read_r(str(path)))


def load_dea(path=None) -> pd.DataFrame:
    """Mitochondria-content-adjusted DA (Zenodo .RData) as one table."""
    path = Path(path or C.MOTRPAC_DEA_FILE)
    objs = _read_any(path)
    print("objects:", {k: v.shape for k, v in objs.items()})
    return pd.concat([v.assign(source_object=k) for k, v in objs.items()], ignore_index=True)


def load_standard_dea(folder=None) -> pd.DataFrame:
    """Main-paper TRNSCRPT_<TISSUE>_DA tables (.rda from GitHub or .csv from the R script)."""
    folder = Path(folder or C.MOTRPAC_STD_DIR)
    files = sorted(list(folder.glob("TRNSCRPT_*_DA.rda")) + list(folder.glob("TRNSCRPT_*_DA.csv")))
    if not files:
        raise FileNotFoundError(f"no TRNSCRPT_*_DA files in {folder}; run scripts/download_data.sh "
                                "or Rscript scripts/download_motrpac_standard_da.R")
    frames = []
    for f in files:
        for k, v in _read_any(f).items():
            frames.append(v.assign(source_object=k))
    out = pd.concat(frames, ignore_index=True)
    print(f"loaded {len(files)} files, {out.shape}")
    return out


def load_rat_to_human(folder=None) -> pd.DataFrame:
    """RAT_TO_HUMAN_GENE -> columns rat_ensembl, human_symbol (one row per rat gene)."""
    folder = Path(folder or C.MOTRPAC_STD_DIR)
    path = next((p for p in [folder / "RAT_TO_HUMAN_GENE.rda", folder / "RAT_TO_HUMAN_GENE.csv"] if p.exists()), None)
    if path is None:
        raise FileNotFoundError(f"RAT_TO_HUMAN_GENE not found in {folder}")
    df = next(iter(_read_any(path).values()))
    m = df[["RAT_ENSEMBL_ID", "HUMAN_ORTHOLOG_SYMBOL"]].dropna()
    m = m.assign(rat_ensembl=m["RAT_ENSEMBL_ID"].astype(str).str.split(";")).explode("rat_ensembl")
    m["rat_ensembl"] = m["rat_ensembl"].str.strip()
    m = m.rename(columns={"HUMAN_ORTHOLOG_SYMBOL": "human_symbol"})[["rat_ensembl", "human_symbol"]]
    return m.drop_duplicates("rat_ensembl")


def standardize(dea: pd.DataFrame, mapping: dict | None = None) -> pd.DataFrame:
    """Rename columns to tissue / gene / logfc / sex / group / p. Pass `mapping` to override."""
    mapping = dict(mapping or {})
    for std, cands in _CANDIDATES.items():
        if std not in mapping:
            hit = next((c for c in cands if c in dea.columns), None)
            if hit:
                mapping[std] = hit
    missing = [k for k in ("tissue", "gene", "logfc", "group") if k not in mapping]
    if missing:
        raise KeyError(f"could not find columns for {missing}; available: {list(dea.columns)}")
    print("using columns:", mapping)
    out = pd.DataFrame({k: dea[v] for k, v in mapping.items()}, index=dea.index)
    out["tissue_code"] = out["tissue"].astype(str).str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
    return out


def rat_to_human(rat_ids: pd.Series, mapping: pd.DataFrame | None = None) -> pd.Series:
    """Rat Ensembl ID (or symbol) -> human symbol. Without a mapping, upper-cases symbols (rough)."""
    if mapping is not None:
        ids = rat_ids.astype(str).str.split(".").str[0]
        return ids.map(dict(zip(mapping["rat_ensembl"], mapping["human_symbol"])))
    return rat_ids.astype(str).str.upper()


def pathway_logfc(dea_std: pd.DataFrame, pathways: dict, human_genes: pd.Series,
                  min_genes: int = C.MIN_PATHWAY_GENES) -> pd.DataFrame:
    """Median (robust) and mean log fold-change of each MitoPathway's genes per tissue x sex x group."""
    df = dea_std.assign(human_gene=human_genes.values).dropna(subset=["human_gene", "logfc"])
    keys = [k for k in ["tissue_code", "sex", "group"] if k in df.columns]
    gene_to_pw = {}
    for pw, genes in pathways.items():
        for g in genes:
            gene_to_pw.setdefault(g, []).append(pw)
    long = (df[df["human_gene"].isin(gene_to_pw)]
            .assign(pathway=lambda d: d["human_gene"].map(gene_to_pw)).explode("pathway"))
    agg = (long.groupby(keys + ["pathway"])
           .agg(median_logfc=("logfc", "median"), mean_logfc=("logfc", "mean"),
                n_genes=("human_gene", "nunique")).reset_index())
    return agg[agg["n_genes"] >= min_genes].reset_index(drop=True)


def compare_directions(ageing: pd.Series, exercise: pd.Series) -> dict:
    """Spearman correlation between pathway ageing effects and exercise effects."""
    from scipy.stats import spearmanr

    both = pd.concat([ageing.rename("ageing"), exercise.rename("exercise")], axis=1).dropna()
    rho, p = spearmanr(both["ageing"], both["exercise"]) if len(both) > 3 else (np.nan, np.nan)
    opposite = both[np.sign(both["ageing"]) != np.sign(both["exercise"])]
    return {"n_pathways": len(both), "spearman_rho": rho, "p": p,
            "frac_opposite": len(opposite) / max(len(both), 1), "table": both}
