"""Human liver expression in alcohol-related liver disease (public GEO series), reduced to MitoPathway level.

Three cohorts with a healthy-liver group: GSE142530 (RNA-seq, whole liver), GSE167308 (RNA-seq, microdissected
hepatocytes) and GSE28619 (Affymetrix GPL570, whole liver). Each loader returns samples x gene symbols (log2
scale) and a sample table with `group` in {control, alcoholic_hepatitis, cirrhosis}.
"""
from __future__ import annotations

import gzip
import re

import numpy as np
import pandas as pd

from . import config as C

ALCOHOL_DIR = C.DATA_RAW / "external" / "alcohol"


def _log_cpm(counts: pd.DataFrame, min_cpm: float = 1.0, min_frac: float = 0.5) -> pd.DataFrame:
    """counts: genes x samples -> samples x genes log2(CPM+1), keeping genes with CPM >= min_cpm in >= min_frac of samples."""
    cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
    cpm = cpm[(cpm >= min_cpm).mean(axis=1) >= min_frac]
    return np.log2(cpm + 1).T.astype("float32")


def _series_matrix_table(path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse a GEO series_matrix.txt.gz -> (values: probes x samples, characteristics: samples x fields)."""
    meta, rows, in_table = {}, [], False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True; continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                rows.append(line.rstrip("\n").split("\t"))
            elif line.startswith("!Sample_"):
                key, *vals = line.rstrip("\n").split("\t")
                meta.setdefault(key, []).append([v.strip('"') for v in vals])
    values = pd.DataFrame(rows[1:], columns=[c.strip('"') for c in rows[0]]).set_index("ID_REF") if rows else pd.DataFrame()
    values.index = values.index.str.strip('"')
    return values, meta


def _characteristics(meta: dict) -> pd.DataFrame:
    acc = meta["!Sample_geo_accession"][0]
    out = {"title": meta["!Sample_title"][0]}
    for vals in meta.get("!Sample_characteristics_ch1", []):
        keys = {v.split(":", 1)[0].strip() for v in vals if ":" in v}
        if len(keys) == 1:
            out[keys.pop()] = [v.split(":", 1)[1].strip() for v in vals]
    return pd.DataFrame(out, index=acc)


def _group(label: str) -> str:
    s = label.lower()
    if "control" in s or "normal" in s:
        return "control"
    if "cirrhosis" in s:
        return "cirrhosis"
    if "hepatitis" in s or re.search(r"(^|\s)ah(\s|_|$)", s):
        return "alcoholic_hepatitis"
    return "other"


def load_gse142530() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Whole-liver RNA-seq: 12 normal, 10 severe alcoholic hepatitis, 6 cirrhosis without hepatitis (Lille / Johns Hopkins)."""
    df = pd.read_csv(ALCOHOL_DIR / "GSE142530" / "counts.csv.gz", header=0, dtype=str)
    labels = df.iloc[0, 2:]                                   # second line holds the group of each sample
    df = df.iloc[1:].copy()
    df["gene_name"] = df["gene_name"].fillna("")
    counts = df.drop(columns="gene_id").set_index("gene_name").astype(float)
    counts = counts[counts.index != ""].groupby(level=0).sum()
    meta = pd.DataFrame({"label": labels.values}, index=labels.index)
    meta["group"] = meta["label"].map(_group)
    return _log_cpm(counts), meta


def _ensembl_to_symbol() -> pd.Series:
    """Ensembl gene id (no version) -> symbol, from the GTEx liver file already used elsewhere."""
    gct = C.GTEX_DIR / "gene_tpm_v8_liver.gct.gz"
    ann = pd.read_csv(gct, sep="\t", skiprows=2, usecols=["Name", "Description"])
    ann["id"] = ann["Name"].str.replace(r"\.\d+$", "", regex=True)
    return ann.drop_duplicates("id").set_index("id")["Description"]


def load_gse167308() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Laser-microdissected hepatocytes, RNA-seq: 5 control, 7 alcoholic hepatitis, 7 alcoholic cirrhosis."""
    counts = pd.read_csv(ALCOHOL_DIR / "GSE167308" / "counts.tsv.gz", sep="\t", index_col=0)
    counts.index = counts.index.str.replace(r"\.\d+$", "", regex=True)
    sym = _ensembl_to_symbol().reindex(counts.index)
    counts = counts[sym.notna().to_numpy()]
    counts.index = sym.dropna().to_numpy()
    counts = counts.groupby(level=0).sum()
    _, meta = _series_matrix_table(ALCOHOL_DIR / "GSE167308" / "series_matrix.txt.gz")
    ch = _characteristics(meta).set_index("title")
    ch["group"] = ch["disease"].map(_group)
    ch = ch.loc[counts.columns]
    return _log_cpm(counts), ch[["disease", "group"]]


def _gpl570_symbols(path) -> pd.Series:
    """Probe id -> first gene symbol from a GPL570 text export."""
    ann = pd.read_csv(path, sep="\t", comment="#", skiprows=lambda i: False, low_memory=False,
                      usecols=["ID", "Gene Symbol"], dtype=str)
    ann = ann.dropna(subset=["Gene Symbol"])
    ann["sym"] = ann["Gene Symbol"].str.split(" /// ").str[0].str.strip()
    return ann.set_index("ID")["sym"]


def load_gse28619() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Whole-liver Affymetrix GPL570: 7 control, 15 alcoholic hepatitis. Series matrix is already log2 / RMA."""
    path = ALCOHOL_DIR / "GSE28619"
    vals, meta = _series_matrix_table(path / "series_matrix.txt.gz")
    ch = _characteristics(meta)
    ch["group"] = ch["liver sample group"].map(_group) if "liver sample group" in ch else ch["title"].map(_group)
    # platform text export: header starts at the line beginning 'ID'
    with open(path / "GPL570.txt") as fh:
        skip = next(i for i, ln in enumerate(fh) if ln.startswith("ID\t"))
    ann = pd.read_csv(path / "GPL570.txt", sep="\t", skiprows=skip, usecols=["ID", "Gene Symbol"], dtype=str,
                      low_memory=False).dropna(subset=["Gene Symbol"])
    ann["sym"] = ann["Gene Symbol"].str.split(" /// ").str[0].str.strip()
    sym = ann.set_index("ID")["sym"].reindex(vals.index)
    X = vals.astype(float)[sym.notna().to_numpy()]
    X.index = sym.dropna().to_numpy()
    # several probes per gene: keep the probe with the highest mean signal
    X = X.loc[X.mean(axis=1).sort_values(ascending=False).index]
    X = X[~X.index.duplicated()]
    return X.T.astype("float32"), ch[["title", "group"]]


LOADERS = {"GSE142530": load_gse142530, "GSE167308": load_gse167308, "GSE28619": load_gse28619}


def gene_logfc(X: pd.DataFrame, meta: pd.DataFrame, case: str, ref: str = "control", min_mean: float = 1.0) -> pd.DataFrame:
    """Per-gene mean difference in log2 expression (case - ref) with Welch t statistic; genes with mean >= min_mean."""
    from scipy.stats import ttest_ind
    a = X[meta["group"].eq(case).to_numpy()]
    b = X[meta["group"].eq(ref).to_numpy()]
    keep = X.mean(axis=0) >= min_mean
    a, b = a.loc[:, keep], b.loc[:, keep]
    t, p = ttest_ind(a, b, equal_var=False)
    return pd.DataFrame({"logfc": a.mean() - b.mean(), "t": t, "p": p}, index=a.columns)


def sample_perm_rho(X: pd.DataFrame, meta: pd.DataFrame, case: str, reference: pd.Series, pathways: dict,
                    ref: str = "control", n_perm: int = 1000, min_mean: float = 1.0, seed: int = C.RANDOM_STATE) -> dict:
    """Spearman rho between the case-vs-ref pathway signature and a reference signature, with a SAMPLE-label null.

    Shuffling which samples are cases keeps the correlation between genes, unlike shuffling genes, so the p-value
    is not anti-conservative. Signature = median gene (mean log2 difference) per MitoPathway, >= MIN_PATHWAY_GENES genes.
    """
    from scipy.stats import rankdata
    reference = reference.dropna()                  # pathways without a reference value cannot enter the correlation
    sub = meta["group"].isin([case, ref]).to_numpy()
    A = X.loc[sub]
    keep = (A.mean(axis=0) >= min_mean).to_numpy()
    A, genes = A.to_numpy()[:, keep], X.columns[keep]
    pos = {g: i for i, g in enumerate(genes)}
    names = [pw for pw in pathways if pw in reference.index
             and sum(g in pos for g in pathways[pw]) >= C.MIN_PATHWAY_GENES]
    idx = [np.array([pos[g] for g in pathways[pw] if g in pos]) for pw in names]
    r = rankdata(reference.reindex(names).to_numpy()); r = (r - r.mean()) / r.std()

    def rho(lab):                                   # lab: (k, samples) 0/1 with 1 = case
        fc = (lab @ A) / lab.sum(1, keepdims=True) - ((1 - lab) @ A) / (1 - lab).sum(1, keepdims=True)
        med = np.stack([np.median(fc[:, ix], axis=1) for ix in idx], axis=1)
        rk = np.apply_along_axis(rankdata, 1, med)
        rk = (rk - rk.mean(1, keepdims=True)) / rk.std(1, keepdims=True)
        return rk @ r / len(names), med

    y = meta.loc[sub, "group"].eq(case).to_numpy().astype(float)
    obs, med = rho(y[None, :])
    rng = np.random.default_rng(seed)
    null, _ = rho(np.array([rng.permutation(y) for _ in range(n_perm)]))
    p = (1 + np.sum(np.abs(null) >= abs(obs[0]))) / (n_perm + 1)
    return {"n_case": int(y.sum()), "n_ref": int((1 - y).sum()), "n_pathways": len(names), "rho": float(obs[0]),
            "p_sample_perm": float(p), "null_sd": float(null.std()),
            "signature": pd.Series(med[0], index=names)}


def pathway_median_fc(gene_fc: pd.Series, pathways: dict, min_genes: int = C.MIN_PATHWAY_GENES) -> pd.Series:
    """Median gene log2 difference per MitoPathway (pathways with >= min_genes measured genes)."""
    gene_fc = gene_fc[~gene_fc.index.duplicated()].dropna()
    out = {pw: gene_fc.reindex(list(genes)).dropna().median() for pw, genes in pathways.items()
           if gene_fc.reindex(list(genes)).notna().sum() >= min_genes}
    return pd.Series(out)
