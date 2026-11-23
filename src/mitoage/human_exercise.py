"""Human skeletal-muscle exercise data: GSE97084 (own DESeq2 run) and MetaMEx per-study statistics.

All signatures are reduced to the same pathway level as MoTrPAC (notebook 04): the median gene
log fold-change of each MitoPathway (>= MIN_PATHWAY_GENES measured genes).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config as C

HUMAN_EX_DIR = C.DATA_RAW / "human_exercise"
GSE97084_RESULTS = C.DATA_PROCESSED / "gse97084_deseq2.csv"
METAMEX_DIR = HUMAN_EX_DIR / "metamex"

# MetaMEx column code: logFC_<GSE>_<protocol>_<type>_<muscle>_<sex>_<age>_<activity>_<weight>_<health>_<biopsy>_<duration>
TRAINING_FIELDS = ["gse", "protocol", "type", "muscle", "sex", "age", "activity", "weight", "health", "biopsy", "duration"]
INACTIVITY_FIELDS = ["gse", "protocol", "type", "muscle", "sex", "age", "activity", "weight", "health", "duration"]


# ------------------------------------------------------------------ GSE97084
def load_gse97084(path=None) -> pd.DataFrame:
    path = path or GSE97084_RESULTS
    if not path.exists():
        raise FileNotFoundError(f"{path} not found. Run: Rscript scripts/gse97084_deseq2.R")
    return pd.read_csv(path)


def gse97084_signature(res: pd.DataFrame, contrast: str) -> pd.Series:
    d = res[res["contrast"] == contrast].dropna(subset=["log2FC"])
    return d.set_index("gene")["log2FC"]


def gse97084_expression() -> tuple[pd.DataFrame, pd.DataFrame]:
    """GSE97084 as samples x gene symbols, log2(TPM+1) (TPM from raw counts and coding length), + sample table.

    Same scale as GTEx (build_dataset), so GTEx-trained models can be applied. Sample table: id, subject,
    age (Young / Old), arm (HIIT / RT / CT), time (pre / post).
    """
    import gzip
    d = HUMAN_EX_DIR / "gse97084"
    c1 = pd.read_csv(d / "GSE97084_GeneCount_raw.tsv.gz", sep="\t")
    c2 = pd.read_csv(d / "GSE97084_GeneCount_raw_2.tsv.gz", sep="\t")
    assert (c1["GeneID"].values == c2["GeneID"].values).all()
    counts = pd.concat([c1.filter(like="_GeneCount"), c2.filter(like="_GeneCount")], axis=1)
    counts.columns = [c[2:].split("-")[0].upper() for c in counts.columns]
    length_kb = c1["CodingLength"].clip(lower=1) / 1000
    rpk = counts.div(length_kb, axis=0)
    tpm = rpk.div(rpk.sum(axis=0), axis=1) * 1e6
    tpm.index = c1["GeneName"].astype(str)
    tpm = tpm.groupby(level=0).sum().T                                  # samples x symbols
    with gzip.open(d / "GSE97084_family.soft.gz", "rt") as f:
        titles = [l.split("=", 1)[1].strip() for l in f if l.startswith("!Sample_title")]
    rows = [dict(zip(["id", "age", "arm", "time"], t.split())) for t in titles]
    meta = pd.DataFrame(rows)
    meta["subject"] = meta["id"].str[:-1]
    meta["time"] = meta["time"].map({"PreTraining": "pre", "PostTraining": "post"})
    meta["arm"] = meta["arm"].map({"HIIT": "HIIT", "Resistance": "RT", "Combined": "CT"})
    meta = meta.set_index("id")
    tpm = tpm.loc[meta.index]
    return np.log2(tpm + 1).astype("float32"), meta


def gse164471_expression() -> tuple[pd.DataFrame, pd.DataFrame]:
    """GSE164471 (GESTALT, Tumasian et al. 2021): vastus lateralis of 53 healthy adults aged 22-83, both sexes.

    Second external cohort for the GTEx muscle scorer. Returns samples x gene symbols, log2(TPM+1) (TPM from raw
    counts and transcript length, as for GSE97084), and a sample table with age (years), sex, and GTEx-style
    age_group (young 20-39 / middle 40-59 / old 60-79 / 80+). Age and sex come from the column names.
    """
    import re
    f = C.DATA_RAW / "external" / "gse164471" / "GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz"
    df = pd.read_csv(f)
    counts = df.filter(like="_COUNT")
    length_kb = df["HG19en82 Gene Length"].clip(lower=1) / 1000
    rpk = counts.div(length_kb, axis=0)
    tpm = rpk.div(rpk.sum(axis=0), axis=1) * 1e6
    tpm.index = df["HG19en82 Gene Name"].astype(str)
    tpm = tpm.groupby(level=0).sum().T
    rows = []
    for c in tpm.index:
        m = re.match(r"MUSCLE_AGE(\d+)_([MF])_GROUP.*_(T\d+)_", c)
        rows.append({"sample": c, "age": int(m.group(1)), "sex": {"M": "male", "F": "female"}[m.group(2)],
                     "tissue_id": m.group(3)})
    meta = pd.DataFrame(rows).set_index("sample")
    meta["age_group"] = pd.cut(meta["age"], [19, 39, 59, 79, 120], labels=["young", "middle", "old", "80+"])
    return np.log2(tpm + 1).astype("float32"), meta


# ------------------------------------------------------------------ MetaMEx
def load_metamex(kind: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """kind: training_aerobic | training_resistance | training_hit | training_combined | inactivity.

    Returns (stats indexed by gene symbol, one row per study column with its decoded design fields).
    """
    df = pd.read_feather(METAMEX_DIR / f"stats_human_{kind}.feather").set_index("SYMBOL")
    fields = INACTIVITY_FIELDS if kind == "inactivity" else TRAINING_FIELDS
    studies = []
    for c in df.columns:
        if c.startswith("logFC_"):
            code = c[len("logFC_"):]
            parts = code.split("_")
            studies.append({"code": code, **dict(zip(fields, parts))})
    return df, pd.DataFrame(studies)


def random_effects_meta(df: pd.DataFrame, codes: list[str], min_studies: int = 2) -> pd.DataFrame:
    """DerSimonian-Laird random-effects meta-analysis per gene across the given MetaMEx study columns.

    Per-study SE is recovered from the 95% CI: (CI.R - CI.L) / (2 * 1.96).
    """
    fc = df[[f"logFC_{c}" for c in codes]].to_numpy(float)
    se = (df[[f"CI.R_{c}" for c in codes]].to_numpy(float) - df[[f"CI.L_{c}" for c in codes]].to_numpy(float)) / (2 * 1.96)
    ok = np.isfinite(fc) & np.isfinite(se) & (se > 0)
    w = np.where(ok, 1 / np.where(ok, se, 1) ** 2, 0.0)
    fcz = np.where(ok, fc, 0.0)
    k = ok.sum(1)
    sw = w.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        fixed = (w * fcz).sum(1) / sw
        q = (w * (fcz - fixed[:, None]) ** 2 * ok).sum(1)
        c = sw - (w ** 2).sum(1) / sw
        tau2 = np.clip((q - (k - 1)) / c, 0, None)
        wr = np.where(ok, 1 / (np.where(ok, se, 1) ** 2 + tau2[:, None]), 0.0)
        est = (wr * fcz).sum(1) / wr.sum(1)
        est_se = np.sqrt(1 / wr.sum(1))
    out = pd.DataFrame({"logFC": est, "se": est_se, "k": k, "tau2": tau2}, index=df.index)
    return out[out["k"] >= min_studies]


def metamex_signature(kind: str, health=("HLY",), muscle=("VAL",), age=None, min_biopsy_h: int = 24,
                      min_studies: int = 2) -> tuple[pd.Series, pd.DataFrame]:
    """Meta-analysed gene logFC for a filtered set of MetaMEx studies.

    Filters: healthy participants, vastus lateralis, optional age group (YNG / MDL / ELD); for training,
    biopsies taken >= min_biopsy_h hours after the last session (unknown 'HNA' kept), so acute-bout
    effects are not mixed in. Returns (gene logFC, the studies used).
    """
    df, st = load_metamex(kind)
    keep = st["health"].isin(health) & st["muscle"].isin(muscle)
    if age is not None:
        keep &= st["age"].isin([age] if isinstance(age, str) else age)
    if "biopsy" in st.columns:
        h = pd.to_numeric(st["biopsy"].str[1:], errors="coerce")
        keep &= h.isna() | (h >= min_biopsy_h)
    used = st[keep]
    if used.empty:
        return pd.Series(dtype=float), used
    meta = random_effects_meta(df, used["code"].tolist(), min_studies=min_studies)
    return meta["logFC"], used


# ------------------------------------------------------------------ pathway level + comparison
def pathway_median(gene_fc: pd.Series, pathways: dict, min_genes: int = C.MIN_PATHWAY_GENES) -> pd.Series:
    """Median gene logFC per MitoPathway (pathways with >= min_genes measured genes)."""
    gene_fc = gene_fc[~gene_fc.index.duplicated()].dropna()
    out = {}
    for pw, genes in pathways.items():
        v = gene_fc.reindex(list(genes)).dropna()
        if len(v) >= min_genes:
            out[pw] = v.median()
    return pd.Series(out, name=gene_fc.name)


def _pathway_index(genes: pd.Index, pathways: dict, reference: pd.Series):
    pos = {g: i for i, g in enumerate(genes)}
    members = {pw: [pos[g] for g in gs if g in pos] for pw, gs in pathways.items() if pw in reference.index}
    members = {pw: np.array(ix) for pw, ix in members.items() if len(ix) >= C.MIN_PATHWAY_GENES}
    return list(members), list(members.values())


def _rho_rows(M: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """Spearman rho of each row of M (perm x pathways) with ref."""
    from scipy.stats import rankdata
    R = rankdata(M, axis=1)
    r = rankdata(ref)
    R = R - R.mean(1, keepdims=True); r = r - r.mean()
    return (R @ r) / np.sqrt((R ** 2).sum(1) * (r ** 2).sum())


def sample_permutation_rho(X: pd.DataFrame, meta: pd.DataFrame, reference: pd.Series, pathways: dict,
                           arm: str | None = None, age: str | None = None, n_perm: int = 2000,
                           min_log_expr: float = 1.0, seed: int = C.RANDOM_STATE) -> dict:
    """Pathway-level rho vs a reference with a SAMPLE-level null that keeps gene-gene correlation.

    Training (arm + age given): paired post - pre log2(TPM+1) per subject; null = random sign flips per subject
    (swapping that subject's pre/post labels). Baseline ageing (arm None, age None): old - young among pre-training
    biopsies; null = shuffled age labels. Two-sided p.
    """
    rng = np.random.default_rng(seed)
    if arm is not None:
        m = meta[(meta["arm"] == arm) & (meta["age"] == age)]
        piv = m.reset_index().pivot_table(index="subject", columns="time", values="id", aggfunc="first").dropna()
        D = X.loc[piv["post"]].to_numpy() - X.loc[piv["pre"]].to_numpy()          # subjects x genes
        keep = (X.loc[list(piv["post"]) + list(piv["pre"])].mean() >= min_log_expr).to_numpy()
        D = D[:, keep]; genes = X.columns[keep]
        n = D.shape[0]
        obs_fc = D.mean(0)
        signs = rng.choice([-1.0, 1.0], size=(n_perm, n))
        null_fc = signs @ D / n
        label = f"{arm} {age}"
    else:
        m = meta[meta["time"] == "pre"]
        A = X.loc[m.index]
        keep = (A.mean() >= min_log_expr).to_numpy()
        A = A.to_numpy()[:, keep]; genes = X.columns[keep]
        old = (m["age"] == "Old").to_numpy().astype(float)
        def diff(lab):  # lab: (k, samples) 0/1
            return (lab @ A) / lab.sum(1, keepdims=True) - ((1 - lab) @ A) / (1 - lab).sum(1, keepdims=True)
        obs_fc = diff(old[None, :])[0]
        null_fc = diff(np.array([rng.permutation(old) for _ in range(n_perm)]))
        n = len(m); label = "baseline old vs young"
    names, idx = _pathway_index(genes, pathways, reference)
    ref = reference.reindex(names).to_numpy()
    med = lambda F: np.stack([np.median(F[..., ix], axis=-1) for ix in idx], axis=-1)
    obs = _rho_rows(med(obs_fc[None, :]), ref)[0]
    null = _rho_rows(med(null_fc), ref)
    p = (1 + np.sum(np.abs(null) >= abs(obs))) / (n_perm + 1)
    return {"signature": label, "n": n, "n_pathways": len(names), "rho": obs, "p_sample_perm": p,
            "null_sd": float(np.std(null))}


def gene_permutation_rho(gene_fc: pd.Series, reference: pd.Series, pathways: dict, n_perm: int = 500,
                         seed: int = C.RANDOM_STATE) -> tuple[float, float, float]:
    """Spearman rho (pathway medians vs reference) and two-sided gene-label permutation p-value.

    Shuffling genes breaks within-pathway co-regulation, so this null is narrower than the truth
    (anti-conservative); treat p as an optimistic lower bound.
    """
    from scipy.stats import spearmanr
    rng = np.random.default_rng(seed)
    gene_fc = gene_fc[~gene_fc.index.duplicated()].dropna()
    universe = set(gene_fc.index)
    members = {pw: [g for g in genes if g in universe] for pw, genes in pathways.items()}
    members = {pw: g for pw, g in members.items() if len(g) >= C.MIN_PATHWAY_GENES and pw in reference.index}
    names = list(members)
    pos = {g: i for i, g in enumerate(gene_fc.index)}
    idx = [np.array([pos[g] for g in members[pw]]) for pw in names]
    ref = reference.reindex(names).to_numpy()

    def rho_of(values):
        med = np.array([np.median(values[i]) for i in idx])
        return spearmanr(med, ref)[0]

    vals = gene_fc.to_numpy()
    obs = rho_of(vals)
    null = np.array([rho_of(rng.permutation(vals)) for _ in range(n_perm)])
    p = (1 + np.sum(np.abs(null) >= abs(obs))) / (n_perm + 1)
    return obs, p, len(names)
