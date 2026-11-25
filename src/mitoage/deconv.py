"""Cell-type deconvolution of bulk muscle with a single-nucleus reference (notebook 24).

Main reference: the human skeletal muscle ageing atlas (atlas_profiles below; 13 donors, annotated nuclei). The
steps below describe the check reference built from GSE167186; the marker selection, calibration and deconvolution
(steps 4-6) are shared by both.

Check reference: single-nucleus RNA-seq of vastus lateralis from GSE167186 (Perez et al. 2022). Only the three deeply
sequenced donors (HM21, HM22 young; HM23 older; median ~800-1000 genes per nucleus) are used; the other 14 have a
median of ~100 genes per nucleus, too few to call cell types.

Steps
1. QC: nuclei with >= 300 genes, < 5% mitochondrial reads, below the 99.5th percentile of genes (likely doublets).
2. Clustering: log-normalised counts, 2000 most variable genes, 30 SVD components, k-means (k = 25, fixed seed).
3. Cluster names from fixed marker rules on cluster means (ambient myofibre RNA is in every cluster, so the rules
   use markers absent from myofibres): VWF / PECAM1 endothelial, DCN fibro-adipogenic progenitors (FAP),
   PTPRC / CD163 immune, PAX7 satellite cells; the rest are myonuclei, split into type I (TNNT1 above MYH2) and
   type II.
4. Signature: each type's pooled counts per million, averaged over donors; up to 50 named (likely coding) marker
   genes per type, at least 4x higher than in any other type (looser rules for the two myonuclear types, whose
   markers also sit in the ambient RNA of every nucleus), among genes detectable in both nuclei and bulk muscle.
5. Per-dataset calibration: a gene's level in nuclei differs from its level in whole-tissue RNA (nuclear retention,
   library protocol), by a different factor for each gene and each lab. Without correction NNLS puts most samples
   at a type I share of exactly zero. Each gene's signature is therefore rescaled so that the reference's average
   composition reproduces the dataset's mean profile. Assumption: the *average* sample of a dataset has the
   reference's average composition. Consequence: absolute shares are anchored to the reference and cannot be
   compared between datasets; differences between samples of the same dataset (all that the adjustments use) are
   kept.
6. Deconvolution: non-negative least squares of each sample's linear TPM on the calibrated signature over the
   marker genes, each gene scaled by its mean over the types so that highly expressed genes do not dominate;
   coefficients scaled to sum to 1. The result is a share of the sample's *RNA*, not a nucleus or fibre count.
"""
from __future__ import annotations

import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.optimize import nnls
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD

from . import config as C

SNRNA = C.DATA_RAW / "sarcopenia" / "GSE167186" / "snrna"
GOOD_DONORS = {"HM21": "young", "HM22": "young", "HM23": "older"}
TYPES = ["type I myonuclei", "type II myonuclei", "FAP", "endothelial", "immune", "satellite"]


def read_10x_h5(path) -> tuple[sp.csr_matrix, np.ndarray]:
    """10x filtered_feature_bc_matrix.h5 -> (nuclei x genes counts, gene symbols)."""
    with h5py.File(path) as h:
        g = h["matrix"]
        M = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:]))
        genes = g["features/name"][:].astype(str)
    return M.T.tocsr(), genes


def donor_files() -> dict[str, Path]:
    return {re.search(r"_(HM\d+)_", p.name).group(1): p for p in sorted(SNRNA.glob("*.h5"))}


def qc_table() -> pd.DataFrame:
    rows = []
    for d, p in donor_files().items():
        A, _ = read_10x_h5(p)
        ng = np.diff(A.indptr)
        rows.append({"donor": d, "nuclei": A.shape[0], "median_genes": int(np.median(ng)),
                     "median_umi": int(np.median(A.sum(1).A1)), "nuclei_300_genes": int((ng >= 300).sum()),
                     "used": d in GOOD_DONORS})
    return pd.DataFrame(rows)


def load_reference(donors=tuple(GOOD_DONORS)) -> tuple[sp.csr_matrix, np.ndarray, np.ndarray]:
    files = donor_files()
    mats, lab, genes = [], [], None
    for d in donors:
        A, g = read_10x_h5(files[d])
        if genes is None:
            genes = g
        assert (g == genes).all()
        mats.append(A); lab += [d] * A.shape[0]
    A = sp.vstack(mats).tocsr(); lab = np.array(lab)
    ng = np.diff(A.indptr); umi = A.sum(1).A1
    mt = np.array([x.startswith("MT-") for x in genes])
    pmt = A[:, mt].sum(1).A1 / np.maximum(umi, 1)
    keep = (ng >= 300) & (pmt < 0.05) & (ng < np.percentile(ng, 99.5))
    return A[keep], lab[keep], genes


def lognorm(A: sp.csr_matrix) -> sp.csr_matrix:
    N = (sp.diags(1e4 / np.maximum(A.sum(1).A1, 1)) @ A).tocsr()
    N.data = np.log1p(N.data)
    return N


def cluster(N: sp.csr_matrix, k: int = 25, seed: int = 0) -> np.ndarray:
    mu = np.asarray(N.mean(0)).ravel(); var = np.asarray(N.multiply(N).mean(0)).ravel() - mu ** 2
    hv = np.argsort(-(var / (mu + 1e-3)) * (mu > 0.01))[:2000]
    Xh = N[:, hv].toarray(); Xh = np.clip((Xh - Xh.mean(0)) / (Xh.std(0) + 1e-6), -10, 10)
    P = TruncatedSVD(30, random_state=seed).fit_transform(Xh)
    return MiniBatchKMeans(k, random_state=seed, n_init=5, batch_size=4096).fit(P).labels_


RULE_MARKERS = ["VWF", "PECAM1", "DCN", "PTPRC", "CD163", "PAX7", "TNNT1", "MYH7", "MYH2", "MYH1"]


def name_clusters(N: sp.csr_matrix, cl: np.ndarray, genes: np.ndarray) -> pd.DataFrame:
    gi = {g: i for i, g in enumerate(genes)}
    t = pd.DataFrame({m: [float(N[cl == c][:, gi[m]].mean()) for c in range(cl.max() + 1)] for m in RULE_MARKERS})
    t["n"] = np.bincount(cl)

    def rule(r):
        if r["VWF"] > 1.0 or r["PECAM1"] > 0.8:
            return "endothelial"
        if r["DCN"] > 1.5:
            return "FAP"
        if r["PTPRC"] > 0.35 or r["CD163"] > 0.5:
            return "immune"
        if r["PAX7"] > 0.8:
            return "satellite"
        return "type I myonuclei" if r["TNNT1"] - r["MYH2"] > 0.5 else "type II myonuclei"
    t["type"] = t.apply(rule, axis=1)
    return t


def type_profiles(A: sp.csr_matrix, types: np.ndarray, donors: np.ndarray, genes: np.ndarray) -> pd.DataFrame:
    """genes x types: counts per million of each type's pooled nuclei, averaged over donors."""
    out = []
    for d in np.unique(donors):
        cols = {}
        for t in TYPES:
            s = (types == t) & (donors == d)
            if s.sum() >= 20:
                v = np.asarray(A[s].sum(0)).ravel().astype(float)
                cols[t] = v / v.sum() * 1e6
        out.append(pd.DataFrame(cols, index=genes))
    prof = pd.concat(out).groupby(level=0).mean()
    return prof[[t for t in TYPES if t in prof.columns]]


MYO = ["type I myonuclei", "type II myonuclei"]


NONCODING = r"^(MT-|LINC|MIR|SNHG)|^A[CLP]\d{5,6}\.\d|-AS\d|-DT$|^LOC"


def bulk_expressed(min_log_tpm: float = 2.0) -> set[str]:
    """Genes with mean log2(TPM+1) >= min_log_tpm in living bulk muscle (GSE164471)."""
    from . import cohorts as K
    ref = K.rnaseq_reference()
    return set(ref.index[ref >= min_log_tpm])


def select_markers(prof: pd.DataFrame, n: int = 50, min_cpm: float = 20, min_ratio: float = 4.0,
                   myo_ratio: float = 2.0, expressed: set[str] | None = None) -> dict[str, list[str]]:
    """Non-myonuclear types: >= min_ratio x every other type. Myonuclear types: ambient myofibre RNA sits in every
    nucleus, so they get a looser rule: >= myo_ratio x the other fibre type and above every non-muscle type.

    Only named, likely coding genes are eligible (no lncRNA / antisense / clone names), and if `expressed` is given
    only genes in it (genes measurable in bulk muscle): nucleus-retained transcripts are high in nuclei but barely
    present in bulk poly-A RNA, and as markers they push NNLS shares to zero."""
    prof = prof[~prof.index.str.contains(NONCODING, regex=True)]
    if expressed is not None:
        prof = prof[prof.index.isin(expressed)]
    nonmyo = [t for t in prof.columns if t not in MYO]
    out = {}
    for t in prof.columns:
        if t in MYO:
            other_fibre = prof[[x for x in MYO if x != t and x in prof]].max(axis=1)
            r1 = (prof[t] + 1) / (other_fibre + 1); r2 = (prof[t] + 1) / (prof[nonmyo].max(axis=1) + 1)
            ok = (prof[t] >= min_cpm) & (r1 >= myo_ratio) & (r2 >= 1.0)
            ratio = np.minimum(r1, r2)
        else:
            ratio = (prof[t] + 1) / (prof.drop(columns=t).max(axis=1) + 1)
            ok = (prof[t] >= min_cpm) & (ratio >= min_ratio)
        out[t] = list(ratio[ok].sort_values(ascending=False).index[:n])
    return out


def deconvolve(X_log: pd.DataFrame, prof: pd.DataFrame, markers: dict[str, list[str]]) -> pd.DataFrame:
    """X_log: samples x symbols, log2(TPM+1) (or any log2(x+1) scale). Returns samples x types, rows summing to 1."""
    genes = [g for t in prof.columns for g in markers[t] if g in X_log.columns and g in prof.index]
    genes = list(dict.fromkeys(genes))
    S = prof.loc[genes].values
    w = 1 / np.maximum(S.mean(axis=1), 1e-9)
    Sw = S * w[:, None]
    B = (2 ** X_log[genes].astype(float) - 1).clip(lower=0).values * w[None, :]
    coef = np.array([nnls(Sw, b)[0] for b in B])
    frac = coef / np.maximum(coef.sum(axis=1, keepdims=True), 1e-12)
    out = pd.DataFrame(frac, index=X_log.index, columns=prof.columns)
    out.attrs["n_marker_genes"] = len(genes)
    return out


def reference_composition(A: sp.csr_matrix, types: np.ndarray, donors: np.ndarray, columns) -> pd.Series:
    """Average (over donors) share of counts per cell type in the reference."""
    c = pd.Series(np.asarray(A.sum(1)).ravel()).groupby([donors, types]).sum()
    c = c.groupby(level=0).transform(lambda v: v / v.sum()).groupby(level=1).mean()
    return c.reindex(list(columns)).fillna(0.0)


def detectable(prof: pd.DataFrame, comp: pd.Series, min_cpm: float = 5.0, min_tpm: float = 1.0) -> pd.Index:
    """Genes usable for calibration: >= min_cpm in the reference pseudo-bulk and >= min_tpm in living bulk muscle."""
    from . import cohorts as K
    pseudo = prof @ comp.values
    ref = 2 ** K.rnaseq_reference() - 1
    g = prof.index[(pseudo >= min_cpm).values & prof.index.isin(ref.index)]
    return g[(ref.reindex(g) >= min_tpm).values]


def calibrate(prof: pd.DataFrame, comp: pd.Series, X_log: pd.DataFrame, min_cpm: float = 5.0) -> pd.DataFrame:
    """Per-dataset gene scaling: signature x (dataset mean linear TPM / reference pseudo-bulk) for each gene."""
    pseudo = prof @ comp.values
    lin = (2 ** X_log.astype(float) - 1).clip(lower=0).mean()
    g = prof.index[(pseudo >= min_cpm).values & prof.index.isin(lin.index)]
    g = g[(lin.reindex(g) > 0).values]
    return prof.loc[g].mul(lin[g] / pseudo[g], axis=0)


def deconvolve_calibrated(X_log: pd.DataFrame, prof: pd.DataFrame, comp: pd.Series, markers) -> pd.DataFrame:
    return deconvolve(X_log, calibrate(prof, comp, X_log), markers)


def summarise(F: pd.DataFrame) -> pd.DataFrame:
    """Derived composition covariates: type I share of the myonuclear signal, and the non-myonuclear share."""
    my = F["type I myonuclei"] + F["type II myonuclei"]
    return pd.DataFrame({"type1_share": F["type I myonuclei"] / my.where(my > 0), "non_muscle": 1 - my}, index=F.index)


# ------------------------------------------------------------------ larger reference: human skeletal muscle ageing atlas
# Kedlian et al. 2024, Nature Aging (muscleageingcellatlas.org): intercostal muscle of 17 donors aged 15-75, single
# cells and single nuclei. Only the nuclei are used (myofibres cannot be captured as whole cells), so the reference
# stays a nuclear one like GSE167186. The public file holds log1p-normalised values (no raw counts): each nucleus's
# normalised expression is recovered with expm1 and averaged per cell type and donor (counts per 10,000, as CPM / 100).
ATLAS = C.DATA_RAW / "external" / "muscle_ageing_atlas" / "SKM_human_pp_cells2nuclei_2023-06-22.h5ad"
ATLAS_CACHE = C.DATA_PROCESSED / "atlas_nuclei_profiles.pkl"
TYPES_ATLAS = TYPES + ["smooth muscle / pericyte"]
_IMMUNE = {"B-cell", "B-plasma", "Eosinophil", "Macrophage", "Mast", "Monocyte", "NK-cell", "Neutrophil", "T-cell",
           "cDC1", "cDC2", "pDC"}


def atlas_type(label: str) -> str | None:
    """annotation_level0 -> our cell types (None = not used: specialised myonuclei, Schwann, adipocytes, ...)."""
    if label == "MF-I":
        return "type I myonuclei"
    if label == "MF-II":
        return "type II myonuclei"
    if label == "FB":
        return "FAP"
    if label in {"ArtEC", "CapEC", "VenEC", "LymphEC"}:
        return "endothelial"
    if label in {"SMC", "Pericyte"}:
        return "smooth muscle / pericyte"
    if label == "MuSC":
        return "satellite"
    if label in _IMMUNE:
        return "immune"
    return None


def _h5_cat(g, k) -> np.ndarray:
    o = g[k]
    cats = np.array([c.decode("utf-8", "replace") if isinstance(c, bytes) else str(c) for c in o["categories"][:]])
    return cats[o["codes"][:]]


def atlas_profiles(chunk: int = 20000, min_nuclei: int = 20) -> dict:
    """Per donor: genes x types mean normalised expression (CPM scale) and the count share of each type.
    Cached in data/processed (the 2 GB file takes a few minutes to scan)."""
    if ATLAS_CACHE.exists():
        return pd.read_pickle(ATLAS_CACHE)
    with h5py.File(ATLAS) as f:
        obs = f["obs"]
        batch = _h5_cat(obs, "batch"); donor = _h5_cat(obs, "DonorID"); label = _h5_cat(obs, "annotation_level0")
        age = _h5_cat(obs, "Age_group"); ncounts = obs["n_counts"][:]
        var = f["var"]
        genes = np.array([g.decode() if isinstance(g, bytes) else str(g) for g in
                          (var["SYMBOL"][:] if not isinstance(var["SYMBOL"], h5py.Group) else _h5_cat(var, "SYMBOL"))])
        typ = np.array([atlas_type(x) or "" for x in label])
        use = (batch == "nuclei") & (typ != "")
        keys = np.char.add(np.char.add(donor.astype(str), "|"), typ.astype(str))
        groups = {k: np.where(use & (keys == k))[0] for k in set(keys[use])}
        X = f["X"]; indptr = X["indptr"][:]; n_genes = int(X.attrs["shape"][1])
        sums = {k: np.zeros(n_genes) for k in groups}
        row_key = np.where(use, keys, "")
        for start in range(0, len(use), chunk):
            stop = min(start + chunk, len(use))
            if not use[start:stop].any():
                continue
            a, b = indptr[start], indptr[stop]
            M = sp.csr_matrix((np.expm1(X["data"][a:b].astype(np.float64)), X["indices"][a:b], indptr[start:stop + 1] - a),
                              shape=(stop - start, n_genes))
            for k in set(row_key[start:stop][use[start:stop]]):  # one donor|type group at a time
                rows = np.where(row_key[start:stop] == k)[0]
                sums[k] += np.asarray(M[rows].sum(0)).ravel()
    n = {k: len(v) for k, v in groups.items()}
    donors = sorted({k.split("|")[0] for k in groups})
    prof, share = {}, {}
    for d in donors:
        cols = {t: sums[f"{d}|{t}"] / n[f"{d}|{t}"] * 100 for t in TYPES_ATLAS if n.get(f"{d}|{t}", 0) >= min_nuclei}
        prof[d] = pd.DataFrame(cols, index=genes).groupby(level=0).sum()
        w = pd.Series({t: ncounts[groups[f"{d}|{t}"]].sum() for t in TYPES_ATLAS if f"{d}|{t}" in groups})
        share[d] = (w / w.sum()).reindex(TYPES_ATLAS).fillna(0.0)
    meta = pd.DataFrame({"donor": donor, "age_group": age, "type": typ, "use": use})
    out = {"profiles": prof, "share": share,
           "nuclei": pd.DataFrame([{"donor": k.split("|")[0], "type": k.split("|")[1], "nuclei": v} for k, v in n.items()]),
           "donor_age": meta[meta.use].groupby("donor")["age_group"].first()}
    ATLAS_CACHE.parent.mkdir(parents=True, exist_ok=True)
    pd.to_pickle(out, ATLAS_CACHE)
    return out


def combine_donors(prof: dict, share: dict, donors) -> tuple[pd.DataFrame, pd.Series]:
    """Signature = mean over donors of each type's profile (donors lacking a type skipped); composition = mean share."""
    P = pd.concat({d: prof[d] for d in donors}, axis=1)
    sig = P.T.groupby(level=1).mean().T
    sig = sig[[t for t in TYPES_ATLAS if t in sig.columns]]
    comp = pd.concat({d: share[d] for d in donors}, axis=1).mean(axis=1).reindex(sig.columns).fillna(0.0)
    return sig, comp / comp.sum()
