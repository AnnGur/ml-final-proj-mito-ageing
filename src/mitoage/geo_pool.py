"""A large pool of public human skeletal-muscle RNA-seq from GEO's uniformly processed counts (notebook 34).

GEO re-aligns the raw reads of human RNA-seq series with one pipeline (HISAT2 + featureCounts, GRCh38) and publishes a
gene count table per series ("NCBI-generated RNA-seq counts"). That gives an ARCHS4-like pool: many studies, one
processing pipeline. Steps:

1. search(): GEO series about skeletal muscle, human, RNA-seq, with NCBI counts (esearch + esummary, cached).
2. download(): the count table and the series matrix (sample annotations) of each series, cached in data/raw/geo_pool.
3. build(): keep samples annotated as skeletal-muscle tissue (not cultured cells, single fibres, heart or tumours),
   drop the living test cohorts (GSE97084, GSE157585, GSE164471), deduplicate GSMs shared by SuperSeries, convert to
   log2(TPM + 1) on gene symbols, and keep samples whose muscle-marker level is in the range of GTEx muscle.
   Writes data/processed/geo_pool_expr.parquet (samples x genes: MitoCarta genes + markers) and geo_pool_samples.csv.
"""
from __future__ import annotations

import csv
import gzip
import json
import re
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

from . import config as C, tool

RAW = C.DATA_RAW / "geo_pool"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
QUERY = ('("skeletal muscle"[All Fields] OR "vastus lateralis"[All Fields] OR "muscle biopsy"[All Fields]) '
         'AND "Homo sapiens"[Organism] AND "gse"[Entry Type] '
         'AND "expression profiling by high throughput sequencing"[DataSet Type] AND "rnaseq counts"[Filter]')
# scored later; never used to train the representation. GSE129643 is the same GESTALT people as GSE164471
# (same tissue IDs, e.g. T293), deposited as a separate series.
TEST_COHORTS = {"GSE97084", "GSE157585", "GSE164471", "GSE129643"}
MARKERS = ["ACTA1", "CKM", "MYH7", "MYH2", "MYH1", "DES", "TNNT1", "TNNT3", "MYL2", "MB"]

MUSCLE = re.compile(r"skeletal muscle|vastus|quadricep|gastrocnemius|soleus|tibialis|deltoid|biceps|triceps|"
                    r"muscle biops|rectus|intercostal|psoas|semitendinosus|gluteus|\bmuscle\b", re.I)
NOT_TISSUE = re.compile(r"myoblast|myotube|myocyte|cultur|cell line|ipsc|pluripotent|differentiat|satellite|"
                        r"fibroblast|primary cell|organoid|in vitro|hsmm|smooth muscle|cardiac|heart|myocard|"
                        r"single.fib|fib(?:er|re).type|fib(?:er|re) pool|nucle|sarcoma|rhabdo|tumou?r|cancer|xenograft|"
                        r"\bcells\b|cell line|cell id|blood|pbmc|adipo|liver|plasma|serum|"
                        r"simulated", re.I)  # GSE222044 holds reads simulated from GTEx samples: keep GTEx out


def _get(url: str, params: dict | None = None, tries: int = 4) -> bytes:
    if params:
        url += "?" + urllib.parse.urlencode(params)
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "mitoage"}), timeout=180) as r:
                return r.read()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(3 * (i + 1))


def search(refresh: bool = False) -> pd.DataFrame:
    """Series matching QUERY: gse, n_samples, title (cached in data/raw/geo_pool/series.json)."""
    path = RAW / "series.json"
    if path.exists() and not refresh:
        return pd.DataFrame(json.loads(path.read_text()))
    RAW.mkdir(parents=True, exist_ok=True)
    ids = json.loads(_get(EUTILS + "esearch.fcgi", {"db": "gds", "term": QUERY, "retmax": 5000,
                                                     "retmode": "json"}))["esearchresult"]["idlist"]
    rows = []
    for i in range(0, len(ids), 200):
        res = json.loads(_get(EUTILS + "esummary.fcgi", {"db": "gds", "id": ",".join(ids[i:i + 200]),
                                                          "retmode": "json"}))["result"]
        rows += [{"gse": res[u]["accession"], "n_samples": int(res[u]["n_samples"]), "title": res[u]["title"]}
                 for u in res["uids"]]
        time.sleep(0.4)
    path.write_text(json.dumps(rows))
    return pd.DataFrame(rows)


def _stub(gse: str) -> str:
    return gse[:-3] + "nnn"


def download(gse: str) -> bool:
    """Counts table and series matrix (all platforms) for one series; False if GEO has no counts for it."""
    d = RAW / gse
    counts = d / f"{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    if not counts.exists():
        d.mkdir(parents=True, exist_ok=True)
        try:
            data = _get("https://www.ncbi.nlm.nih.gov/geo/download/",
                        {"type": "rnaseq_counts", "acc": gse, "format": "file", "file": counts.name})
        except Exception:
            return False
        if data[:2] != b"\x1f\x8b":
            return False
        counts.write_bytes(data)
    if not list(d.glob("*series_matrix.txt.gz")):
        base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{_stub(gse)}/{gse}/matrix/"
        for name in sorted(set(re.findall(r'href="([^"]*series_matrix\.txt\.gz)"', _get(base).decode()))):
            (d / name).write_bytes(_get(base + name))
    return True


def samples(gse: str) -> pd.DataFrame:
    """One row per GSM: title, source, characteristics (joined), age and sex where annotated."""
    rows = []
    for path in sorted((RAW / gse).glob("*series_matrix.txt.gz")):
        fields: dict[str, list[list[str]]] = {}
        with gzip.open(path, "rt", errors="replace") as f:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    break
                if line.startswith("!Sample_"):
                    parts = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                    fields.setdefault(parts[0][8:], []).append(parts[1:])
        for i, gsm in enumerate(fields.get("geo_accession", [[]])[0]):
            ch = [v[i] for v in fields.get("characteristics_ch1", []) if i < len(v) and v[i]]
            row = {"gsm": gsm, "gse": gse, "title": fields.get("title", [[""]])[0][i],
                   "source": fields.get("source_name_ch1", [[""] * (i + 1)])[0][i], "characteristics": " | ".join(ch)}
            for c in ch:
                k, _, v = c.partition(":")
                k = k.strip().lower()
                if k in ("age", "age (years)", "age (yrs)", "age_years", "age years", "donor age", "subject age"):
                    m = re.match(r"\s*(\d+(\.\d+)?)", v)
                    if m:
                        row["age"] = float(m.group(1))
                elif k in ("sex", "gender", "Sex"):
                    row["sex"] = v.strip().lower()[:1] if v.strip() else None
            rows.append(row)
    return pd.DataFrame(rows)


def _entrez_to_symbol() -> pd.Series:
    gi = pd.read_csv(RAW / "Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol", "dbXrefs"])
    return gi.set_index("GeneID")["Symbol"]


def is_muscle_tissue(s: pd.DataFrame) -> pd.Series:
    text = (s["source"].fillna("") + " | " + s["characteristics"].fillna("") + " | " + s["title"].fillna(""))
    return text.str.contains(MUSCLE) & ~text.str.contains(NOT_TISSUE)


def build(genes: list[str], min_counts: float = 2e6, log=print) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Download, filter and convert every series. Returns (X samples x genes log2(TPM+1), sample table)."""
    series = search()
    sym = _entrez_to_symbol()
    keep_genes = list(dict.fromkeys(list(genes) + MARKERS))
    Xs, Ss, seen = [], [], set()
    for gse in series["gse"]:
        if gse in TEST_COHORTS or not download(gse):
            continue
        s = samples(gse).drop_duplicates("gsm")
        s = s[is_muscle_tissue(s) & ~s["gsm"].isin(seen)]
        if s.empty:
            continue
        counts = pd.read_csv(RAW / gse / f"{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
        counts = counts[[c for c in counts.columns if c in set(s["gsm"])]]
        counts = counts.loc[:, counts.sum() >= min_counts]
        if counts.shape[1] == 0:
            continue
        counts.index = sym.reindex(counts.index).values
        counts = counts[pd.notna(counts.index)]
        X, _ = tool.to_log_tpm(counts, "counts")
        Xs.append(X.reindex(columns=keep_genes))
        Ss.append(s.set_index("gsm").loc[X.index])
        seen |= set(X.index)
        log(f"{gse}: {X.shape[0]} muscle samples")
    X = pd.concat(Xs)
    S = pd.concat(Ss)
    S["marker_level"] = X[MARKERS].mean(axis=1)
    X, S = dedupe(X, S, genes, log=log)
    return X, S


def expression_all_genes(S: pd.DataFrame, cache=None) -> pd.DataFrame:
    """All genes, log2(TPM + 1), for the pool samples in S (index GSM, column gse), re-read from the cached count
    tables (notebook 36). Genes missing from a series are NaN. Cached as parquet if `cache` is given."""
    if cache is not None and cache.exists():
        X = pd.read_parquet(cache)
        if set(S.index) <= set(X.index):
            return X.loc[S.index]
    sym = _entrez_to_symbol()
    Xs = []
    for gse, idx in S.groupby("gse").groups.items():
        counts = pd.read_csv(RAW / gse / f"{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
        counts = counts[list(idx)]
        counts.index = sym.reindex(counts.index).values
        counts = counts[pd.notna(counts.index)]
        Xs.append(tool.to_log_tpm(counts, "counts")[0].astype("float32"))
    X = pd.concat(Xs).loc[S.index]
    if cache is not None:
        X.to_parquet(cache)
    return X


def dedupe(X: pd.DataFrame, S: pd.DataFrame, genes: list[str], r: float = 0.995, log=print):
    """Some studies re-deposit samples of another series under new GSMs. Two samples from different series whose
    centred MitoCarta profiles correlate above r are the same RNA (unrelated people reach about 0.97). Keep the first
    copy, and give series that share samples one study_group, so they are held out together."""
    D = X.reindex(columns=genes).fillna(0.0)
    D = D.sub(D.mean(axis=1), axis=0)
    D = D.div(np.sqrt((D ** 2).sum(axis=1)), axis=0).values
    C = D @ D.T
    g = S["gse"].values
    i, j = np.where(np.triu(C > r, 1))
    cross = [(a, b) for a, b in zip(i, j) if g[a] != g[b]]
    parent = {s: s for s in set(g)}
    def find(s):
        while parent[s] != s:
            s = parent[s]
        return s
    for a, b in cross:
        parent[find(g[b])] = find(g[a])
    drop = sorted({S.index[b] for a, b in cross})
    S = S.copy()
    S["study_group"] = [find(s) for s in g]
    log(f"duplicates across series: {len(drop)} samples dropped; "
        f"{(S.groupby('study_group')['gse'].nunique() > 1).sum()} groups of series that share samples")
    keep = ~S.index.isin(drop)
    return X[keep], S[keep]
