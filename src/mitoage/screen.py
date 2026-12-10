"""Screen public muscle RNA-seq studies with the scoring tool (notebook 31).

Each loader returns (counts: genes x samples, sheet: samples x annotations, scale). The study list below says which
contrast to score: a change within people (paired) or a difference between two groups of people (two groups).
Raw files: data/raw/screen/<GSE>/ (scripts/download_data.sh). Sample annotations come from the GEO series matrix.
"""
from __future__ import annotations

import csv
import gzip
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

from . import config as C, tool

RAW = C.ROOT / "data" / "raw" / "screen"


def series_samples(gse: str) -> pd.DataFrame:
    """One row per GSM from the series matrix: title, accession, source, description, characteristics (ch:...)."""
    rows: dict[str, list] = {}
    with gzip.open(RAW / gse / f"{gse}_series_matrix.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if not line.startswith("!Sample_"):
                continue
            parts = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
            key, vals = parts[0][8:], parts[1:]
            if key == "characteristics_ch1":
                for i, v in enumerate(vals):
                    k, _, val = v.partition(":")
                    rows.setdefault(f"ch:{k.strip()}", [None] * len(vals))[i] = val.strip()
            elif key in ("title", "geo_accession", "source_name_ch1", "description"):
                rows.setdefault(key, vals)
    return pd.DataFrame(rows)


def _numeric(df: pd.DataFrame) -> pd.DataFrame:
    return df.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all")


def _library(s: pd.DataFrame) -> pd.Series:
    return s["description"].str.replace("Library name:", "", regex=False).str.strip()


# ------------------------------------------------------------------ loaders
def gse211204():
    x = pd.read_csv(RAW / "GSE211204/GSE211204_RawCountFile_RSEM_genes.txt.gz", sep="\t", index_col=0)
    x.index = x.index.str.split("|").str[0]
    s = series_samples("GSE211204")
    s.index = s["title"].str.extract(r"\[(S\d+)\]")[0]
    sheet = pd.DataFrame({"subject": s["ch:subject"], "time": s["ch:treatment"]})
    return _numeric(x), sheet, "counts"


def gse224900():
    x = pd.concat([pd.read_csv(RAW / f"GSE224900/GSE224900_{b}_counts.txt.gz", sep="\t", index_col=0)
                   for b in ("19565R", "20063R")], axis=1)
    s = series_samples("GSE224900")
    s.index = s["title"].str.split().str[0]
    subject = (s["ch:time"] == "Pre bed rest").cumsum()            # six biopsies per person, listed in order
    code = {"Pre bed rest": "pre", "After 2 weeks of treatment": "day1", "Post 5d bed rest": "post_bed_rest",
            "7d recovery": "recovery"}
    sheet = pd.DataFrame({"subject": subject.astype(str), "time": s["ch:time"].map(code), "arm": s["ch:treatment"],
                          "age": pd.to_numeric(s["ch:age"])})
    return _numeric(x), sheet.dropna(subset=["time"]), "counts"


def _two_muscles(path, pattern):
    x = pd.read_csv(path, sep="\t", index_col=0).drop(columns=["gene_name", "gene_biotype"])
    parsed = x.columns.to_series().str.extract(pattern)
    sheet = pd.DataFrame({"subject": parsed["subject"], "time": parsed["time"], "muscle": parsed["muscle"]})
    return _numeric(x), sheet


def gse310858():
    x, sheet = _two_muscles(RAW / "GSE310858/GSE310858_Read_counts.txt.gz",
                            r"^(?P<subject>\d+)-(?P<time>[01])-(?P<muscle>[sv])_")
    sheet["time"] = sheet["time"].map({"0": "before", "1": "after"})
    sheet["muscle"] = sheet["muscle"].map({"s": "soleus", "v": "vastus lateralis"})
    return x, sheet, "counts"


def gse271606():
    x, sheet = _two_muscles(RAW / "GSE271606/GSE271606_Read_counts_EMS.txt.gz",
                            r"^(?P<muscle>Sol|Vas)_(?P<time>before|after)_(?P<subject>\d+)$")
    sheet["muscle"] = sheet["muscle"].map({"Sol": "soleus", "Vas": "vastus lateralis"})
    return x, sheet, "counts"


def gse157988():
    x = pd.read_excel(RAW / "GSE157988/GSE157988_NMN_all.gene_counts.xlsx", index_col=0)
    s = series_samples("GSE157988").set_index("title")
    s = s[s["ch:group"] == "Basal"]                                # fasted biopsies, not during the insulin clamp
    subject = s.index.str.extract(r"^(\w+?_\d+)[A-Z]_", expand=False)
    sheet = pd.DataFrame({"subject": subject, "time": s["ch:time point"].str.lower().values,
                          "arm": s["ch:agent"].values}, index=s.index)
    return _numeric(x[[c for c in x.columns if c in sheet.index]]), sheet, "counts"


def gse282733():
    x = pd.read_csv(RAW / "GSE282733/GSE282733_SAMS2_count_table.txt.gz", sep="\t", index_col=0)
    parsed = x.columns.to_series().str.extract(r"^(?P<time>Pre|Post)_(?P<subject>\d+)$")
    return _numeric(x), pd.DataFrame({"subject": parsed["subject"], "time": parsed["time"].str.lower()}), "counts"


def gse283368():
    x = pd.read_csv(RAW / "GSE283368/GSE283368_raw_count_matrix.txt.gz", sep="\t", comment="#", index_col=0)
    x = x.drop(columns=["Chr", "Start", "End", "Strand", "Length"], errors="ignore")
    s = series_samples("GSE283368")
    lib = _library(s)
    s.index = [next(c for c in x.columns if c.startswith(l.split("_Aligned")[0])) for l in lib]
    sheet = pd.DataFrame({"subject": s["ch:subjectid"], "time": s["ch:time point"]})
    return _numeric(x), sheet, "counts"


def gse312780():
    x = pd.read_csv(RAW / "GSE312780/GSE312780_salmon.merged.gene_counts.tsv.gz", sep="\t", index_col=0)
    x = x.drop(columns=["gene_name"])
    s = series_samples("GSE312780")
    s.index = _library(s)
    parsed = s["title"].str.extract(r"^(?P<subject>\w+?)_(?P<arm>CREST|BFRT)_(?P<time>Before|After)$")
    sheet = pd.DataFrame({"subject": parsed["subject"], "arm": parsed["arm"], "time": parsed["time"].str.lower()})
    return _numeric(x).round(), sheet, "counts"                    # salmon estimated counts, not integers


def gse309217():
    x = pd.read_csv(RAW / "GSE309217/GSE309217_Raw_counts.txt.gz", sep="\t", index_col=0)
    s = series_samples("GSE309217")
    s.index = _library(s)
    sheet = pd.DataFrame({"subject": s["ch:details"], "time": s["ch:sleep treatment"].str.lower()})
    return _numeric(x), sheet, "counts"


def gse271452():
    x = pd.read_csv(RAW / "GSE271452/x/TxImport.GeneLevel.counts.GEO.txt", sep="\t", index_col=0)
    parsed = x.columns.to_series().str.extract(r"^(?P<subject>\d+)v(?P<visit>\d+)$")
    # visit 2 = before, visit 14 = after the 10 days of cold acclimation (the series lists one pre and one post biopsy
    # per person; the later visit is the post biopsy)
    visit = parsed["visit"].astype(int)
    first = visit.groupby(parsed["subject"]).transform("min")
    sheet = pd.DataFrame({"subject": parsed["subject"], "time": np.where(visit == first, "pre", "post")})
    return _numeric(x).round(), sheet, "counts"


def gse226646():
    x = pd.read_csv(RAW / "GSE226646/GSE226646_raw_counts.csv.gz", index_col=0)
    s = series_samples("GSE226646").set_index("title")
    sheet = pd.DataFrame({"subject": s["ch:donor"], "disease": s["ch:disease"], "time": s["ch:treatment"]})
    return _numeric(x), sheet, "counts"


def gse144304():
    x = pd.read_csv(RAW / "GSE144304/GSE144304_JoinedCounts.txt.gz", sep="\t", index_col=0)
    x.columns = x.columns.str.split("_").str[0]
    s = series_samples("GSE144304")
    s.index = s["title"].str.split("_").str[0]
    sheet = pd.DataFrame({"group": s["ch:group"], "age": pd.to_numeric(s["ch:age"], errors="coerce")})
    return _numeric(x), sheet, "counts"


# ------------------------------------------------------------------ what to score
@dataclass
class Contrast:
    gse: str
    label: str
    kind: str                      # "exposure" (a change people went through), "condition" (a group difference),
                                   # "arm comparison" (does a change differ between arms) or "control"
    design: str                    # "paired", "change, two arms" or "two groups"
    loader: str
    before: str = ""
    after: str = ""
    filter: dict | None = None     # sheet column -> value, applied before pairing
    groups: tuple = ()             # two groups: (compared, reference), on column `group_col`
    group_col: str = "group"
    who: str = ""


STUDIES = [
    Contrast("GSE211204", "10 days of one-leg unloading (ULLS)", "exposure", "paired", "gse211204", "baseline", "ULLS",
             who="young men"),
    Contrast("GSE211204", "Recovery after unloading (ULLS → active recovery)", "exposure", "paired", "gse211204", "ULLS",
             "AR", who="young men"),
    Contrast("GSE310858", "20-day head-down bed rest, vastus lateralis", "exposure", "paired", "gse310858", "before",
             "after", {"muscle": "vastus lateralis"}, who="young men"),
    Contrast("GSE310858", "20-day head-down bed rest, soleus", "exposure", "paired", "gse310858", "before", "after",
             {"muscle": "soleus"}, who="young men"),
    Contrast("GSE271606", "6-day dry immersion with electrical stimulation, vastus lateralis", "exposure", "paired",
             "gse271606", "before", "after", {"muscle": "vastus lateralis"}, who="young men"),
    Contrast("GSE271606", "6-day dry immersion with electrical stimulation, soleus", "exposure", "paired", "gse271606",
             "before", "after", {"muscle": "soleus"}, who="young men"),
    Contrast("GSE224900", "5-day bed rest, older adults (placebo arm)", "exposure", "paired", "gse224900", "day1",
             "post_bed_rest", {"arm": "Placebo"}, who="adults 60+"),
    Contrast("GSE224900", "5-day bed rest, older adults on metformin", "exposure", "paired", "gse224900", "day1",
             "post_bed_rest", {"arm": "Metformin"}, who="adults 60+"),
    Contrast("GSE224900", "Bed rest on metformin vs on placebo (difference in change)", "arm comparison",
             "change, two arms", "gse224900", "day1", "post_bed_rest", groups=("Metformin", "Placebo"), group_col="arm",
             who="adults 60+"),
    Contrast("GSE224900", "2 weeks of metformin before bed rest", "exposure", "paired", "gse224900", "pre", "day1",
             {"arm": "Metformin"}, who="adults 60+"),
    Contrast("GSE224900", "2 weeks of placebo before bed rest", "exposure", "paired", "gse224900", "pre", "day1",
             {"arm": "Placebo"}, who="adults 60+"),
    Contrast("GSE157988", "10 weeks of NMN (NAD+ precursor)", "exposure", "paired", "gse157988", "before", "after",
             {"arm": "NMN"}, who="women with prediabetes"),
    Contrast("GSE157988", "10 weeks of placebo (NMN trial)", "exposure", "paired", "gse157988", "before", "after",
             {"arm": "Placebo"}, who="women with prediabetes"),
    Contrast("GSE282733", "16-week weight-loss programme", "exposure", "paired", "gse282733", "pre", "post",
             who="adults with overweight or obesity"),
    Contrast("GSE283368", "Parathyroidectomy (cure of primary hyperparathyroidism)", "exposure", "paired",
             "gse283368", "pre", "post", who="women, 54-83"),
    Contrast("GSE312780", "Resistance training with blood-flow restriction", "exposure", "paired", "gse312780",
             "before", "after", {"arm": "BFRT"}, who="adults"),
    Contrast("GSE312780", "Conventional resistance training (same study)", "exposure", "paired", "gse312780",
             "before", "after", {"arm": "CREST"}, who="adults"),
    Contrast("GSE312780", "Blood-flow restriction vs conventional training (difference in change)", "arm comparison",
             "change, two arms", "gse312780", "before", "after", groups=("BFRT", "CREST"), group_col="arm",
             who="adults"),
    Contrast("GSE309217", "Sleep restriction", "exposure", "paired", "gse309217", "habitual", "restricted",
             who="post-menopausal women"),
    Contrast("GSE271452", "10 days of cold acclimation (1 h shivering a day)", "exposure", "paired", "gse271452", "pre",
             "post", who="adults with overweight or obesity"),
    Contrast("GSE226646", "Erythropoietin in Friedreich's ataxia", "exposure", "paired", "gse226646", "control",
             "rhuEPO", {"disease": "Friedreich's Ataxia"}, who="patients"),
    Contrast("GSE226646", "Friedreich's ataxia vs healthy (mitochondrial disease)", "condition", "two groups",
             "gse226646", groups=("Friedreich's Ataxia", "healthy"), group_col="disease", filter={"time": "control"},
             who="patients and controls"),
    Contrast("GSE144304", "Pre-frail/frail vs fit older adults", "condition", "two groups", "gse144304",
             groups=("Frail", "Fit"), who="adults 65+"),
    Contrast("GSE144304", "Young vs fit older adults (positive control)", "control", "two groups", "gse144304",
             groups=("Young", "Fit"), who="adults 20-30 and 65+"),
]


def _filter(sheet: pd.DataFrame, f: dict | None) -> pd.DataFrame:
    for k, v in (f or {}).items():
        sheet = sheet[sheet[k] == v]
    return sheet


def score_study(gse: str):
    """Load once, convert to log2(TPM + 1), score every sample. Returns (scores joined with the sheet, notes, coverage)."""
    counts, sheet, scale = globals()[gse.lower()]()
    counts = counts[[c for c in counts.columns if c in sheet.index]]
    X, notes = tool.to_log_tpm(counts, scale)
    sc, cov = tool.score(X)
    return sc.join(sheet, how="inner"), notes, cov


def run_contrast(c: Contrast, scored: pd.DataFrame, reference: dict) -> pd.DataFrame:
    S = _filter(scored, c.filter)
    if c.design == "paired":
        d = tool.paired_changes(S[tool.SCORES], S.drop(columns=tool.SCORES), "subject", "time", c.before, c.after)
        out = tool.summarise_changes(d, reference)
    elif c.design == "change, two arms":                          # does the change differ between two arms?
        a, b = c.groups
        S = S[S[c.group_col].isin([a, b])].copy()
        S[c.group_col] = S[c.group_col].map({a: "1 " + a, b: "2 " + b})
        d = tool.paired_changes(S[tool.SCORES], S.drop(columns=tool.SCORES), "subject", "time", c.before, c.after,
                                group=c.group_col)
        out = tool.summarise_changes(d, reference, group=c.group_col)
        out = out[out["group"].str.contains("−")]
        out["n"] = [f"{(d[c.group_col] == '1 ' + a).sum()} vs {(d[c.group_col] == '2 ' + b).sum()}"] * len(out)
    else:
        a, b = c.groups
        d = S[S[c.group_col].isin([a, b])].copy()
        d[c.group_col] = d[c.group_col].map({a: "1 " + a, b: "2 " + b})   # sort order puts the compared group first
        out = tool.summarise_changes(d[tool.SCORES + [c.group_col]], reference, group=c.group_col)
        out = out[out["group"].str.contains("−")]
        out["n"] = [f"{(d[c.group_col] == '1 ' + a).sum()} vs {(d[c.group_col] == '2 ' + b).sum()}"] * len(out)
    out.insert(0, "contrast", c.label)
    out.insert(0, "gse", c.gse)
    out["kind"], out["design"], out["who"] = c.kind, c.design, c.who
    return out


def run_all(studies=STUDIES) -> tuple[pd.DataFrame, pd.DataFrame]:
    ref = tool.load_models()["reference"]
    results, cover = [], []
    for gse in dict.fromkeys(c.gse for c in studies):
        try:
            scored, notes, cov = score_study(gse)
        except ValueError:                                         # the tool's coverage guardrail: not scored
            counts, sheet, scale = globals()[gse.lower()]()
            _, cov = tool.score(tool.to_log_tpm(counts[[c for c in counts.columns if c in sheet.index]], scale)[0],
                                min_coverage=0)
            cover.append({"gse": gse, **{f"coverage_{k}": v for k, v in cov.items()},
                          "excluded": f"model gene coverage below {tool.MIN_COVERAGE:.0%}"})
            continue
        cover.append({"gse": gse, "samples": len(scored), **{f"coverage_{k}": v for k, v in cov.items()}, **notes,
                      "excluded": ""})
        for c in studies:
            if c.gse == gse:
                results.append(run_contrast(c, scored, ref))
    res = pd.concat(results, ignore_index=True)
    # Benjamini-Hochberg across the screened contrasts, per score (the positive control is not part of the screen)
    res["q_bh"] = np.nan
    for s in tool.SCORES:
        m = (res["score"] == s) & (res["kind"] != "control")
        res.loc[m, "q_bh"] = stats.false_discovery_control(res.loc[m, "p_t"].to_numpy())
    return res, pd.DataFrame(cover)
