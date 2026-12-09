"""Stream public GWAS summary statistics for notebook 28: physical activity -> blood mtDNA copy number.

Exposures (GWAS Catalog, all UK Biobank-based, European ancestry):
  accelerometer  Klimentidis et al. 2018, GCST006099: wrist-accelerometer average acceleration (N 91,084; 0.3 GB)
  mvpa           Wang et al. 2022, GCST90104341: leisure-time moderate-to-vigorous activity, self-reported (N 608,595)
  screen_time    Wang et al. 2022, GCST90104339: leisure screen time, the sedentary mirror image (N 526,725)
Outcome: blood mtDNA copy number, Chong et al. 2022 (GCST90026372), as notebook 27.

Neither full file is kept. Output (data/processed/mr_activity/<exposure>/, small), in the format mr.load_pairs reads:
  exposure_candidates.tsv.gz    every exposure variant with p < P_KEEP
  outcome_at_candidates.tsv.gz  the outcome rows at the same chromosome:position keys

    uv run python scripts/fetch_mr_activity.py
"""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_mr_data import OUTCOME_URL, download  # noqa: E402  (same downloader and outcome as notebook 27)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed" / "mr_activity"
B = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
P_KEEP = 1e-5

# name -> (url, gzipped, column names for: chr, pos, effect allele, other allele, eaf, beta, se, p, n or None)
EXPOSURES = {
    "accelerometer": (f"{B}/GCST006001-GCST007000/GCST006099/Klimentidis_29899525_AccAve_Model1_BOLTLMM_500K.txt.gz",
                      True, ("CHR", "BP", "ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "P_BOLT_LMM_INF", None)),
    "mvpa": (f"{B}/GCST90104001-GCST90105000/GCST90104341/GCST90104341_buildGRCh37.tsv", False,
             ("chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "beta",
              "standard_error", "p_value", "SampleSize")),
    "screen_time": (f"{B}/GCST90104001-GCST90105000/GCST90104339/GCST90104339_buildGRCh37.tsv", False,
                    ("chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency",
                     "beta", "standard_error", "p_value", "SampleSize")),
}


def filter_exposure(raw: Path, gz: bool, cols: tuple, dest: Path) -> tuple[set, str]:
    keys, n_total, n_keep = set(), 0, 0
    opener = gzip.open if gz else open
    with opener(raw, "rt", encoding="utf-8", errors="replace") as fh, gzip.open(dest, "wt") as fo:
        header = fh.readline().split()
        idx = [header.index(c) if c else None for c in cols]
        fo.write("key\tchr\tpos\teffect_allele\tother_allele\teaf\tbeta\tse\tp\tn\n")
        for line in fh:
            n_total += 1
            f = line.split()
            try:
                p = float(f[idx[7]])
            except (ValueError, IndexError):
                continue
            if p >= P_KEEP:
                continue
            ea, oa = f[idx[2]].upper(), f[idx[3]].upper()
            if len(ea) != 1 or len(oa) != 1:                       # biallelic SNPs only
                continue
            chrom = f[idx[0]].replace("chr", "")
            key = f"{chrom}:{f[idx[1]]}"
            keys.add(key); n_keep += 1
            n = f[idx[8]] if idx[8] is not None else ""
            fo.write("\t".join([key, chrom, f[idx[1]], ea, oa, f[idx[4]], f[idx[5]], f[idx[6]], f[idx[7]], n]) + "\n")
    return keys, f"{n_total:,} variants read, {n_keep:,} kept with p < {P_KEEP}"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "FETCH_DONE.txt").exists():
        print("already fetched:\n" + (OUT / "FETCH_DONE.txt").read_text().strip()); return
    tmp = OUT / "_download"; tmp.mkdir(exist_ok=True)
    all_keys, log = {}, []
    for name, (url, gz, cols) in EXPOSURES.items():
        d = OUT / name; d.mkdir(exist_ok=True)
        dest, ok = d / "exposure_candidates.tsv.gz", d / "EXPOSURE_DONE.txt"
        if ok.exists() and dest.exists():
            import pandas as pd
            all_keys[name] = set(pd.read_csv(dest, sep="\t", usecols=["key"])["key"])
            print(f"{name}: reusing {dest}", flush=True); log.append(f"{name}: " + ok.read_text().strip()); continue
        print(f"{name}: downloading {url}", flush=True)
        raw = tmp / (name + (".gz" if gz else ".txt")); download(url, raw)
        all_keys[name], msg = filter_exposure(raw, gz, cols, dest)
        print(f"{name}: {msg}", flush=True); ok.write_text(msg + "\n"); log.append(f"{name}: {msg}")
        raw.unlink()

    union = set().union(*all_keys.values())
    print("outcome: downloading", OUTCOME_URL, flush=True)
    out_raw = tmp / "outcome.tsv.gz"; download(OUTCOME_URL, out_raw)
    files = {n: gzip.open(OUT / n / "outcome_at_candidates.tsv.gz", "wt") for n in EXPOSURES}
    for fo in files.values():
        fo.write("key\teffect_allele\tother_allele\tbeta\tse\tp\n")
    n_total = 0
    with gzip.open(out_raw, "rt") as fh:
        header = next(fh).split()
        assert header == ["variant_id", "chromosome", "base_pair_location", "effect_allele", "other_allele", "beta",
                          "standard_error", "p_value"], header
        for line in fh:
            n_total += 1
            f = line.rstrip("\n").split("\t")
            key = f"{f[1]}:{f[2]}"
            if key in union:
                row = "\t".join([key, f[3].upper(), f[4].upper(), f[5], f[6], f[7]]) + "\n"
                for n, keys in all_keys.items():
                    if key in keys:
                        files[n].write(row)
    for fo in files.values():
        fo.close()
    out_raw.unlink(); tmp.rmdir()
    log.append(f"outcome: {n_total:,} variants read")
    (OUT / "FETCH_DONE.txt").write_text("\n".join(log) + "\n")
    print("\n".join(log))


if __name__ == "__main__":
    sys.exit(main())
