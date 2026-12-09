"""Stream the two public GWAS summary-statistic files for notebook 27 and keep only what the MR needs.

Exposure: alcohol consumption, Evangelou et al. 2019 (GWAS Catalog GCST008757, N about 480k, 469 MB text).
Outcome:  blood mtDNA copy number, Chong et al. 2022 (GCST90026372, UK Biobank Europeans, N 383,476, 205 MB).

Neither full file is stored. Output (data/processed/mr/, small):
  exposure_candidates.tsv.gz   every exposure variant with p < P_KEEP
  outcome_at_candidates.tsv.gz the outcome rows at the same chromosome:position keys

    uv run python scripts/fetch_mr_data.py
"""
import gzip
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "processed" / "mr"
EXPOSURE_URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
                "GCST008001-GCST009000/GCST008757/EvangelouE_31358974.txt")
OUTCOME_URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
               "GCST90026001-GCST90027000/GCST90026372/GCST90026372_buildGRCh37.tsv.gz")
P_KEEP = 1e-5


def _content_length(url: str, tries: int = 8) -> int:
    """File size from a HEAD request; the EBI server sometimes answers without a size, so retry."""
    import time
    for attempt in range(tries):
        out = subprocess.run(["curl", "-sIL", "--max-time", "60", url], capture_output=True, text=True).stdout
        sizes = [ln.split(":")[1] for ln in out.splitlines() if ln.lower().startswith("content-length")]
        if sizes:
            return int(sizes[-1])
        time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"no Content-Length from {url} after {tries} tries")


def _fetch_chunk(url: str, start: int, end: int, path: Path) -> None:
    """Download bytes [start, end] into `path`, appending after any bytes already there; retries until complete."""
    want = end - start + 1
    for attempt in range(60):
        have = path.stat().st_size if path.exists() else 0
        if have >= want:
            return
        with open(path, "ab") as fh:
            subprocess.run(["curl", "-sfL", "--connect-timeout", "30", "--speed-time", "45", "--speed-limit", "1000",
                            "-r", f"{start + have}-{end}", url], stdout=fh)
    raise RuntimeError(f"chunk {start}-{end} of {url} did not complete")


def download(url: str, dest: Path, n_chunks: int = 8) -> None:
    """Parallel range download with per-chunk resume (the EBI server is slow and stalls); skips a finished file."""
    if dest.exists():
        return
    from concurrent.futures import ThreadPoolExecutor
    size = _content_length(url)
    step = -(-size // n_chunks)
    spans = [(i * step, min((i + 1) * step, size) - 1) for i in range(n_chunks)]
    parts = [dest.with_name(f"{dest.name}.chunk{i}") for i in range(n_chunks)]
    with ThreadPoolExecutor(n_chunks) as ex:
        list(ex.map(lambda a: _fetch_chunk(url, a[0][0], a[0][1], a[1]), zip(spans, parts)))
    tmp = dest.with_name(dest.name + ".assembling")
    with open(tmp, "wb") as out:
        for part in parts:
            out.write(part.read_bytes()); part.unlink()
    assert tmp.stat().st_size == size, (tmp.stat().st_size, size)
    tmp.rename(dest)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    exp_path, out_path, done = OUT / "exposure_candidates.tsv.gz", OUT / "outcome_at_candidates.tsv.gz", OUT / "FETCH_DONE.txt"
    if done.exists():
        print("already fetched:", done.read_text().strip()); return
    tmp = OUT / "_download"; tmp.mkdir(exist_ok=True)

    exp_ok = OUT / "EXPOSURE_DONE.txt"
    if exp_ok.exists() and exp_path.exists():                 # exposure stage finished earlier: reuse it
        import pandas as pd
        keys = set(pd.read_csv(exp_path, sep="\t", usecols=["key"])["key"])
        msg_e = exp_ok.read_text().strip()
        print("exposure: reusing", exp_path, flush=True)
    else:
        print("exposure: downloading", EXPOSURE_URL, flush=True)
        exp_raw = tmp / "exposure.txt"; download(EXPOSURE_URL, exp_raw)
        keys, n_total, n_keep = set(), 0, 0
        with gzip.open(exp_path, "wt") as fo, open(exp_raw, encoding="utf-8", errors="replace") as fh:
            fo.write("key\tchr\tpos\teffect_allele\tother_allele\teaf\tbeta\tse\tp\tn\n")
            header = next(fh).split()
            assert header[:8] == ["markername", "allele1", "allele2", "freq1", "effect", "stderr", "pvalue", "direction"], header
            for line in fh:
                n_total += 1
                f = line.split()
                try:
                    p = float(f[6])
                except (ValueError, IndexError):
                    continue
                if p >= P_KEEP:
                    continue
                parts = f[0].split(":")
                if len(parts) < 2 or len(f[1]) != 1 or len(f[2]) != 1:      # biallelic SNPs only
                    continue
                key = f"{parts[0]}:{parts[1]}"
                keys.add(key); n_keep += 1
                fo.write("\t".join([key, parts[0], parts[1], f[1].upper(), f[2].upper(), f[3], f[4], f[5], f[6], f[9]]) + "\n")
        msg_e = f"exposure: {n_total:,} variants read, {n_keep:,} kept with p < {P_KEEP}"
        print(msg_e, flush=True)
        exp_raw.unlink()

        exp_ok.write_text(msg_e + "\n")
    print("outcome: downloading", OUTCOME_URL, flush=True)
    out_raw = tmp / "outcome.tsv.gz"; download(OUTCOME_URL, out_raw)
    n_total = n_keep = 0
    with gzip.open(out_path, "wt") as fo, gzip.open(out_raw, "rt") as fh:
        fo.write("key\teffect_allele\tother_allele\tbeta\tse\tp\n")
        header = next(fh).split()
        assert header == ["variant_id", "chromosome", "base_pair_location", "effect_allele", "other_allele", "beta",
                          "standard_error", "p_value"], header
        for line in fh:
            n_total += 1
            f = line.rstrip("\n").split("\t")
            key = f"{f[1]}:{f[2]}"
            if key in keys:
                fo.write("\t".join([key, f[3].upper(), f[4].upper(), f[5], f[6], f[7]]) + "\n"); n_keep += 1
    msg_o = f"outcome: {n_total:,} variants read, {n_keep:,} at exposure candidate positions"
    print(msg_o, flush=True)
    out_raw.unlink(); tmp.rmdir()
    done.write_text(msg_e + "\n" + msg_o + "\n")


if __name__ == "__main__":
    sys.exit(main())
