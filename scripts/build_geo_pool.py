"""Download and build the GEO muscle RNA-seq pool for notebook 34 (about 0.5 GB of downloads, cached).

    uv run python scripts/build_geo_pool.py
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import joblib  # noqa: E402

from mitoage import config as C, geo_pool  # noqa: E402

genes = list(joblib.load(ROOT / "models" / "living_muscle_mito_combined.joblib")["genes"])
X, S = geo_pool.build(genes, log=lambda m: print(m, flush=True))
C.DATA_PROCESSED.mkdir(parents=True, exist_ok=True)
X.to_parquet(C.DATA_PROCESSED / "geo_pool_expr.parquet")
S.to_csv(C.DATA_PROCESSED / "geo_pool_samples.csv")
print(f"pool: {len(X)} samples from {S['gse'].nunique()} series")
