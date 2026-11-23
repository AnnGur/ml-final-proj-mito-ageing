"""Fit the GTEx skeletal-muscle age-group scorers and save them to models/.

    uv run python scripts/fit_scorers.py                     # muscle: pathways, mito_genes, all_genes
    uv run python scripts/fit_scorers.py lung mito_genes     # other tissue / feature set (not externally validated)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from mitoage import scoring  # noqa: E402

tissue = sys.argv[1] if len(sys.argv) > 1 else "muscle_skeletal"
feature_sets = sys.argv[2:] or ["pathways", "mito_genes", "all_genes"]
for fs in feature_sets:
    s = scoring.fit_scorer(tissue, fs)
    path = scoring.save_scorer(s)
    print(f"{tissue} {fs}: {s['params']} inner AUC {s['cv_auc_inner']:.3f} "
          f"genes {len(s['genes'])} n {s['n_young']}/{s['n_old']} -> {path} ({path.stat().st_size / 1e6:.2f} MB)")
