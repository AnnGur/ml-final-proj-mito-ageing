import numpy as np
import pandas as pd

from mitoage import cohorts as K, deconv as DC


def test_quantile_map_keeps_ranks_and_takes_reference_values():
    rng = np.random.default_rng(0)
    genes = [f"g{i}" for i in range(50)]
    G = pd.DataFrame(rng.normal(8, 2, (3, 50)), columns=genes)
    ref = pd.Series(rng.gamma(2, 2, 50), index=genes)
    Q = K.quantile_map(G, ref)
    for i in range(3):   # every sample has exactly the reference's values, in its own gene order
        assert np.allclose(np.sort(Q.iloc[i].values), np.sort(ref.values), atol=1e-5)
        assert (Q.iloc[i].rank().values == G.iloc[i].rank().values).all()


def test_calibrated_deconvolution_ranks_mixtures():
    rng = np.random.default_rng(1)
    genes = [f"g{i}" for i in range(60)]
    types = ["A", "B", "C"]
    prof = pd.DataFrame(rng.gamma(1, 1, (60, 3)) + 0.1, index=genes, columns=types)
    for j, t in enumerate(types):                       # 20 marker genes per type
        prof.iloc[20 * j: 20 * (j + 1), j] *= 30
    prof = prof / prof.sum() * 1e6
    markers = {t: genes[20 * j: 20 * (j + 1)] for j, t in enumerate(types)}
    comp = pd.Series([0.6, 0.3, 0.1], index=types)
    W = rng.dirichlet(30 * comp.values, 100)
    bias = rng.uniform(0.2, 5, 60)                      # gene-specific nucleus-vs-bulk factor, unknown to the method
    bulk = (W @ prof.T.values) * bias
    X = pd.DataFrame(np.log2(bulk + 1), columns=genes)
    F = DC.deconvolve_calibrated(X, prof, comp, markers)
    for j, t in enumerate(types):
        assert np.corrcoef(W[:, j], F[t])[0, 1] > 0.9
