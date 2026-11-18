"""Unsupervised tools from L4-L5: PCA, t-SNE, clustering, Isolation Forest (sample QC)."""
from __future__ import annotations

import pandas as pd
from sklearn.cluster import DBSCAN, AgglomerativeClustering, KMeans
from sklearn.decomposition import PCA
from sklearn.ensemble import IsolationForest
from sklearn.manifold import TSNE
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

from . import config as C


def pca_scores(X: pd.DataFrame, n_components: int = 10, scale: bool = False):
    """Returns (scores DataFrame, explained-variance ratio Series, fitted PCA)."""
    Xc = StandardScaler(with_std=scale).fit_transform(X)
    pca = PCA(n_components=n_components, random_state=C.RANDOM_STATE).fit(Xc)
    cols = [f"PC{i+1}" for i in range(pca.n_components_)]
    scores = pd.DataFrame(pca.transform(Xc), index=X.index, columns=cols)
    return scores, pd.Series(pca.explained_variance_ratio_, index=cols), pca


def tsne_embedding(X: pd.DataFrame, perplexity: float = 30, n_pcs: int = 30) -> pd.DataFrame:
    """t-SNE on the first PCs (standard practice: PCA first, then t-SNE)."""
    pcs, _, _ = pca_scores(X, n_components=min(n_pcs, X.shape[1], X.shape[0] - 1))
    emb = TSNE(perplexity=min(perplexity, (len(X) - 1) / 3), random_state=C.RANDOM_STATE,
               init="pca").fit_transform(pcs)
    return pd.DataFrame(emb, index=X.index, columns=["tSNE1", "tSNE2"])


def cluster_scan(Z: pd.DataFrame, k_values=range(2, 9)) -> pd.DataFrame:
    """K-means and Ward hierarchical clustering for several K: inertia + silhouette."""
    Zs = StandardScaler().fit_transform(Z)
    rows = []
    for k in k_values:
        km = KMeans(n_clusters=k, n_init=20, random_state=C.RANDOM_STATE).fit(Zs)
        hc = AgglomerativeClustering(n_clusters=k, linkage="ward").fit(Zs)
        rows.append({"k": k, "kmeans_inertia": km.inertia_,
                     "kmeans_silhouette": silhouette_score(Zs, km.labels_),
                     "ward_silhouette": silhouette_score(Zs, hc.labels_)})
    return pd.DataFrame(rows)


def cluster_labels(Z: pd.DataFrame, method: str = "kmeans", k: int = 3, eps: float = 2.0,
                   min_samples: int = 5) -> pd.Series:
    Zs = StandardScaler().fit_transform(Z)
    if method == "kmeans":
        lab = KMeans(n_clusters=k, n_init=20, random_state=C.RANDOM_STATE).fit_predict(Zs)
    elif method == "ward":
        lab = AgglomerativeClustering(n_clusters=k, linkage="ward").fit_predict(Zs)
    elif method == "dbscan":
        lab = DBSCAN(eps=eps, min_samples=min_samples).fit_predict(Zs)  # -1 = noise
    else:
        raise ValueError(method)
    return pd.Series(lab, index=Z.index, name=f"cluster_{method}")


def outlier_samples(Z: pd.DataFrame, contamination: float = 0.02) -> pd.Series:
    """Isolation Forest flags unusual samples (QC); True = flagged. Inspect, don't auto-drop."""
    iso = IsolationForest(n_estimators=500, contamination=contamination, random_state=C.RANDOM_STATE)
    flag = iso.fit_predict(StandardScaler().fit_transform(Z)) == -1
    return pd.Series(flag, index=Z.index, name="isoforest_outlier")
