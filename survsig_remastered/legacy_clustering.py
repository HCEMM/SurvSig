"""Clustering estimators for the Remastered sample and gene controls."""

from functools import lru_cache
from math import inf

import numpy as np
from minisom import MiniSom
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import pdist
from sklearn.cluster import HDBSCAN, OPTICS, AgglomerativeClustering, KMeans
from sklearn.mixture import GaussianMixture

from .clustering_parameters import EUCLIDEAN_LINKAGES, render_clustering_parameters
from .legacy_dynamic_tree_cut import cutree_hybrid
from .numerical_cache import cache_estimator

__all__ = ["fit_clustering", "render_clustering_parameters"]


def _kmeans(data, *, n_clusters, seed, init, tol, max_iter, algorithm, n_init):
    return KMeans(
        n_clusters=n_clusters, random_state=seed, init=init, tol=tol,
        max_iter=max_iter, algorithm=algorithm, n_init=n_init,
    ).fit_predict(data)


def _gmm(data, *, n_clusters, seed, init_params, covariance_type, tol, reg_covar, max_iter, n_init):
    model = GaussianMixture(
        n_components=n_clusters, random_state=seed, init_params=init_params,
        covariance_type=covariance_type, tol=tol, reg_covar=reg_covar,
        max_iter=max_iter, n_init=n_init,
    )
    return model.fit(data).predict(data)


def _agglomerative(data, *, n_clusters, linkage, metric):
    return AgglomerativeClustering(
        n_clusters=n_clusters, linkage=linkage, metric=metric, compute_distances=True,
    ).fit_predict(data)


def _som(data, *, n_clusters, seed, neighborhood_function, sigma, learning_rate, updates,
         activation_distance, topology, shuffle):
    values = np.asarray(data)
    map_shape = (1, n_clusters)
    model = MiniSom(
        *map_shape, values.shape[1], random_seed=seed, sigma=sigma, learning_rate=learning_rate,
        neighborhood_function=neighborhood_function, activation_distance=activation_distance,
        topology=topology,
    )
    model.random_weights_init(values)
    model.train(values, updates, random_order=shuffle)
    winners = np.array([model.winner(row) for row in values]).T
    return np.ravel_multi_index(winners, map_shape)


def _dtc(data, *, linkage_method, metric, min_cluster_size, deep_split, pam_stage):
    distances = pdist(data, metric)
    tree = linkage(distances, linkage_method)
    result = cutree_hybrid(
        tree, distances, minClusterSize=min_cluster_size, deepSplit=deep_split,
        pamStage=pam_stage, verbose=0,
    )
    # DynamicTreeCut can return an all-zero array when the cut finds no branches.
    labels = result["labels"] if isinstance(result, dict) else result
    return np.asarray(labels, dtype=int) - 1


def _hdbscan(data, *, metric, alpha, min_cluster_size, min_samples, cluster_selection_method,
             cluster_selection_epsilon, max_cluster_size, allow_single_cluster):
    return HDBSCAN(
        algorithm="auto", leaf_size=40, copy=False, metric=metric, alpha=alpha,
        min_cluster_size=min_cluster_size, min_samples=min_samples,
        cluster_selection_method=cluster_selection_method,
        cluster_selection_epsilon=cluster_selection_epsilon, max_cluster_size=max_cluster_size,
        allow_single_cluster=allow_single_cluster,
    ).fit_predict(data)


def _optics(data, *, metric, min_samples, cluster_method, eps=None, xi=0.05,
            min_cluster_size=None, max_eps=inf):
    return OPTICS(
        metric=metric, min_samples=min_samples, cluster_method=cluster_method,
        eps=eps, xi=xi, min_cluster_size=min_cluster_size, max_eps=max_eps,
    ).fit_predict(data)


_ESTIMATORS = {
    "K-means": _kmeans,
    "Gaussian Mixture Model": _gmm,
    "Agglomerative Clustering": _agglomerative,
    "Self-Organizing Map": _som,
    "DynamicTreeCut": _dtc,
    "HDBSCAN": _hdbscan,
    "OPTICS": _optics,
}
_FIXED_CLUSTER_COUNTS = {"K-means", "Gaussian Mixture Model", "Agglomerative Clustering", "Self-Organizing Map"}
_SEEDED = {"K-means", "Gaussian Mixture Model", "Self-Organizing Map"}


@lru_cache(maxsize=1)
def _estimators():
    # The settings CSV records every applied parameter, including cache hits.
    return {method: cache_estimator(estimator, f"{method} is calculating…")
            for method, estimator in _ESTIMATORS.items()}


def effective_clustering(method: str, dimensions: int, n_clusters: int | None, seed: int,
                         parameters: dict) -> dict:
    """Resolve estimator arguments independently of the cache and matrix contents."""
    settings = parameters.copy()
    if method in _FIXED_CLUSTER_COUNTS:
        settings["n_clusters"] = n_clusters
    if method in _SEEDED:
        settings["seed"] = seed

    if method == "K-means":
        settings["n_init"] = settings["n_init"] or "auto"
    elif method == "Gaussian Mixture Model":
        settings["n_init"] = settings["n_init"] or n_clusters
    elif method == "Agglomerative Clustering":
        if settings["linkage"] == "ward":
            settings["metric"] = "euclidean"
    elif method == "DynamicTreeCut":
        settings["linkage_method"] = settings.pop("linkage")
        if settings["linkage_method"] in EUCLIDEAN_LINKAGES:
            settings["metric"] = "euclidean"
    elif method == "HDBSCAN":
        if settings["metric"] == "haversine" and dimensions != 2:
            raise ValueError("Haversine distance requires exactly two coordinates.")
        if settings["cluster_selection_method"] == "leaf":
            settings["max_cluster_size"] = None
        else:
            settings["max_cluster_size"] = settings["max_cluster_size"] or None
            if settings["max_cluster_size"] and settings["max_cluster_size"] < settings["min_cluster_size"]:
                raise ValueError("Maximum cluster size must be at least the minimum cluster size.")
    elif method == "OPTICS":
        settings["max_eps"] = settings["max_eps"] or inf
        if settings["cluster_method"] == "dbscan":
            settings.pop("xi")
            settings.pop("min_cluster_size")
            if settings["eps"] > settings["max_eps"]:
                raise ValueError("DBSCAN epsilon cannot exceed the maximum reachability distance.")
        else:
            settings.pop("eps")
            settings["min_cluster_size"] = settings["min_cluster_size"] or None
            if settings["min_cluster_size"] == 1:
                raise ValueError("Minimum cluster size must be 0 or at least 2 for Xi extraction.")

    return settings


def fit_clustering(method: str, embedding, n_clusters: int | None, seed: int,
                   parameters: dict, *, gene: bool = False) -> np.ndarray:
    """Fit the selected method using all effective parameters as inputs to the cache."""
    settings = effective_clustering(method, embedding.shape[1], n_clusters, seed, parameters)
    try:
        fit = _estimators()[method]
    except KeyError:
        raise ValueError(f"Unknown clustering method: {method}") from None
    return fit(embedding, **settings)
