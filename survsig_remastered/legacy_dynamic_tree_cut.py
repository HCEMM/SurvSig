"""Keep the original DynamicTreeCut behavior with current SciPy."""

from functools import lru_cache

import numpy as np
from dynamicTreeCut import cutreeHybrid
from scipy.stats import rankdata

from .expression_heatmap import _bind
from .numerical_cache import cache_estimator


def _rankdata_for_tree_cut(values, *, method):
    ranks = rankdata(values, method=method)
    # DynamicTreeCut uses finite ordinal ranks directly as NumPy indices.
    return ranks.astype(np.intp, copy=False) if method == "ordinal" else ranks


cutree_hybrid = _bind(cutreeHybrid, rankdata=_rankdata_for_tree_cut)


@lru_cache(maxsize=2)
def dynamic_tree_cut_callbacks(*, gene: bool = False) -> dict:
    from Scripts import clust_dim_def, clustering

    if gene:
        estimator_name = "dtc_gene"
        callback_name = "perform_dtc_clustering_genes"
        logger = clust_dim_def.log_args_clust_gene
    else:
        estimator_name = "dtc"
        callback_name = "perform_dtc_clustering"
        logger = clust_dim_def.log_args_clust

    original = getattr(clust_dim_def, estimator_name).__wrapped__.__wrapped__
    estimator = _bind(original, cutreeHybrid=cutree_hybrid)
    # Keep a separate cache key from the legacy estimator's unadapted results.
    estimator.__module__ = __name__
    cached = cache_estimator(estimator, "Dynamic Cut Tree Clustering is Calculating")
    callback = _bind(
        getattr(clustering, callback_name), **{estimator_name: logger(cached)}
    )
    return {callback_name: callback}
