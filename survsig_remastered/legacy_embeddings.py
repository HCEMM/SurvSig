"""Clustering embeddings and sample consensus using the SurvSig defaults."""

from dataclasses import dataclass, field
from functools import lru_cache, wraps
from inspect import signature
from tempfile import TemporaryFile
from types import SimpleNamespace

import numpy as np
import pandas as pd
import streamlit as st
from bignmf.models.jnmf.integrative import IntegrativeJnmf
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.linalg import svd
from scipy.spatial.distance import squareform
from sklearn.decomposition import NMF, PCA
from sklearn.manifold import MDS, TSNE

from . import numerical_cache
from .embedding_parameters import NO_REDUCTION, embedding_defaults
from .numerical_cache import cache_estimator
from .umap_parallel import seeded_umap


def tsne_estimator(*, n_iter, **settings):
    iteration_parameter = "max_iter" if "max_iter" in signature(TSNE).parameters else "n_iter"
    return TSNE(**settings, **{iteration_parameter: n_iter})


def mds_estimator(*, metric, n_init=4, **settings):
    # Legacy callbacks omit n_init and retain their original four random starts.
    if "metric_mds" in signature(MDS).parameters:
        return MDS(metric_mds=metric, n_init=n_init, init="random", **settings)
    return MDS(metric=metric, n_init=n_init, **settings)


def _mahalanobis_coordinates(data):
    centered = np.array(data, dtype=np.float64, order="F", copy=True)
    centered -= centered.mean(axis=0)
    left, scales, right = svd(centered, full_matrices=False, overwrite_a=True)
    del right
    tolerance = scales[0] * max(centered.shape) * np.finfo(scales.dtype).eps
    rank = np.count_nonzero(scales > tolerance)
    if rank == 0:
        raise ValueError("Mahalanobis distance requires variation across observations.")
    # Euclidean distances here use the pseudoinverse of the original covariance.
    return left[:, :rank] * np.sqrt(len(centered) - 1)


def _umap_estimator(*, metric, **settings):
    if metric != "mahalanobis":
        return seeded_umap(metric=metric, **settings)
    model = seeded_umap(metric="euclidean", **settings)

    def fit_transform(data):
        return model.fit_transform(_mahalanobis_coordinates(data))

    return SimpleNamespace(fit_transform=fit_transform)


class _LabeledNmfConsensus(IntegrativeJnmf):
    def __init__(self, data, k, penalty):
        # bignmf requests machine epsilon for its input dtype.
        matrices = {field: matrix.astype(float, copy=False) for field, matrix in data.items()}
        super().__init__(matrices, k, penalty)

    def calc_consensus_matrices(self):
        # Only the sample-side consensus is displayed. The gene-side matrix
        # was already used for fitting and never leaves this callback.
        self.consensus_matrix_w = None
        self.consensus_column_ids = {}
        for field, consensus in self.consensus_matrix_h.items():
            # bignmf generates a symmetric co-membership matrix. Subtract on
            # its condensed upper triangle to avoid another square allocation.
            if not np.all(np.diagonal(consensus) == 1):
                raise ValueError("NMF produced non-unit sample self-similarities.")
            distances = squareform(consensus, checks=False)
            np.subtract(1.0, distances, out=distances)
            tree = linkage(distances, method="average")
            del distances
            order = leaves_list(tree)[::-1]
            self.consensus_matrix_h[field] = consensus[np.ix_(order, order)]
            self.consensus_column_ids[field] = self.h[field].columns[order]


def _nmf_consensus_callback(plot):
    def show_consensus(model, palette, _sample_ids, filename, panels, gene_clusters):
        return plot(
            model, palette, model.consensus_column_ids["sim1"], filename, panels, gene_clusters
        )

    return show_consensus


@_nmf_consensus_callback
def consensus_preview(model, colors, ordered_ids, _filename, panels, _paired):
    """Keep the original Plotly axes and matrix order. Exports are handled by the view."""
    import plotly.express as px

    frame = pd.DataFrame(model.consensus_matrix_h["sim1"])
    figure = px.imshow(frame, color_continuous_scale=colors, labels={"x": frame.empty, "color": "Similarity"},
                       x=ordered_ids, y=ordered_ids, title="Samples")
    font = dict(color="black")
    figure.update_xaxes(tickfont=font, title_font=font)
    figure.update_yaxes(tickfont=font, title_font=font)
    panels[0].plotly_chart(figure, width="stretch", theme=None)


@dataclass(frozen=True)
class _Consensus:
    key: tuple
    matrix: np.ndarray | None
    columns: pd.Index
    labels: pd.DataFrame
    trials: int
    created: float = field(default_factory=lambda: numerical_cache.monotonic())
    generation: object = field(default_factory=object)

    def result(self):
        model = SimpleNamespace(
            consensus_matrix_h={"sim1": self.matrix},
            consensus_column_ids={"sim1": self.columns.copy()},
            generation=self.generation,
            trials=self.trials,
        )
        return model, {"sim1": self.labels.copy()}


def _hold_consensus(matrix: np.ndarray, max_bytes: int) -> np.ndarray | None:
    """Keep one small immutable matrix or map one private, anonymous file."""
    if matrix.nbytes <= min(max_bytes, 16 * 1024**2):
        if not matrix.flags.owndata:
            matrix = matrix.copy()
        matrix.setflags(write=False)
        return matrix.view()
    # Keep disk use bounded even when a user supplies an unusually large cohort.
    # 1 GiB covers the full TCGA PanCancer consensus in float64.
    if matrix.nbytes <= 1024**3:
        try:
            with TemporaryFile() as output:
                matrix.tofile(output)
                return np.memmap(output, mode="r", dtype=matrix.dtype, shape=matrix.shape)
        except OSError:
            pass
    # Preserve the fitted assignments if the temporary volume is unavailable.
    return None


def _nmf_callback(nmf_clust, get_session_id):
    @wraps(nmf_clust)
    def cached_nmf(data, k, iter_nmf, tri_nmf, lamb_nmf):
        matrix = data["sim1"]
        cache = numerical_cache._session_cache()
        key = ()
        if cache is not None:
            cache.prune_expired()
            key = get_session_id(), cache.matrix_key(matrix), k, iter_nmf, tri_nmf, lamb_nmf
            if cache.active_consensus is not None and cache.active_consensus.key == key:
                return cache.active_consensus.result()
            cache.active_consensus = None

        with st.spinner("NMF Clustering is Calculating"):
            return fit(matrix, k, iter_nmf, tri_nmf, lamb_nmf, cache, key)

    def fit(matrix, k, iter_nmf, tri_nmf, lamb_nmf, cache, key):
        model, labels = nmf_clust({"sim1": matrix}, k, iter_nmf, tri_nmf, lamb_nmf)
        if model is None:
            raise RuntimeError("NMF clustering did not complete.")
        values = model.consensus_matrix_h["sim1"]
        columns = model.consensus_column_ids["sim1"]
        del model
        if cache is not None:
            values = _hold_consensus(values, cache.max_bytes)
        run = _Consensus(key, values, columns, labels["sim1"], tri_nmf)
        if cache is not None:
            cache.active_consensus = run
        return run.result()

    return cached_nmf


def _fit_nmf(data, k, iterations, trials, penalty):
    """Classify the last fit as in SurvSig, then order the consensus for plotting."""
    model = _LabeledNmfConsensus(data, k, penalty)
    model.run(trials, iterations)
    model.cluster_data()
    model.calc_consensus_matrices()
    return model, model.h_cluster


_cached_nmf = _nmf_callback(_fit_nmf, lambda: str(st.session_state.get("session_id", "")))


def _fit_embedding(data, method, dimensions, seed, settings):
    parameters = dict(settings)
    if method == "Correlation":
        return data.T.corr(method=parameters["method"].lower())

    standard = {"n_components": dimensions, "random_state": seed}
    if method == "UMAP":
        model = _umap_estimator(**standard, **parameters, compatibility_layout=True)
    elif method == "t-SNE":
        iterations = parameters.pop("max_iter")
        model = tsne_estimator(**standard, **parameters, n_iter=iterations)
    elif method == "PCA":
        model = PCA(**standard, **parameters, power_iteration_normalizer="auto")
    elif method == "MDS":
        model = mds_estimator(**standard, **parameters)
    elif method == "NMF":
        model = NMF(**standard, **parameters, alpha_H="same")
    elif method == "PHATE":
        from phate import PHATE

        model = PHATE(**standard, **parameters)
    else:
        raise ValueError(f"Unknown dimension reduction method {method!r}.")
    return model.fit_transform(data)


@lru_cache(maxsize=7)
def _cached_embedding(method):
    return cache_estimator(_fit_embedding, f"{method} Calculating...")


def effective_embedding(method, shape, dimensions, seed, parameters):
    """Resolve the actual projection once for both the estimator and its settings log."""
    observations, features = shape
    rank = min(observations, features)
    if observations < 2:
        raise ValueError("Dimension reduction requires at least two observations.")
    if method == NO_REDUCTION:
        # Preserve the hidden scatter coordinates used by the original raw-data option.
        seed = 42
        if features <= 3 and observations > 2:
            method, parameters = "UMAP", {"n_neighbors": min(3, observations - 1)}
        else:
            method, parameters = "PCA", {"tol": 1e-2, "whiten": True}

    settings = embedding_defaults(method, shape, dimensions) | parameters
    if method == "UMAP" and observations < 3:
        raise ValueError("UMAP requires at least three observations.")
    if method == "PHATE" and observations < 4:
        raise ValueError("PHATE requires at least four observations.")
    if method == "UMAP":
        if not 2 <= settings["n_neighbors"] < observations:
            raise ValueError("UMAP neighbors must be at least two and fewer than the observations.")
        if settings["min_dist"] > settings["spread"]:
            raise ValueError("UMAP spread must be at least the minimum distance.")
        if observations <= dimensions + 1:
            settings["init"] = "random"
    elif method == "t-SNE":
        if not 1 <= settings["perplexity"] < observations:
            raise ValueError("t-SNE perplexity must be positive and smaller than the number of observations.")
        if rank < dimensions:
            settings["init"] = "random"
    elif method == "PCA":
        dimensions = min(dimensions, rank)
        if settings["svd_solver"] == "arpack" and dimensions == rank:
            raise ValueError("PCA ARPACK requires fewer components than the smaller matrix dimension.")
    elif method == "PHATE":
        if not 2 <= settings["knn"] <= observations - 2:
            raise ValueError("PHATE neighbors must be at least two and at most the number of observations minus two.")
        if not 1 <= settings["n_pca"] <= min(features, observations - 1):
            raise ValueError("PHATE principal components exceed the available matrix dimensions.")
    elif method == "NMF":
        if rank < dimensions:
            settings["init"] = "random"
        if settings["beta_loss"] == "kullback-leibler":
            settings["solver"] = "mu"
        if settings["solver"] == "mu":
            settings["shuffle"] = False
    elif method == "Correlation":
        dimensions = seed = None

    return method, dimensions, seed, settings


def reduce_embedding(method, matrix, nmf_matrix, dimensions, seed, parameters, *, gene=False):
    """Reduce observation-by-feature data using the active, cached estimator."""
    method, dimensions, seed, settings = effective_embedding(method, matrix.shape, dimensions, seed, parameters)
    data = nmf_matrix if method == "NMF" else matrix
    return _cached_embedding(method)(data, method, dimensions, seed, tuple(sorted(settings.items())))


def fit_nmf_consensus(matrix, n_clusters, parameters):
    """Fit the sample consensus using the existing bounded NMF cache."""
    if not 2 <= n_clusters <= min(matrix.shape):
        raise ValueError("The number of NMF clusters must fit both matrix dimensions.")
    settings = embedding_defaults("NMF Clustering", matrix.shape, 2) | parameters
    return _cached_nmf(
        {"sim1": matrix}, n_clusters, settings["max_iter"], settings["trials"], settings["penalty"],
    )
