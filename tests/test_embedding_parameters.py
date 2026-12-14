import numpy as np
import pandas as pd
import pytest

from survsig_remastered import legacy_embeddings, numerical_cache
from survsig_remastered.embedding_parameters import (
    embedding_defaults,
    embedding_method_options,
    render_embedding_parameters,
)


@pytest.mark.parametrize("shape", [(10205, 5000), (12, 36)])
def test_umap_defaults_match_axis_size(shape):
    settings = embedding_defaults("UMAP", shape, 3)
    assert settings == {
        "n_neighbors": min(15, shape[0] - 1),
        "min_dist": 0.1,
        "metric": "euclidean",
        "init": "spectral",
        "spread": 1.0,
        "n_epochs": None,
    }


def test_defaults_for_small_samples_and_narrow_features():
    assert embedding_defaults("UMAP", (3, 10), 3)["init"] == "random"
    assert embedding_defaults("t-SNE", (4, 2), 3)["init"] == "random"
    assert embedding_defaults("t-SNE", (4, 10), 3)["perplexity"] == 2
    assert embedding_defaults("t-SNE", (3, 10), 2)["perplexity"] == 2
    assert embedding_defaults("t-SNE", (2, 10), 2)["perplexity"] == 1
    assert embedding_defaults("t-SNE", (1000, 100), 3)["perplexity"] == 30
    assert embedding_defaults("PHATE", (20, 2), 2)["n_pca"] == 2
    assert embedding_defaults("PHATE", (20, 200), 2)["n_pca"] == 19
    assert embedding_defaults("PHATE", (10205, 5000), 2)["n_pca"] == 100
    assert embedding_defaults("PHATE", (4, 10), 2)["knn"] == 2
    assert "PHATE" not in embedding_method_options((3, 10))
    assert embedding_defaults("NMF", (32, 2), 3)["init"] == "random"


def test_costlier_defaults_are_explicit_and_editable():
    shape = (36, 16)
    assert embedding_defaults("MDS", shape, 2) == {
        "metric": True, "max_iter": 300, "eps": 1e-4, "n_init": 1,
    }
    assert embedding_defaults("NMF", shape, 2) == {
        "max_iter": 300, "tol": 1e-4, "init": "nndsvda", "beta_loss": "frobenius",
        "solver": "cd", "shuffle": False, "alpha_W": 0.0,
    }
    assert embedding_defaults("NMF Clustering", shape, 2) == {
        "max_iter": 100, "trials": 10, "penalty": 0.01,
    }
    assert embedding_defaults("Correlation", shape, 2) == {"method": "Spearman"}
    assert embedding_defaults("PCA", shape, 2) == {
        "svd_solver": "auto", "whiten": False, "tol": 0.0,
    }
    assert "NMF Clustering" in embedding_method_options(shape)
    assert "NMF Clustering" not in embedding_method_options(shape, gene=True)
    assert "NMF Clustering" not in embedding_method_options((3, 10))
    assert "PCA" in embedding_method_options((36, 2))
    assert "PCA" not in embedding_method_options((36, 1))
    assert "Correlation" not in embedding_method_options((36, 3))


def test_umap_uses_seeded_path_and_separate_cache_entries_for_parameters(monkeypatch):
    matrix = pd.DataFrame(np.arange(32.0).reshape(8, 4))
    cache = numerical_cache.NumericalCache()
    monkeypatch.setattr(numerical_cache, "_session_cache", lambda: cache)
    calls = []

    def seeded_umap(**settings):
        calls.append(settings)
        return type("Estimator", (), {"fit_transform": lambda self, data: data.to_numpy()[:, :2]})()

    monkeypatch.setattr(legacy_embeddings, "seeded_umap", seeded_umap)
    settings = embedding_defaults("UMAP", matrix.shape, 2)
    assert legacy_embeddings.reduce_embedding("UMAP", matrix, matrix, 2, 73, settings).shape == (8, 2)
    assert legacy_embeddings.reduce_embedding("UMAP", matrix, matrix, 2, 73, settings).shape == (8, 2)
    legacy_embeddings.reduce_embedding("UMAP", matrix, matrix, 2, 73, dict(settings, n_epochs=100))
    assert len(calls) == 2
    assert calls[0]["random_state"] == 73 and calls[0]["n_neighbors"] == 7
    assert calls[0]["compatibility_layout"] is True
    assert calls[1]["n_epochs"] == 100


def test_reduce_pca_uses_valid_dimensions_and_correlation_keeps_ids():
    matrix = pd.DataFrame([[2.0, 1.0], [1.0, 2.0], [2.0, 3.0]], index=["a", "b", "c"])
    pca = legacy_embeddings.reduce_embedding(
        "PCA", matrix, matrix, 3, 42, embedding_defaults("PCA", matrix.shape, 3)
    )
    assert pca.shape == (3, 2)
    correlation = legacy_embeddings.reduce_embedding(
        "Correlation", matrix, matrix, 3, 42, {"method": "Pearson"}
    )
    pd.testing.assert_frame_equal(correlation, matrix.T.corr())


def test_nmf_kl_keeps_previous_cd_controls_but_resolves_valid_solver(monkeypatch):
    matrix = pd.DataFrame(np.arange(32.0).reshape(8, 4))
    calls = []

    def nmf(**settings):
        calls.append(settings)
        return type("Estimator", (), {"fit_transform": lambda self, data: data.to_numpy()[:, :2]})()

    monkeypatch.setattr(legacy_embeddings, "NMF", nmf)
    settings = embedding_defaults("NMF", matrix.shape, 2)
    settings.update(beta_loss="kullback-leibler", solver="cd", shuffle=True)
    legacy_embeddings.reduce_embedding("NMF", matrix, matrix, 2, 42, settings)
    assert calls[0]["solver"] == "mu" and calls[0]["shuffle"] is False
    assert calls[0]["beta_loss"] == "kullback-leibler"


def test_correlation_cache_ignores_seed_and_display_dimensions(monkeypatch):
    matrix = pd.DataFrame([[2.0, 1.0], [1.0, 2.0], [2.0, 3.0]], index=["a", "b", "c"])
    cache = numerical_cache.NumericalCache()
    monkeypatch.setattr(numerical_cache, "_session_cache", lambda: cache)
    for dimensions, seed in ((2, 42), (3, 75)):
        legacy_embeddings.reduce_embedding("Correlation", matrix, matrix, dimensions, seed, {"method": "Pearson"})
    assert len(cache.cache) == 1
    legacy_embeddings.reduce_embedding("Correlation", matrix, matrix, 2, 42, {"method": "Spearman"})
    assert len(cache.cache) == 2


def test_inherited_neighbor_setting_is_clamped_when_observation_axis_shrinks():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.embedding_parameters import render_embedding_parameters
observations = st.number_input("Observations", 3, 1000, 1000, key="observations")
render_embedding_parameters(st, "UMAP", (observations, 16), 2)
""").run()
    assert not app.exception
    assert app.number_input(key="umap_neigh").value == 15
    app.number_input(key="umap_neigh").set_value(50)
    app.number_input(key="observations").set_value(10).run()
    assert not app.exception
    assert app.number_input(key="umap_neigh").value == 9


@pytest.mark.parametrize("old_distance,expected_neighbors,expected_distance", [(0.0, 15, 0.1), (0.25, 510, 0.25)])
def test_umap_migrates_only_the_legacy_default_pair(old_distance, expected_neighbors, expected_distance):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.embedding_parameters import render_embedding_parameters
render_embedding_parameters(st, "UMAP", (10205, 5000), 3)
""")
    app.session_state["umap_neigh"] = 510
    app.session_state["umap_md"] = old_distance
    app.run()
    assert not app.exception
    assert app.number_input(key="umap_neigh").value == expected_neighbors
    assert app.number_input(key="umap_md").value == expected_distance
    app.number_input(key="umap_neigh").set_value(510)
    app.number_input(key="umap_md").set_value(0.0).run()
    assert app.number_input(key="umap_neigh").value == 510
    assert app.number_input(key="umap_md").value == 0.0


@pytest.mark.parametrize("method", ["UMAP", "t-SNE", "PCA", "MDS", "NMF", "PHATE", "Correlation", "NMF Clustering"])
def test_form_controls_supply_the_estimator_defaults(method):
    class Panel:
        def subheader(self, label):
            pass

        def number_input(self, label, min_value, max_value, value, **kwargs):
            assert min_value <= value <= max_value
            return value

        def selectbox(self, label, options, *, index, **kwargs):
            return options[index]

        def toggle(self, label, *, value, **kwargs):
            return value

        def select_slider(self, label, *, options, value, **kwargs):
            assert value in options
            return value

    shape = (36, 16)
    assert render_embedding_parameters(Panel(), method, shape, 2) == embedding_defaults(method, shape, 2)


def test_umap_mahalanobis_uses_covariance_distances_for_singular_wide_input(monkeypatch):
    from scipy.spatial.distance import pdist

    independent = np.random.default_rng(42).normal(size=(9, 2))
    data = np.column_stack((independent, 3 * independent[:, 0], independent.sum(axis=1), np.ones(9)))
    matrix = pd.DataFrame(data)
    inverse = np.linalg.pinv(np.cov(data, rowvar=False))
    expected = pdist(data, metric="mahalanobis", VI=inverse)

    class Estimator:
        def fit_transform(self, values):
            assert values.shape == (9, 2)
            np.testing.assert_allclose(pdist(values), expected, rtol=1e-12, atol=1e-12)
            return values

    def seeded_umap(**kwargs):
        assert kwargs["metric"] == "euclidean"
        assert kwargs["random_state"] == 42
        return Estimator()

    monkeypatch.setattr(legacy_embeddings, "seeded_umap", seeded_umap)
    settings = embedding_defaults("UMAP", matrix.shape, 2) | {"metric": "mahalanobis"}
    assert legacy_embeddings.reduce_embedding("UMAP", matrix, matrix, 2, 42, settings).shape == (9, 2)
