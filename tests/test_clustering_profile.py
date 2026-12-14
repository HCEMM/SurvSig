"""Check Remastered clustering defaults, live session migration and editable controls."""

import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.clustering_profile import ORIGINAL, PROFILE_KEY, REMASTERED
from survsig_remastered.embedding_parameters import embedding_defaults


_APP = """
import streamlit as st
from survsig_remastered.clustering_profile import discard_legacy_profile
from survsig_remastered.analysis_clustering import _axis_settings

discard_legacy_profile()
samples = st.number_input("Sample count", 8, 10205, 81, key="samples")
shape = (samples, 50)
st.session_state["s"] = _axis_settings(st.sidebar, shape)
st.session_state["g"] = _axis_settings(st.sidebar, shape[::-1], gene=True)
"""


@pytest.mark.parametrize("old_profile", [ORIGINAL, REMASTERED])
def test_existing_sessions_use_remastered_and_keep_individual_edits(old_profile):
    app = AppTest.from_string(_APP, default_timeout=15)
    app.session_state[PROFILE_KEY] = old_profile
    app.session_state["original:umap_neigh:4"] = 4
    app.session_state["original:gene_umap"] = 0.0
    app.session_state["original:min_clust"] = 2
    app.session_state["3d_chb_gene"] = False
    app.session_state["umap_neigh"] = 7
    app.run()
    assert not app.exception
    assert PROFILE_KEY not in app.session_state
    for key in ("original:umap_neigh:4", "original:gene_umap", "original:min_clust"):
        assert key not in app.session_state
    assert all(box.label != "Clustering profile" for box in app.selectbox)
    s, g = app.session_state["s"], app.session_state["g"]
    assert s.dimensions == 3 and g.dimensions == 2
    assert s.reduction_parameters["n_neighbors"] == 7
    assert g.reduction_parameters["n_neighbors"] == 15
    for axis in (s, g):
        assert axis.reduction_parameters["min_dist"] == 0.1
        assert axis.cluster_parameters["min_cluster_size"] == 5

    # Former defaults are still valid explicit overrides on either axis.
    app.number_input(key="umap_neigh").set_value(4)
    app.number_input(key="umap_md").set_value(0.)
    app.number_input(key="min_clust").set_value(2)
    app.button[0].click().run()
    app.toggle(key="3d_chb_gene").set_value(True).run()
    assert not app.exception
    s, g = app.session_state["s"], app.session_state["g"]
    assert s.reduction_parameters["n_neighbors"] == 4
    assert s.reduction_parameters["min_dist"] == 0
    assert s.cluster_parameters["min_cluster_size"] == 2
    assert g.cluster_parameters["min_cluster_size"] == 5


@pytest.mark.parametrize("correlation", [False, True])
def test_migrate_small_axis_defaults_including_hidden_coordinate_method(correlation):
    app = AppTest.from_string(_APP, default_timeout=15)
    app.session_state[PROFILE_KEY] = ORIGINAL
    app.session_state["samples"] = 19
    app.session_state["opt_dm"] = "Correlation" if correlation else "UMAP"
    app.session_state["_pot_clust_family"] = correlation
    app.session_state["_pot_clust_small_default"] = "Gaussian Mixture Model"
    choices = {False: "Gaussian Mixture Model", True: "DynamicTreeCut"}
    app.session_state["_pot_clust_choices"] = choices
    app.session_state["pot_clust"] = choices[correlation]
    app.run()
    assert not app.exception
    if correlation:
        assert app.session_state["s"].cluster_method == "DynamicTreeCut"
        app.selectbox(key="opt_dm").select("UMAP").run()
    assert app.session_state["s"].cluster_method == "K-means"
    app.selectbox(key="pot_clust").select("Gaussian Mixture Model").run()
    app.select_slider(key="lust_num").set_value(4).run()
    s = app.session_state["s"]
    assert (s.cluster_method, s.cluster_count) == ("Gaussian Mixture Model", 4)
    assert s.cluster_parameters == {
        "init_params": "k-means++", "covariance_type": "full", "tol": 1e-3,
        "reg_covar": 1e-6, "max_iter": 100, "n_init": 3,
    }


def test_remastered_embedding_defaults_match_both_form_axes():
    app = AppTest.from_string(_APP, default_timeout=15).run()
    for method in ("UMAP", "t-SNE", "PCA", "MDS", "PHATE", "NMF", "Correlation"):
        app.selectbox(key="opt_dm").select(method)
        app.selectbox(key="opt_dm_genes").select(method).run()
        assert not app.exception
        for axis, shape in (("s", (81, 50)), ("g", (50, 81))):
            settings = app.session_state[axis]
            assert settings.reduction_parameters == embedding_defaults(
                method, shape, settings.dimensions,
            )
    app.selectbox(key="opt_dm").select("NMF Clustering").run()
    assert app.session_state["s"].reduction_parameters["trials"] == 10
    app.number_input(key="tri_nmf").set_value(50)
    app.button[0].click().run()
    assert app.session_state["s"].reduction_parameters["trials"] == 50


def test_remastered_clustering_defaults_match_both_form_axes():
    app = AppTest.from_string(_APP, default_timeout=15).run()
    for method, expected in {
        "K-means": {"init": "k-means++", "max_iter": 300, "n_init": 10},
        "Gaussian Mixture Model": {"tol": 1e-3, "reg_covar": 1e-6, "n_init": 3},
        "Self-Organizing Map": {"updates": 500, "shuffle": True},
        "DynamicTreeCut": {"min_cluster_size": 5, "metric": "euclidean"},
        "Agglomerative Clustering": {"linkage": "ward", "metric": "euclidean"},
        "HDBSCAN": {"min_cluster_size": 5, "min_samples": 5, "cluster_selection_epsilon": 0.0},
        "OPTICS": {"cluster_method": "xi", "eps": 1.0},
    }.items():
        app.selectbox(key="pot_clust").select(method)
        app.selectbox(key="pot_clust_genes").select(method).run()
        assert not app.exception
        for axis in ("s", "g"):
            assert expected.items() <= app.session_state[axis].cluster_parameters.items()


@pytest.mark.parametrize("linkage", ["ward", "median", "centroid"])
def test_tree_form_shows_effective_distance_after_linkage_change(linkage):
    app = AppTest.from_string(_APP, default_timeout=15).run()
    app.selectbox(key="link_dct").select("complete")
    app.button[0].click().run()
    app.selectbox(key="dct_dist_2").select("cosine")
    app.button[0].click().run()
    assert app.session_state["s"].cluster_parameters["metric"] == "cosine"
    app.selectbox(key="link_dct").select(linkage)
    app.button[0].click().run()
    assert app.selectbox(key="dct_dist_2_euclidean").disabled
    assert app.selectbox(key="dct_dist_2_euclidean").value == "euclidean"
    assert app.session_state["s"].cluster_parameters["metric"] == "euclidean"


def test_original_reduction_values_and_estimator_bounds():
    def original(method, shape=(81, 50), *, gene=False):
        return embedding_defaults(method, shape, 3, original=True, gene=gene)

    assert original("UMAP", (60, 50))["n_neighbors"] == 3
    assert original("UMAP", (10_205, 50))["n_neighbors"] == 510
    assert original("PHATE", (10_205, 50))["n_pca"] == 50
    assert original("PHATE")["knn"] == original("PHATE")["n_pca"] == 4
    assert original("t-SNE")["init"] == "random"
    assert original("t-SNE", gene=True)["init"] == "pca"
    assert original("t-SNE")["perplexity"] == 40
    assert original("t-SNE", (8, 50))["perplexity"] == 5
    assert original("PCA")["tol"] == 0.1
    assert original("MDS")["max_iter"] == 1000 and original("MDS")["n_init"] == 4
    assert original("NMF")["tol"] == 1e-5 and original("NMF")["max_iter"] == 250
    assert original("NMF")["beta_loss"] == "frobenius"
    assert original("NMF", gene=True)["beta_loss"] == "kullback-leibler"
    assert original("NMF", gene=True)["solver"] == "mu"
