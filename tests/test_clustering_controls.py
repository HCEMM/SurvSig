import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.clustering_controls import consensus_cluster_counts


@pytest.mark.parametrize(
    ("shape", "expected"),
    [((8, 4), (2, 3, 4)), ((36, 12), tuple(range(2, 13))), ((10_220, 5_000), tuple(range(2, 16)))],
)
def test_nmf_consensus_cluster_count_is_bounded_by_matrix_rank(shape, expected):
    assert consensus_cluster_counts(shape) == expected


def test_sidebar_uses_independent_methods_and_valid_cluster_counts():
    app = AppTest.from_string("""
from survsig_remastered.clustering_controls import clustering_controls
import streamlit as st

clustering_controls(st.container(), "UMAP", 10_220)
clustering_controls(st.container(), "UMAP", 50, gene=True)
""").run()

    assert not app.exception
    assert app.selectbox(key="pot_clust").value == "DynamicTreeCut"
    assert app.selectbox(key="pot_clust_genes").value == "DynamicTreeCut"
    assert not app.select_slider
    app.selectbox(key="pot_clust").set_value("K-means").run()
    assert app.select_slider(key="lust_num").value == 2
    app.selectbox(key="pot_clust_genes").set_value("Gaussian Mixture Model")
    app.run()
    assert not app.exception
    assert app.selectbox(key="pot_clust").value == "K-means"
    assert app.select_slider(key="genes_clust_num").value == 2


def test_small_coordinate_inputs_keep_a_supported_default():
    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.clustering_controls import clustering_controls

clustering_controls(st.container(), "UMAP", 19)
""").run()

    method = app.selectbox(key="pot_clust")
    assert method.value == "K-means"
    assert "DynamicTreeCut" not in method.options


def test_correlation_starts_with_tree_cut_and_restores_coordinate_choice():
    app = AppTest.from_string("""
from survsig_remastered.clustering_controls import clustering_controls
import streamlit as st

reduction = st.radio("Reduction", ("UMAP", "PCA", "Correlation"))
clustering_controls(st.container(), reduction, 36)
""").run()

    app.selectbox(key="pot_clust").set_value("Gaussian Mixture Model").run()
    app.radio[0].set_value("PCA").run()
    assert app.selectbox(key="pot_clust").value == "Gaussian Mixture Model"
    app.radio[0].set_value("Correlation").run()
    assert app.selectbox(key="pot_clust").value == "DynamicTreeCut"
    app.radio[0].set_value("UMAP").run()
    assert app.selectbox(key="pot_clust").value == "Gaussian Mixture Model"
