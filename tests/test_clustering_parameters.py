import numpy as np
import pytest
from sklearn.cluster import OPTICS, KMeans
from sklearn.mixture import GaussianMixture
from streamlit.testing.v1 import AppTest

from survsig_remastered import legacy_clustering


@pytest.mark.parametrize("gene", [False, True])
def test_native_advanced_controls_keep_parameter_defaults_and_optics_fields_visible(gene):
    script = f"""
import streamlit as st
from survsig_remastered.legacy_clustering import render_clustering_parameters

method = st.selectbox("Method", ["K-means", "Gaussian Mixture Model", "OPTICS"])
with st.form("advanced"):
    st.session_state["parameters"] = render_clustering_parameters(st.container(), method, 40, gene={gene})
    st.form_submit_button("Apply")
"""
    app = AppTest.from_string(script).run()
    assert not app.exception
    expected_init_key = "km_init_genes" if gene else "km_init"
    assert app.selectbox(key=expected_init_key).value == "k-means++"
    assert app.session_state["parameters"] == {
        "init": "k-means++", "tol": 1e-4, "max_iter": 300, "algorithm": "lloyd", "n_init": 10,
    }

    app.selectbox[0].set_value("Gaussian Mixture Model").run()
    assert app.session_state["parameters"] == {
        "init_params": "k-means++", "covariance_type": "full", "tol": 1e-3,
        "reg_covar": 1e-6, "max_iter": 100, "n_init": 3,
    }
    covariance_key = "cov_typ_gene" if gene else "cov_typ"
    assert app.selectbox(key=covariance_key).options == ["full", "tied", "diag", "spherical"]

    app.selectbox[0].set_value("OPTICS").run()
    assert app.session_state["parameters"]["cluster_method"] == "xi"
    assert app.number_input(key="eps_opt_genes" if gene else "eps_opt").value == 1
    assert app.number_input(key="optics_xi_genes" if gene else "optics_xi").value == 0.05


def test_native_fit_uses_requested_initializations_covariance_and_optics_extraction():
    rng = np.random.default_rng(42)
    points = np.vstack([rng.normal(center, 0.3, (20, 2)) for center in (0, 3, 6)])

    kmeans = {"init": "k-means++", "tol": 1e-4, "max_iter": 300, "algorithm": "lloyd", "n_init": 10}
    actual = legacy_clustering.fit_clustering("K-means", points, 3, 42, kmeans)
    np.testing.assert_array_equal(actual, KMeans(n_clusters=3, random_state=42, **kmeans).fit_predict(points))

    mixture = {"init_params": "k-means++", "covariance_type": "diag", "tol": 1e-3, "reg_covar": 1e-6, "max_iter": 80, "n_init": 3}
    actual = legacy_clustering.fit_clustering("Gaussian Mixture Model", points, 3, 42, mixture)
    expected = GaussianMixture(n_components=3, random_state=42, **mixture).fit(points).predict(points)
    np.testing.assert_array_equal(actual, expected)

    optics = {"min_samples": 5, "metric": "euclidean", "cluster_method": "dbscan", "eps": 0.4,
                  "xi": 0.1, "min_cluster_size": 10, "max_eps": 0.0}
    actual = legacy_clustering.fit_clustering("OPTICS", points, None, 42, optics)
    expected = OPTICS(min_samples=5, cluster_method="dbscan", eps=0.4).fit_predict(points)
    np.testing.assert_array_equal(actual, expected)


def test_dynamic_tree_cut_euclidean_linkages_ignore_unrelated_form_metric():
    from scipy.cluster.hierarchy import linkage
    from scipy.spatial.distance import pdist

    from survsig_remastered.legacy_dynamic_tree_cut import cutree_hybrid

    rng = np.random.default_rng(42)
    points = np.vstack([rng.normal(center, 0.3, (8, 3)) for center in (0, 3, 6)])
    distances = pdist(points, "euclidean")
    expected = cutree_hybrid(
        linkage(distances, "ward"), distances, minClusterSize=4, deepSplit=2, pamStage=False,
    )["labels"] - 1
    actual = legacy_clustering.fit_clustering(
        "DynamicTreeCut", points, None, 42,
        {"linkage": "ward", "metric": "cosine", "min_cluster_size": 4, "deep_split": 2, "pam_stage": False},
    )
    np.testing.assert_array_equal(actual, expected)


def test_haversine_requires_two_coordinates():
    with pytest.raises(ValueError, match="two.*coordinates"):
        legacy_clustering.fit_clustering(
            "HDBSCAN", np.zeros((8, 3)), None, 42,
            {"metric": "haversine", "alpha": 1.0, "min_cluster_size": 2, "min_samples": 2,
                 "cluster_selection_method": "eom", "cluster_selection_epsilon": 0.0,
                 "max_cluster_size": 0, "allow_single_cluster": False},
        )
