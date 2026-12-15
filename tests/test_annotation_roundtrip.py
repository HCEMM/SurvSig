"""Switching sample grouping modes preserves each mode's applied controls."""

import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.sample_grouping import ANNOTATION_KEY, ANNOTATION_MODE, CLUSTER_MODE, GROUP_MODE_KEY


def _app():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.analysis_clustering import _axis_settings
    from survsig_remastered.clustering_preprocess import prepare_clustering
    from survsig_remastered.sample_grouping import grouping_controls, remember_settings

    samples = [f"Case{i}" for i in range(24)]
    matrix = pd.DataFrame(np.arange(12 * 24, dtype=float).reshape(12, 24), columns=samples)
    annotations = pd.DataFrame({"Subtype": ["A", "B"] * 12, "Stage": ["I", "II", "III"] * 8}, index=samples)
    if st.session_state.get("narrow"):
        matrix, annotations = matrix.iloc[:, :8], annotations.iloc[:8]
    prepared, seed = prepare_clustering(matrix, "demo")
    panel = st.sidebar.expander("Sample clustering")
    _, field, groups = grouping_controls(panel, annotations)
    settings = _axis_settings(panel, prepared.clustering.T.shape, annotation=field)
    remember_settings(settings, prepared.clustering.T.shape)
    st.session_state["applied"] = (settings, seed, *prepared.revision[-2:])
    st.session_state["groups"] = groups.tolist() if groups is not None else None


def _switch(app, mode):
    app.segmented_control(key=GROUP_MODE_KEY).set_value(mode).run()
    assert not app.exception and not app.error
    assert app.segmented_control(key=GROUP_MODE_KEY).value == mode


def test_return_after_filtering_keeps_valid_controls_only():
    app = AppTest.from_function(_app, default_timeout=15).run()
    app.selectbox(key="pot_clust").select("K-means").run()
    app.select_slider(key="lust_num").set_value(12)
    app.number_input(key="km_n_init").set_value(17)
    app.button[0].click().run()
    _switch(app, ANNOTATION_MODE)
    app.session_state["narrow"] = True
    app.run()
    _switch(app, CLUSTER_MODE)
    settings = app.session_state["applied"][0]
    assert 2 <= settings.cluster_count <= 8
    assert settings.cluster_parameters["n_init"] == 17
    assert settings.reduction_parameters["n_neighbors"] < 8


def test_round_trip_restores_advanced_parameters_and_scaling_for_each_mode():
    app = AppTest.from_function(_app, default_timeout=15).run()
    assert not app.exception
    assert app.segmented_control(key=GROUP_MODE_KEY).value == CLUSTER_MODE
    app.selectbox(key="pot_clust").select("K-means").run()
    app.select_slider(key="lust_num").set_value(4)
    app.number_input(key="clustering_seed").set_value(173)
    app.toggle(key="z_score_toggle_clustering").set_value(False)
    app.number_input(key="umap_neigh").set_value(8)
    app.number_input(key="umap_md").set_value(0.25)
    app.selectbox(key="umap_metr").select("cosine")
    app.selectbox(key="km_init").select("random")
    app.number_input(key="km_n_init").set_value(17)
    app.button[0].click().run()
    assert not app.exception
    clustered = app.session_state["applied"]
    axis = clustered[0]
    assert clustered[1:] == (173, False, True)
    assert (axis.reduction, axis.dimensions, axis.cluster_method, axis.cluster_count) == ("UMAP", 3, "K-means", 4)
    assert axis.reduction_parameters["n_neighbors"] == 8
    assert axis.reduction_parameters["min_dist"] == 0.25
    assert axis.reduction_parameters["metric"] == "cosine"
    assert axis.cluster_parameters["init"] == "random" and axis.cluster_parameters["n_init"] == 17

    _switch(app, ANNOTATION_MODE)
    assert not any(box.key == "pot_clust" for box in app.selectbox)
    app.selectbox(key=ANNOTATION_KEY).select("Stage")
    app.selectbox(key="opt_dm").select("PCA")
    app.toggle(key="3d_chb").set_value(False)
    app.number_input(key="clustering_seed").set_value(917)
    app.toggle(key="z_score_toggle_clustering").set_value(True)
    app.toggle(key="z_score_toggle_heatmap_heatmap").set_value(False).run()
    app.selectbox(key="svd_solver").select("full")
    app.selectbox(key="white").select(True)
    app.button[0].click().run()
    assert not app.exception
    annotated = app.session_state["applied"]
    axis = annotated[0]
    assert annotated[1:] == (917, True, False)
    assert (axis.reduction, axis.dimensions, axis.annotation) == ("PCA", 2, "Stage")
    assert axis.reduction_parameters["svd_solver"] == "full" and axis.reduction_parameters["whiten"]
    assert axis.cluster_method is None and axis.cluster_count is None and axis.cluster_parameters == {}

    _switch(app, CLUSTER_MODE)
    assert app.session_state["applied"] == clustered
    assert app.session_state["groups"] is None
    _switch(app, ANNOTATION_MODE)
    assert app.session_state["applied"] == annotated
    assert app.session_state["groups"] == ["I", "II", "III"] * 8


@pytest.mark.parametrize("method", ["NMF Clustering", "Correlation"])
def test_matrix_methods_recover_their_settings_after_annotation(method):
    app = AppTest.from_function(_app, default_timeout=15).run()
    app.selectbox(key="opt_dm").select(method).run()
    if method == "NMF Clustering":
        app.select_slider(key="nmf_num_clust").set_value(5)
        app.number_input(key="tri_nmf").set_value(23)
        app.color_picker(key="top_color").set_value("#386AB1")
    else:
        app.selectbox(key="corr_sample").select("Pearson")
        app.number_input(key="dtc_deep_split").set_value(3)
    app.button[0].click().run()
    assert not app.exception
    clustered = app.session_state["applied"]
    assert clustered[0].reduction == method
    if method == "NMF Clustering":
        assert clustered[0].cluster_count == 5
        assert clustered[0].reduction_parameters["trials"] == 23
        assert clustered[0].consensus_colors[-1] == "#386AB1"
    else:
        assert clustered[0].reduction_parameters["method"] == "Pearson"
        assert clustered[0].cluster_parameters["deep_split"] == 3

    _switch(app, ANNOTATION_MODE)
    assert "NMF Clustering" not in app.selectbox(key="opt_dm").options
    app.selectbox(key="opt_dm").select("Correlation").run()
    app.selectbox(key="corr_sample").select("Spearman")
    app.button[0].click().run()
    annotated = app.session_state["applied"]
    assert annotated[0].reduction_parameters == {"method": "Spearman"}
    assert annotated[0].annotation == "Subtype"
    _switch(app, CLUSTER_MODE)
    assert app.session_state["applied"] == clustered
    _switch(app, ANNOTATION_MODE)
    assert app.session_state["applied"] == annotated
