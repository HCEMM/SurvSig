"""The sidebar, result captions and plots describe the same inputs."""
import numpy as np
from streamlit.testing.v1 import AppTest


def test_controls_share_the_sidebar_and_advanced_values_require_submit():
    app = AppTest.from_string("""
import streamlit as st
import pandas as pd
from survsig_remastered.analysis_clustering import _axis_settings
from survsig_remastered.clustering_preprocess import prepare_clustering

sample = st.sidebar.expander("Sample clustering")
gene = st.sidebar.expander("Gene clustering")
matrix = pd.DataFrame([[2., 4., 7., 8.]])
prepare_clustering(matrix, "demo")
st.session_state["s"] = _axis_settings(sample, (81, 50))
st.session_state["g"] = _axis_settings(gene, (50, 81), gene=True, uploaded=True)
""", default_timeout=20).run()
    assert not app.exception
    assert [box.label for box in app.sidebar.expander] == ["Sample clustering", "Gene clustering", "Seed & scaling"]
    assert "Clustering profile" not in {box.label for box in app.sidebar.selectbox}
    assert not app.main.number_input and not app.main.selectbox
    assert app.sidebar.number_input(key="clustering_seed").value == 42
    assert app.sidebar.toggle(key="z_score_toggle_clustering").value
    assert app.sidebar.toggle(key="z_score_toggle_heatmap_heatmap").value
    assert [button.label for button in app.sidebar.button] == ["Apply sample settings", "Apply gene settings"]
    assert app.session_state["g"].cluster_method is None
    app.sidebar.number_input(key="umap_neigh").set_value(7)
    app.sidebar.button[0].click().run()
    assert app.session_state["s"].reduction_parameters["n_neighbors"] == 7
    assert app.session_state["g"].reduction_parameters["n_neighbors"] == 15


def test_result_metadata_for_uploaded_groups_and_partial_survival():
    from survsig_remastered.analysis_clustering import _axis_caption, _scaling_caption, _survival_caption

    assert _axis_caption(50, "UMAP", 3, "Groups from NE50", gene=True) == "50 genes · UMAP 3D · Groups from NE50"
    assert _axis_caption(81, "Correlation", 2, "DynamicTreeCut") == "81 samples · Correlation · DynamicTreeCut"
    assert _scaling_caption(True, True) == "Z-score on"
    assert _scaling_caption(True, False) == "Z-score for clustering only"
    assert _scaling_caption(False, True) == "Z-score for heatmap only"
    assert _scaling_caption(False, False) == "Z-score off"
    assert _survival_caption(81, 77, 48) == "77 of 81 samples · 48 events · 4 missing endpoints"
    assert _survival_caption(22, 21, 1) == "21 of 22 samples · 1 event · 1 missing endpoint"
    assert _survival_caption(22, 22, 0) == "22 of 22 samples · 0 events"


def test_repeated_camera_orbits_keep_playback_and_data_without_duplicate_frames():
    from survsig_remastered.clustering_scatter import scatter_3d

    matrix = np.arange(15).reshape(5, 3)
    labels = ["S2", "S1", "S1", "S2", "S3"]
    figure = scatter_3d(matrix, labels, list("ABCDE"))
    assert [trace.name for trace in figure.data] == ["S1", "S2", "S3"]
    for trace in figure.data:
        assert trace.marker.size == 12.5
        for row, name in zip(zip(trace.x, trace.y, trace.z), trace.hovertext, strict=True):
            i = "ABCDE".index(name)
            assert trace.name == labels[i]
            np.testing.assert_array_equal(row, matrix[i])
    assert len(figure.frames) == 300
    play, pause = figure.layout.updatemenus[0].buttons
    assert (play.label, pause.label) == ("Play", "Pause")
    assert tuple(play.args[0]) == tuple(frame.name for frame in figure.frames) * 10
    assert play.args[1]["frame"]["duration"] == 50
    for i, frame in enumerate(figure.frames):
        eye = frame.layout.scene.camera.eye
        angle = 2*np.pi*i/300
        np.testing.assert_allclose([eye.x, eye.y, eye.z], [2.5*np.cos(angle), 2.5*np.sin(angle), .5], atol=1e-14)


def test_survival_and_scatter_color_menus_share_labels_and_reset_without_key_collisions():
    app = AppTest.from_string("""
import pandas as pd
import streamlit as st
from survsig_remastered.cluster_colors import cluster_palette, cluster_color_menu
groups = cluster_palette(pd.Series(["S1", "S2"]), axis="sample")
cluster_color_menu("sample", groups)
cluster_color_menu("sample", groups, editor="survival")
""").run()
    assert not app.exception
    scatter = "scatter_cluster_color:sample:'S1'"
    survival = "survival_cluster_color:sample:'S1'"
    app.color_picker(key=survival).set_value("#164C77").run()
    assert app.color_picker(key=scatter).value == "#164C77"
    app.color_picker(key=scatter).set_value("#EA3546").run()
    assert app.color_picker(key=survival).value == "#EA3546"
    app.button(key="cluster_colors_reset:survival:sample").click().run()
    assert app.color_picker(key=scatter).value == app.color_picker(key=survival).value == "#E41A1C"


def test_preview_cache_expires_between_reruns(monkeypatch):
    from survsig_remastered import analysis_clustering as cluster
    import plotly.graph_objects as go

    def draw(panel):
        panel.plotly_chart(go.Figure(go.Scatter(x=[0], y=[1])))

    clock = [0]
    monkeypatch.setattr(cluster, "monotonic", lambda: clock[0])
    monkeypatch.setattr(cluster.st, "session_state", {})
    first, _ = cluster._cached_plot("demo", "same", draw)
    clock[0] = cluster.ML_CACHE_TTL_SECONDS - 1
    assert cluster._cached_plot("demo", "same", draw)[0] is first
    clock[0] += 1
    assert cluster._cached_plot("demo", "same", draw)[0] is not first
