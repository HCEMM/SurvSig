"""Clustering previews preserve coordinates, downloads and independent heatmap limits."""
import json
from io import BytesIO
from unittest.mock import Mock

import numpy as np
import pytest
from PIL import Image
from streamlit.testing.v1 import AppTest

from survsig_remastered import analysis_clustering, large_data, static_cluster_scatter as static
from survsig_remastered.scatter_settings import ScatterStyle


def _dashboard():
    import numpy as np
    import pandas as pd
    import streamlit as st
    from survsig_remastered.analysis_clustering import _show_cluster_scatter
    from survsig_remastered.cluster_colors import cluster_palette

    n = st.session_state.get("n", 33)
    for dimensions, subject in ((2, "gene"), (3, "sample")):
        embedding = np.random.default_rng(42).normal(size=(n, dimensions))
        groups = np.where(np.arange(n) % 2, "A", "B")
        colors = cluster_palette(pd.Series(groups), axis=subject)
        _show_cluster_scatter(st.container(), embedding, groups, np.arange(n).astype(str), subject, colors,
                              f"{subject}.pdf")


@pytest.mark.parametrize("dimensions,n", [(2, 2001), (3, 5000)])
def test_static_scatter_preserves_points_and_style(dimensions, n):
    points = np.random.default_rng(42).normal(size=(n, dimensions))
    style = ScatterStyle(marker_size=4., outline_width=.5, outline_color="#CC8800", opacity=.55)
    fig = static._figure(points, ("S1",) * n, {"S1": "#339966"}, style, "Label")
    ax, = fig.axes
    dots, = ax.collections
    expected = dots.get_offsets() if dimensions == 2 else np.column_stack(dots._offsets3d)
    np.testing.assert_array_equal(expected, points)
    assert dots.get_sizes()[0] == 9.
    assert dots.get_linewidths()[0] == .375
    assert dots.get_alpha() == .55


def test_large_scatter_reuses_one_snapshot_per_axis_and_keeps_formats(monkeypatch):
    monkeypatch.setattr(large_data, "INTERACTIVE_POINT_LIMIT", 32)
    downloads = {}

    def capture(files, *, key, render_on_download):
        assert files.keys() == render_on_download.keys()
        downloads[key] = render_on_download

    renderer = Mock(wraps=static._render)
    monkeypatch.setattr(static, "_render", renderer)
    monkeypatch.setattr(static, "render_plot_downloads", capture)
    now = 5.
    monkeypatch.setattr(static, "monotonic", lambda: now)
    app = AppTest.from_function(_dashboard, default_timeout=15).run()
    assert not app.exception
    assert not app.get("plotly_chart") and len(app.get("image")) == 2
    assert not any(t.key.startswith("scatter_hover") for t in app.toggle)
    app.run()
    assert renderer.call_count == 2
    now += static.ML_CACHE_TTL_SECONDS
    app.run()
    assert renderer.call_count == 4
    assert set(downloads["scatter-2d:gene"]) == {"Download PNG", "Download PDF"}
    before = downloads["scatter-3d:sample"]
    assert set(before) == {"Download PNG", "Download PDF", "Download SVG"}
    assert before["Download PDF"]().startswith(b"%PDF")
    assert Image.open(BytesIO(before["Download PNG"]())).width == 1920
    app.slider(key="scatter_azimuth:sample").set_value(85).run()
    assert renderer.call_count == 7
    app.color_picker(key="scatter_cluster_color:sample:'A'").set_value("#158058").run()
    assert not app.exception
    assert b"#158058" in downloads["scatter-3d:sample"]["Download SVG"]()
    assert b"#158058" not in before["Download SVG"]()
    app.button(key="scatter_reset:sample").click().run()
    assert app.slider(key="scatter_azimuth:sample").value == ScatterStyle.azimuth


def test_switches_between_interactive_and_static_without_plotly_frames_on_large_views(monkeypatch):
    monkeypatch.setattr(large_data, "INTERACTIVE_POINT_LIMIT", 32)
    builder = Mock(wraps=analysis_clustering.scatter_3d)
    monkeypatch.setattr(analysis_clustering, "scatter_3d", builder)
    app = AppTest.from_function(_dashboard, default_timeout=15)
    for n in (32, 33, 32):
        app.session_state["n"] = n
        app.run()
        assert not app.exception
        assert len(app.get("plotly_chart")) == (2 if n == 32 else 0)
        assert len(app.get("image")) == (0 if n == 32 else 2)
    assert builder.call_count == 2


@pytest.mark.parametrize("n,mode", [(2000, "scatter"), (2001, "scattergl"),
                                    (3000, "scattergl"), (5000, "scattergl")])
def test_large_interactive_charts_reuse_geometry_and_one_export_per_axis(n, mode, monkeypatch):
    downloads = {}

    def capture(files, *, key, render_on_download):
        downloads[key] = render_on_download

    monkeypatch.setattr(analysis_clustering, "render_plot_downloads", capture)
    app = AppTest.from_function(_dashboard, default_timeout=15)
    app.session_state["n"] = n
    app.run()
    assert not app.exception
    cached = [app.session_state[key] for key in ("_cluster_scatter_2d:gene", "_cluster_scatter_3d:sample")]
    app.toggle(key="scatter_hover:gene").set_value(True).run()
    assert not app.exception
    assert app.session_state["_cluster_scatter_2d:gene"] is cached[0]
    assert app.session_state["_cluster_scatter_3d:sample"] is cached[1]
    gene, sample = [json.loads(chart.proto.spec) for chart in app.get("plotly_chart")]
    for chart, kind in ((gene, mode), (sample, "scatter3d")):
        assert {trace["type"] for trace in chart["data"]} == {kind}
        assert sum(len(trace["hovertext"]) for trace in chart["data"]) == n
    assert gene["layout"]["hovermode"] == "closest"
    assert sample["frames"] and all(not frame.get("data") for frame in sample["frames"])
    for key, fmt in (("scatter-2d:gene", "scatter"), ("scatter-3d:sample", "scatter3d")):
        exports = downloads[key]
        snapshot = exports["Download PDF"].func.__self__
        assert all(download.func.__self__ is snapshot for download in exports.values())
        assert not snapshot.frames
        assert all(trace.type == fmt for trace in snapshot.data)
        assert sum(len(trace.x) for trace in snapshot.data) == n


def _consensus():
    from types import SimpleNamespace
    import numpy as np
    import streamlit as st
    from survsig_remastered.analysis_clustering import nmf_consensus_download

    n = st.session_state.get("n", 2048)
    names = tuple(map(str, range(n)))
    model = SimpleNamespace(consensus_matrix_h={"sim1": np.eye(n, dtype=np.float32)}, trials=10,
                            consensus_column_ids={"sim1": names}, generation=n)

    def interactive(model, colors, samples, filename, panels, paired):
        # Check the rendering route without serializing four million cells in this test.
        import plotly.graph_objects as go
        panels[0].plotly_chart(go.Figure(go.Heatmap(z=model.consensus_matrix_h["sim1"][:2, :2])))

    nmf_consensus_download(interactive)(model, ("#0000FF", "#FFFFFF", "#FF0000"), names, "test.pdf", (), False)


def test_nmf_averages_only_above_2048_and_retains_full_resolution_download(monkeypatch):
    from survsig_remastered import nmf_preview

    files = {}
    monkeypatch.setattr(nmf_preview, "render_plot_downloads",
                        lambda paths, *, key, render_on_download: files.update(render_on_download))
    app = AppTest.from_function(_consensus, default_timeout=15)
    for n in (2000, 2001, 2048, 2049):
        app.session_state["n"] = n
        app.run()
        assert not app.exception
        if n == 2000:
            assert len(app.get("plotly_chart")) == 1
            assert not app.get("image")
            continue
        assert not app.get("plotly_chart")
        preview = app.session_state["_nmf_consensus_plot"][1]
        png = files["Download PNG"]()
        assert Image.open(BytesIO(png)).width > n
        assert (png == preview) == (n <= 2048)
        assert ("averages" in app.caption[-1].value) == (n > 2048)
