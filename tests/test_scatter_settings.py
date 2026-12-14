import plotly.graph_objects as go
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.scatter_settings import ScatterStyle, style_scatter


@pytest.mark.parametrize(
    ("trace_type", "legacy_size", "legacy_opacity"),
    [(go.Scatter, 15, 0.85), (go.Scatter3d, 12.5, 1)],
)
def test_automatic_style_preserves_marker_size_with_opaque_cluster_color(trace_type, legacy_size, legacy_opacity):
    figure = go.Figure(trace_type(
        name="S1", mode="markers", marker={
            "size": legacy_size, "opacity": legacy_opacity, "symbol": "diamond",
            "line": {"width": 2, "color": "black"},
        },
    ))

    style_scatter(figure, {"S1": "#214C55"}, ScatterStyle())

    trace = figure.data[0]
    assert trace.marker.size == legacy_size
    assert trace.marker.opacity == 1
    assert trace.marker.color == "#214C55"
    assert trace.marker.line.width == 2
    assert trace.marker.line.color == "#000000"
    assert trace.marker.symbol == "diamond"
    assert trace.name == "S1"


def test_scatter_style_changes_only_markers_of_matching_traces():
    figure = go.Figure(
        [
            go.Scatter(name="G2", x=[1], y=[2], mode="markers", marker_color="red"),
            go.Scatter(name="G1", x=[0], y=[1], mode="markers", marker_color="blue"),
            go.Scatter(name="Guide", x=[1, 2], y=[2, 3], mode="lines", line_color="gray"),
        ]
    )
    figure.update_layout(title="Genes", hovermode=False, legend_title_text="Clusters")
    figure.frames = [go.Frame(layout=dict(scene_camera_eye=dict(x=1.5, y=2, z=1)))]
    layout = figure.layout.to_plotly_json()
    frames = [frame.to_plotly_json() for frame in figure.frames]
    guide = figure.data[2].to_plotly_json()
    style = ScatterStyle(marker_size=7.5, outline=False, outline_width=4, outline_color="#CCAA11", opacity=0.85)

    style_scatter(figure, {"G2": "#224455"}, style)

    assert [trace.name for trace in figure.data] == ["G2", "G1", "Guide"]
    assert [trace.marker.color for trace in figure.data[:2]] == ["#224455", "blue"]
    for trace in figure.data[:2]:
        assert trace.marker.size == 7.5
        assert trace.marker.line.width == 0
        assert trace.marker.line.color == "#CCAA11"
        assert trace.marker.opacity == 0.85
    assert figure.data[2].to_plotly_json() == guide
    assert figure.layout.to_plotly_json() == layout
    assert [frame.to_plotly_json() for frame in figure.frames] == frames


def test_marker_controls_keep_sample_and_gene_values_in_their_respective_menus():
    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.scatter_settings import scatter_menu
st.session_state["sample_style"] = scatter_menu("sample")
st.session_state["gene_style"] = scatter_menu("gene")
""").run()
    assert not app.exception
    assert [menu.proto.popover.label for menu in app.get("popover")] == ["Plot advanced settings"] * 2
    assert app.session_state["sample_style"] == app.session_state["gene_style"] == ScatterStyle()

    app.number_input(key="scatter_marker_size:sample").set_value(7.5)
    app.number_input(key="scatter_outline_width:sample").set_value(3.0)
    app.color_picker(key="scatter_outline_color:sample").set_value("#223344")
    app.slider(key="scatter_opacity:sample").set_value(0.85)
    app.run()

    assert not app.exception
    assert app.session_state["sample_style"] == ScatterStyle(7.5, True, 3.0, "#223344", 0.85)
    assert app.session_state["gene_style"] == ScatterStyle()
    app.toggle(key="scatter_outline:gene").set_value(False)
    app.button(key="scatter_reset:sample").click().run()
    assert not app.exception
    assert app.session_state["sample_style"] == ScatterStyle()
    assert app.session_state["gene_style"] == ScatterStyle(outline=False)


def _scatter_pair():
    import pandas as pd
    import plotly.graph_objects as go
    import streamlit as st

    from survsig_remastered.analysis_clustering import _cached_plot, _show_scatter
    from survsig_remastered.cluster_colors import cluster_palette

    def draw(panel):
        st.session_state["draws"] = st.session_state.get("draws", 0) + 1
        trace = go.Scatter3d if is_3d else go.Scatter
        figure = go.Figure(trace(x=[1], y=[1], mode="markers", name=name, hovertext=["ID-"+name],
                                 marker_size=12 if is_3d else 15))
        if is_3d:
            figure.frames = [go.Frame(layout=dict(scene_camera_eye=dict(x=1.5, y=2, z=1)))]
        panel.plotly_chart(figure)

    for axis, name, is_3d in (("sample", "S1", True), ("gene", "G1", False)):
        colors = cluster_palette(pd.Series([name]), axis=axis)
        chart, options = _cached_plot(axis, "demo", draw, scatter=True)
        _show_scatter(chart, options, axis, colors, axis + ".pdf", is_3d=is_3d)


def test_hover_exposes_the_correct_ids_only_on_the_selected_axis_and_resets():
    import json

    app = AppTest.from_function(_scatter_pair).run(timeout=20)
    assert not app.exception
    app.toggle(key="scatter_hover:sample").set_value(True).run()
    sample, gene = [json.loads(c.proto.spec) for c in app.get("plotly_chart")]
    assert sample["layout"]["scene"]["hovermode"] == "closest"
    assert sample["data"][0]["hovertext"] == ["ID-S1"]
    assert sample["data"][0]["hoverinfo"] != "skip"
    assert gene["layout"]["hovermode"] is False
    app.button(key="scatter_reset:sample").click()
    app.toggle(key="scatter_hover:gene").set_value(True).run()
    sample, gene = [json.loads(c.proto.spec) for c in app.get("plotly_chart")]
    assert sample["layout"]["scene"]["hovermode"] is False
    assert gene["layout"]["hovermode"] == "closest"
    assert gene["data"][0]["hovertext"] == ["ID-G1"]
    assert app.session_state.draws == 2


def test_scatter_menus_reuse_geometry_and_freeze_the_visible_style_for_download(monkeypatch):
    import json

    from survsig_remastered import analysis_clustering

    exports = {}

    def downloads(files, *, key, render_on_download):
        assert files.keys() == render_on_download.keys()
        exports[key] = render_on_download

    monkeypatch.setattr(analysis_clustering, "render_plot_downloads", downloads)
    app = AppTest.from_function(_scatter_pair).run(timeout=20)
    assert not app.exception
    assert len([p for p in app.get("popover") if p.proto.popover.label == "Group colors"]) == 2
    app.number_input(key="scatter_marker_size:sample").set_value(9.)
    app.color_picker(key="scatter_cluster_color:sample:'S1'").set_value("#158058")
    app.toggle(key="scatter_outline:gene").set_value(False).run()
    assert not app.exception
    sample, gene = [json.loads(c.proto.spec) for c in app.get("plotly_chart")]
    assert sample["frames"] and sample["data"][0]["marker"]["size"] == 9.
    assert sample["data"][0]["marker"]["color"] == "#158058"
    assert gene["data"][0]["marker"]["line"]["width"] == 0
    assert len(exports["scatter-3d:sample"]) == 3 and len(exports["scatter-2d:gene"]) == 2
    original = exports["scatter-3d:sample"]["Download PDF"].func.__self__
    assert not original.frames
    app.button(key="scatter_reset:sample").click().run()
    app.button(key="cluster_colors_reset:sample").click().run()
    assert not app.exception and app.session_state.draws == 2
    updated = exports["scatter-3d:sample"]["Download PNG"].func.__self__
    assert updated.data[0].marker.size == 12 and updated.data[0].marker.color == "#E41A1C"
    assert original.data[0].marker.size == 9. and original.data[0].marker.color == "#158058"
