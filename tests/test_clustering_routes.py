from io import StringIO

import pandas as pd
import plotly.express as px
import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from survsig_remastered.analysis_clustering import (
    _cached_plot,
    _correlation_colors,
    _prune_side_outputs,
    validate_uploaded_groups,
)
from survsig_remastered.cluster_colors import default_cluster_palette


def test_uploaded_cluster_mapping_keeps_distinct_numeric_labels():
    source = pd.DataFrame({"Samples": ["G1", "G2"], "Cluster": ["01", "1"]})
    groups = validate_uploaded_groups(source, pd.Index(["G2", "G1"]))
    assert groups.to_dict() == {"G2": "1", "G1": "01"}


@pytest.mark.parametrize("rows", ["G1,01\nG1,1\n", "G1,01\nG2,\n", "G1,01\n"])
def test_incomplete_or_duplicate_uploaded_group_assignments_are_rejected(rows):
    source = pd.read_csv(StringIO("Samples,Cluster\n" + rows), dtype=str, keep_default_na=False)
    with pytest.raises(ValueError):
        validate_uploaded_groups(source, pd.Index(["G1", "G2"]))


def test_plot_cache_reuses_current_figure_without_an_export(tmp_path, monkeypatch):
    monkeypatch.setattr(st, "session_state", {})
    pdf = tmp_path / "scatter.pdf"
    rendered = []

    def render(panel):
        rendered.append(px.scatter(x=[1, 2], y=[3, 4], title="Clusters"))
        panel.plotly_chart(rendered[-1], width="stretch")

    first, options = _cached_plot("test", "first revision", render)
    cached, _ = _cached_plot("test", "first revision", render)
    assert first is cached
    assert len(rendered) == 1
    assert options["width"] == "content"
    assert options["theme"] is None
    assert options["config"]["displayModeBar"] is True
    assert options["config"]["scrollZoom"] is False
    assert first.layout.hovermode is False
    assert first.data[0].hoverinfo == "skip"

    changed, _ = _cached_plot("test", "second revision", render)
    assert changed is not first
    assert len(rendered) == 2
    assert not pdf.exists()


def test_3d_scatter_preview_restores_mouse_controls_without_hover():
    from survsig_remastered.plot_download import plotly_preview_options

    figure = px.scatter_3d(x=[1, 2], y=[3, 4], z=[5, 6])
    original_config = {"toImageButtonOptions": {"format": "svg"}}
    options = plotly_preview_options(figure, {"config": original_config})

    assert figure.layout.scene.dragmode == "turntable"
    assert figure.layout.scene.hovermode is False
    assert figure.data[0].hoverinfo == "skip"
    assert options["config"]["scrollZoom"] == "gl3d"
    assert options["config"]["displayModeBar"] is True
    assert options["config"]["toImageButtonOptions"] == {"format": "svg"}


def test_legacy_plot_preview_does_not_export_or_modify_the_shared_plotly_builder(tmp_path, monkeypatch):
    from plotly.graph_objects import Figure

    from survsig_remastered.plot_download import bind_plotly_preview

    def unexpected_export(*args, **kwargs):
        pytest.fail("Preview must not export a PDF.")

    monkeypatch.setattr(Figure, "write_image", unexpected_export)

    def legacy_scatter(path):
        figure = px.scatter(x=[1, 2], y=[3, 4], color_discrete_sequence=px.colors.qualitative.Set1)
        figure.write_image(path)
        return figure

    path = tmp_path / "scatter.pdf"
    figure = bind_plotly_preview(legacy_scatter, "scatter")(path)
    assert tuple(figure.data[0].x) == (1, 2)
    assert figure.write_image.__func__ is unexpected_export
    assert legacy_scatter.__globals__["px"] is px
    assert not path.exists()


def test_plot_download_groups_formats_and_registers_only_deferred_downloads(tmp_path):
    preview = tmp_path / "heatmap.png"
    preview.write_bytes(b"preview")
    app = AppTest.from_string(f"""
from survsig_remastered.plot_download import render_plot_downloads

def export_pdf():
    raise AssertionError("Render the PDF only after its download is requested.")

render_plot_downloads(
    {{"Download PNG": {str(preview)!r}, "Download PDF": "heatmap.pdf"}},
    key="heatmap", render_on_download={{"Download PDF": export_pdf}},
)
render_plot_downloads(
    {{"Download PDF": "scatter.pdf", "Download PNG": {str(tmp_path / 'missing.png')!r}}},
    key="scatter", render_on_download={{"Download PDF": export_pdf}},
)
""").run()

    assert not app.exception
    menu, = app.get("popover")
    assert menu.proto.popover.label == "Download"
    assert not menu.proto.popover.open
    assert [button.label for button in menu.get("download_button")] == ["PNG", "PDF"]
    buttons = app.get("download_button")
    assert [button.label for button in buttons] == ["PNG", "PDF", "Download PDF"]
    assert [button.proto.type for button in buttons] == ["tertiary", "tertiary", "secondary"]
    assert all(button.proto.ignore_rerun and button.proto.deferred_file_id for button in buttons)


def test_sample_method_switch_prunes_only_inactive_exports(tmp_path):
    paths = {
        key: str(tmp_path / name) for key, name in {
            "sample_clusters": "cluster_abc.csv",
            "sample_scatter_2d": "scatter_2d_abc.pdf",
            "sample_scatter_3d": "scatter_3d_abc.pdf",
            "sample_embedding": "selected_genes_dm_abc.csv",
            "nmf_consensus": "nmf_cons_abc.pdf",
        }.items()
    }
    names = {path.rsplit("/", 1)[-1] for path in paths.values()} | {
        "corr_hm_samplesabc.png", "corr_hm_samplesabc.pdf", "color_corr_abc.csv",
        "corr_hm_genesabc.pdf", "heatmap_abc.pdf",
    }
    for name in names:
        (tmp_path / name).touch()

    _prune_side_outputs(paths, "abc", gene=False, method="PCA", dimensions=2, show_plot=True)

    assert {path.name for path in tmp_path.iterdir()} == {
        "cluster_abc.csv", "scatter_2d_abc.pdf", "selected_genes_dm_abc.csv",
        "corr_hm_genesabc.pdf", "heatmap_abc.pdf",
    }


def test_correlation_palette_keeps_original_first_24_colors():
    labels = pd.Series([str(i) for i in range(30)])
    colors = _correlation_colors(default_cluster_palette(labels))["color"].tolist()

    assert len(set(colors)) == len(labels)
    assert colors[:24] == px.colors.qualitative.Light24
    assert len(px.colors.qualitative.Light24) == 24
