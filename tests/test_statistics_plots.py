"""Clinical views share the engine's denominators, pair orientation and correction family."""

import json

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import statistics_plots as plots
from survsig_remastered.statistics_associations import association_detail

LABELS = pd.Series(list("AAAABBBBCCCC"), index=[f"s{i}" for i in range(12)], name="Cluster")
PALETTE = {"A": "#FF0000", "B": "#0077AA", "C": "#FFAA00"}
CATEGORY = pd.Series(list("aababbc") + [None] * 5, index=LABELS.index, name="Subtype")
AGE = pd.Series([50, 55, 50, 45, 33, 66, 33, 45, None, None, None, None], index=LABELS.index, name="Age")
DETAIL = association_detail(CATEGORY, LABELS, resamples=99)


def test_plot_key_survives_module_reload_and_keeps_style_and_annotation_values(monkeypatch):
    from dataclasses import replace

    from survsig_remastered import statistics_plots_figures as figures
    from survsig_remastered.statistics_clinical_figures import sankey_counts, sankey_plot

    tracks = pd.DataFrame({"Cluster": LABELS, "Sex": ["F", "M"] * 6, "Smoker": ["Y"] * 5 + ["N"] * 7})
    counts = sankey_counts(tracks)
    colors = {"Cluster": PALETTE, "Sex": {"F": "#777777", "M": "#223344"},
              "Smoker": {"Y": "#234567", "N": "#345678"}}
    old = figures.PlotStyle()
    identities = []

    def record(identity, create):
        identities.append(identity)
        return create()

    monkeypatch.setattr(plots, "_figure_snapshot", record)
    plots._figure(sankey_plot, *counts, colors=colors, style=old)
    # A running fragment now owns an instance whose class can no longer be pickled.
    monkeypatch.setattr(figures, "PlotStyle", type("PlotStyle", (), {}))
    plots._figure(sankey_plot, *counts, colors=colors, style=old)
    plots._figure(sankey_plot, *counts, colors=colors, style=replace(old, font=15))
    colors["Sex"]["F"] = "#123456"
    plots._figure(sankey_plot, *counts, colors=colors, style=old)
    assert identities[0] == identities[1]
    assert len(set(identities)) == 3


def test_composition_and_residuals_per_cluster_exclude_only_field_missing():
    colors = dict(a="#EE8800", b="#9988AA", c="#1166BB")
    per = plots.composition_plot(DETAIL.counts, "X < Y", colors)
    count = plots.composition_plot(DETAIL.counts, "X < Y", colors, percent=False)
    assert "X &lt; Y" in per.layout.title.text
    np.testing.assert_allclose(np.sum([t.y for t in per.data], axis=0), [100., 100., np.nan])
    np.testing.assert_array_equal(np.sum([t.y for t in count.data], axis=0), [4, 3, 0])
    assert [s.split("n = ")[-1] for s in per.layout.xaxis.ticktext] == ["4", "3", "0"]
    assert tuple(per.data[0].customdata[0]) == ("A", 3, 4, 75.)
    heatmap = plots.association_heatmap(DETAIL, "Subtype")
    trace = heatmap.data[0]
    assert trace.zmin == -trace.zmax
    assert trace.colorscale[1] == (0.5, "#FFFFFF")
    np.testing.assert_allclose(trace.z, DETAIL.residuals.T)
    np.testing.assert_allclose(trace.customdata[0, 0], [3, DETAIL.expected.loc["A", "a"], 75.])
    assert trace.x == ("A", "B", "C") and trace.y == ("a", "b", "c")
    assert set(heatmap.data[1].x) == {"C"}


@pytest.mark.parametrize("index,source", [(1, "p"), (2, "BH p"), (3, "BH p"), (4, "Effect size")])
def test_pairwise_one_triangle_skips_missing_clusters(index, source):
    metric = plots.METRICS[index]
    heatmap = plots.association_heatmap(DETAIL, "Subtype", metric)
    z = heatmap.data[0].z
    assert np.isnan(z[np.triu_indices(3)]).all()
    value = DETAIL.pairwise.loc[0, source]
    assert z[1, 0] == pytest.approx(-np.log10(value) if index == 3 else value)
    assert np.isnan(z[2]).all()
    missing = heatmap.data[1]
    assert missing.text == ("NA", "NA")
    assert missing.x == ("A", "B") and missing.y == ("C", "C")


def test_distribution_and_effects_preserve_sample_alignment_ties_and_direction():
    first = plots.distribution_plot(LABELS, AGE.iloc[::-1], PALETTE)
    second = plots.distribution_plot(LABELS, AGE, PALETTE, style=plots.PlotStyle(marker=13, width=2))
    assert [t.type for t in first.data] == ["violin", "scatter", "violin", "scatter"]
    assert first.data[0].box.visible
    points = first.data[1]
    assert list(points.text) == list(AGE.index[:4])
    assert points.x[0] != points.x[2]
    np.testing.assert_array_equal(points.x, second.data[1].x)
    assert second.data[1].marker.size == 13 and second.data[1].marker.line.width == 2

    detail = association_detail(AGE, LABELS)
    pairs = detail.pairwise
    before = pairs.copy()
    fig = plots.differences_plot(pairs, "Age")
    trace = fig.data[0]
    assert fig.layout.yaxis.ticktext == ("A vs B", "A vs C", "B vs C")
    assert trace.x[0] == pairs.loc[0, "Effect size"] > 0
    assert trace.x[0] + trace.error_x.array[0] == pytest.approx(pairs.loc[0, "Upper 95% CI"])
    assert trace.x[0] - trace.error_x.arrayminus[0] == pytest.approx(pairs.loc[0, "Lower 95% CI"])
    assert f"{pairs.loc[0, 'BH p']:.3g}" in trace.text[0]
    assert np.isnan(trace.x[1:]).all()
    pd.testing.assert_frame_equal(before, pairs)


def _app():
    import streamlit as st
    from survsig_remastered import statistics_plots as plots

    s = st.session_state
    plots.render_association_plots(s.labels, s.field, s.detail, s.palette)
    plots.render_annotation_overview(s.labels, s.tracks, s.palette)


@pytest.fixture
def exports(monkeypatch):
    exports = {}

    def record(files, *, key, render_on_download):
        assert files.keys() == render_on_download.keys() == {"Download PNG", "Download PDF"}
        exports[key] = render_on_download

    monkeypatch.setattr(plots, "render_plot_downloads", record)
    return exports


def _render(field, *, opened=False):
    app = AppTest.from_function(_app)
    s = app.session_state
    s.labels, s.field, s.palette = LABELS, field, PALETTE
    s.detail = association_detail(field, LABELS, resamples=99)
    s.tracks = CATEGORY.to_frame().iloc[::-1]
    if opened:
        s.statistics_annotations = True
    app.run(timeout=20)
    assert not app.exception
    return app


@pytest.mark.parametrize("field,keys", [
    (CATEGORY, ["statistics_composition", "statistics_heatmap"]),
    (AGE, ["statistics_distribution", "statistics_differences"]),
])
def test_lazy_exports_and_advanced_settings_match_each_preview(field, keys, exports):
    app = _render(field)
    assert len(app.get("plotly_chart")) == 2
    assert set(exports) == set(keys)
    assert not app.multiselect
    assert app.grid[0].column_count == 2
    first = keys[0]
    app.number_input(key=f"{first}:font").set_value(17).run()
    assert not app.exception
    assert exports[first]["Download PNG"].func.__self__.layout.font.size == 17
    for chart, key in zip(app.get("plotly_chart"), keys, strict=True):
        for fmt in ("png", "pdf"):
            callback = exports[key][f"Download {fmt.upper()}"]
            assert callback.keywords["format"] == fmt
            assert json.loads(callback.func.__self__.to_json()) == json.loads(chart.proto.spec)
    app.button(key=f"{first}:reset").click().run()
    assert not app.exception
    assert exports[first]["Download PNG"].func.__self__.layout.font.size == 13


def test_overview_opens_lazily_and_uses_cluster_order_and_missing_tiles(exports):
    app = _render(CATEGORY, opened=True)
    assert len(app.get("plotly_chart")) == 3
    fig = exports["statistics_annotations"]["Download PNG"].func.__self__
    tile = fig.data[0]
    assert tile.y == ("Cluster", "Subtype")
    assert list(tile.x) == list(LABELS.index)
    assert list(tile.text[0]) == list(LABELS)
    assert list(tile.text[1]) == list(CATEGORY.fillna("Missing"))
    np.testing.assert_array_equal(tile.z[1] == 0, CATEGORY.isna())
    app.selectbox(key="statistics_heatmap:metric").select("BH-adjusted p").run()
    assert not app.exception
    fig = exports["statistics_heatmap"]["Download PDF"].func.__self__
    assert fig.data[0].z[1, 0] == DETAIL.pairwise.loc[0, "BH p"]


def test_zero_observations_do_not_reorder_or_silently_hide_numeric_clusters():
    age = AGE.copy()
    age.loc[LABELS == "A"] = np.nan
    fig = plots.distribution_plot(LABELS, age, PALETTE)
    assert fig.layout.xaxis.ticktext == ("<b>A</b><br>n = 0", "<b>B</b><br>n = 4", "<b>C</b><br>n = 0")
    assert set(fig.data[0].x) == {1}
    assert fig.data[1].name == "B"


def test_annotation_paging_limits_serialized_data_and_preserves_input_order(exports):
    app = _render(CATEGORY, opened=True)
    s = app.session_state
    s.labels = pd.Series(list("ABC") * 501, name="Cluster")
    s.field = pd.Series(list("aca") * 501, name="Subtype")
    s.tracks = s.field.to_frame().iloc[::-1]
    s.detail = association_detail(s.field, s.labels)
    app.run()
    assert not app.exception
    tile = exports["statistics_annotations"]["Download PNG"].func.__self__.data[0]
    assert tile.z.shape == (2, 1500)
    assert list(tile.text[0]) == list("ABC") * 500
    app.selectbox(key="statistics_annotations:page:1503").select(1500).run()
    assert not app.exception
    tile = exports["statistics_annotations"]["Download PNG"].func.__self__.data[0]
    assert tile.z.shape == (2, 3)
    assert list(tile.x) == ["1500", "1501", "1502"]


def test_distribution_static_budget_uses_finite_labelled_points_and_keeps_style(monkeypatch):
    from survsig_remastered import large_data
    from survsig_remastered.large_plots import DensePlot, render_image

    labels = pd.Series(["A", "B"] * 1001 + [None])
    values = pd.Series(np.arange(len(labels), dtype=float), name="Age")
    values[0] = np.inf
    style = plots.PlotStyle(height=620, font=15, marker=4., width=1., opacity=.6)
    interactive = plots.distribution_plot(labels, values, PALETTE, style=style)
    assert sum(len(t.y) for t in interactive.data if t.type == "scattergl") == 2001
    monkeypatch.setattr(large_data, "INTERACTIVE_POINT_LIMIT", 2000)
    dense = plots.distribution_plot(labels, values, PALETTE, style=style, violin=False)
    assert isinstance(dense, DensePlot) and not dense.violin
    assert (dense.height, dense.font, dense.size, dense.width, dense.opacity) == (620, 15, 4., 1., .6)
    assert sum(len(rows) for _, _, rows in dense.groups) == 2001
    for group, color, rows in dense.groups:
        assert color == PALETTE[group]
        np.testing.assert_array_equal(dense.y[rows], values[(labels == group) & np.isfinite(values)])
    assert render_image(dense, "png", preview=True).startswith(b"\x89PNG")
    values[1] = np.nan
    assert not isinstance(plots.distribution_plot(labels, values, PALETTE), DensePlot)
