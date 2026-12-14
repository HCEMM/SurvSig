"""Ontology selection, encoding, and the Streamlit preview and download contract."""

import json

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import ontology_plots as plots


def _row(term, cluster="Gene List", *, name=None, aspect="BP", count=2,
         size=15, raw=.002, adjusted=.01, q=.01, passes=True):
    return {
        "Cluster": cluster, "Ontology": aspect, "ID": term,
        "Description": name or f"Term {term}", "Count": count, "n": 20,
        "M": size, "N": 1000, "GeneRatio": count / 20, "BgRatio": size / 1000,
        "pvalue": raw, "p.adjust": adjusted, "qvalue": q, "passes_filters": passes,
    }


@pytest.mark.parametrize("by,expected", [
    ("GeneRatio", ("c", "a", "b")), ("Count", ("c", "a", "b")),
    ("BgRatio", ("b", "c", "a")), ("pvalue", ("c", "a", "b")),
    ("p.adjust", ("a", "b", "c")), ("qvalue", ("b", "a", "c")),
])
def test_select_before_ordering_and_put_missing_q_last(by, expected):
    frame = pd.DataFrame([
        _row("d", raw=.003, count=10), _row("b", count=2, size=110, q=.004),
        _row("a", count=3), _row("c", raw=.001, adjusted=.011, count=9, size=35, q=np.nan),
        _row("e", raw=.001, adjusted=.012, count=12, size=250),
        _row("f", raw=.0001, adjusted=.001, q=.25, passes=False),
    ])
    # The adjusted p takes precedence over raw p, then ID breaks ties.
    assert plots.select_terms(frame, clusters=(), top=2, order=by) in (("a", "b"), ("b", "a"))
    assert plots.select_terms(frame[frame.ID != "d"], clusters=(), top=3, order=by) == expected
    assert plots.select_terms(frame[~frame.passes_filters], clusters=(), top=3, order=by) == ()


def _cluster_rows():
    return pd.DataFrame([
        _row("a", "1", count=2), _row("b", "1", count=8, adjusted=.019, aspect="MF"),
        _row("b", "01", count=4, adjusted=.005, aspect="MF"),
        _row("a", "01", count=7, adjusted=.25, passes=False, q=np.nan),
        _row("c", "1", count=9, adjusted=.044), _row("x", "hidden", adjusted=.001),
    ])


def test_cluster_union_keeps_other_passing_overlaps_and_distinguishes_untested():
    frame = _cluster_rows()
    original = frame.copy()
    groups = ("01", "empty", "1")
    ids = plots.select_terms(frame, clusters=groups, top=1, order="Count")
    assert ids == ("b", "a")
    fig = plots.dotplot(frame, ids=ids, clusters=groups, method="BH",
                        palette={"01": "#002233", "1": "#882233"})
    filled, hollow = fig.data
    assert list(filled.x) == [2, 2, 0] and list(hollow.x) == [0]
    assert filled.y[1] == filled.y[2] and filled.y[0] == hollow.y[0]
    assert list(filled.marker.color) == [.01, .019, .005]
    np.testing.assert_allclose((np.asarray(filled.marker.size) / filled.marker.size[0]) ** 2, [1, 4, 2])
    assert hollow.marker.symbol == "circle-open"
    assert "unavailable" in hollow.text[0]
    assert "tested" in fig.layout.title.subtitle.text.lower()
    assert "blank" in fig.layout.title.subtitle.text.lower()
    assert "#002233" in fig.layout.xaxis.ticktext[0]
    assert "#882233" in fig.layout.xaxis.ticktext[2]
    pd.testing.assert_frame_equal(frame, original)


def test_cluster_bars_show_counts_outline_nonpassing_rows_and_leave_missing_rows_blank():
    table = _cluster_rows()
    original = table.copy()
    groups = ("01", "1")
    palette = {"01": "#002233", "1": "#882233"}
    fig = plots.barplot(table, ids=("b", "a", "c"), clusters=groups, method="BH", palette=palette)
    assert tuple(trace.name for trace in fig.data) == groups
    assert all(trace.type == "bar" and trace.orientation == "h" for trace in fig.data)
    b, a, c = fig.layout.yaxis.tickvals
    first, second = fig.data
    # Group bars sit on either side of the shared term center.
    by_count = dict(zip(first.x, first.y, strict=True))
    other = dict(zip(second.x, second.y, strict=True))
    assert set(by_count) == {4, 7} and set(other) == {2, 8, 9}
    assert by_count[4] < b < other[8] < by_count[7] < a < other[2] < c < other[9]
    assert dict(zip(first.x, first.marker.color, strict=True)) == {7: "rgba(0,0,0,0)", 4: "#002233"}
    assert first.marker.line.color == "#002233"
    assert first.marker.line.width > 0
    assert "Outside cutoffs" in first.hovertext[list(first.x).index(7)]
    assert set(second.marker.color) == {"#882233"}
    pd.testing.assert_frame_equal(table, original)


@pytest.mark.parametrize("method,field,label", [
    ("BH", "p.adjust", "Adjusted p-value"), ("none", "pvalue", "Raw p-value"),
])
def test_gene_list_bars_encode_count_and_match_dot_significance(method, field, label):
    table = pd.DataFrame([_row("GO:1", raw=.001), _row("GO:2", count=8, adjusted=.03, aspect="MF")])
    args = {"ids": ("GO:2", "GO:1"), "clusters": (), "method": method}
    dot = plots.dotplot(table, **args)
    bar = plots.barplot(table, **args)
    trace, = bar.data
    assert trace.type == "bar" and trace.orientation == "h"
    assert bar.layout.yaxis.ticktext == dot.layout.yaxis.ticktext
    second, first = bar.layout.yaxis.tickvals
    assert dict(zip(trace.y, trace.x, strict=True)) == {first: 2, second: 8}
    colors = dict(zip(trace.y, trace.marker.color, strict=True))
    assert colors == {first: table.at[0, field], second: table.at[1, field]}
    assert trace.marker.colorbar.title.text == label
    assert trace.marker.cmax == dot.data[0].marker.cmax


def test_cluster_order_uses_all_passing_values_and_ignores_filtered_extremes():
    table = _cluster_rows()
    groups = ("1", "01")
    table.loc[table.ID == "a", "Count"] = [5, 15]
    # Term b is in 01's top one. Its larger overlap in 1 counts for ordering too.
    for frame in (table, table.iloc[::-1]):
        assert plots.select_terms(frame, clusters=groups, top=1, order="Count") == ("b", "a")
    table.loc[table.ID == "b", "passes_filters"] = False
    assert plots.select_terms(table, clusters=groups, top=1, order="Count") == ("a",)


def test_zero_p_and_same_name_terms_remain_distinguishable():
    table = pd.DataFrame([_row(term, name="Same", aspect="KEGG", raw=0, adjusted=0)
                          for term in ("hsa01", "hsa02")])
    fig = plots.dotplot(table, ids=("hsa01", "hsa02"), clusters=(), method="BH")
    first, second = fig.layout.yaxis.ticktext
    assert "hsa01" in first and "hsa02" in second
    marker = fig.data[0].marker
    assert marker.cmin == 0 < marker.cmax and list(marker.color) == [0, 0]
    assert list(marker.colorbar.tickvals) == [0]
    assert "Adjusted p 0" in fig.data[0].text[0]


def test_gene_list_hover_label_wrapping_and_relative_sizes():
    desc = "Regulation of an especially long term with <angles> & multiple repeated words " * 2
    table = pd.DataFrame([_row("GO:1", name=desc), _row("GO:2", count=8, aspect="MF")])
    ids = ("GO:2", "GO:1")
    fig = plots.dotplot(table, ids=ids, clusters=(), method="none")
    trace, = fig.data
    assert list(trace.x) == [.1, .4] and trace.y[0] > trace.y[1]
    assert "GeneRatio" == fig.layout.xaxis.title.text
    assert "[MF]" in fig.layout.yaxis.ticktext[0] and "[BP]" in fig.layout.yaxis.ticktext[1]
    assert "<br>" in fig.layout.yaxis.ticktext[1] and "<angles>" not in fig.layout.yaxis.ticktext[1]
    assert trace.marker.colorbar.title.text == "Raw p-value"
    assert list(trace.marker.color) == [.002, .002]
    assert fig.layout.hovermode == "closest"
    for content in ("GO:1", "Gene List", "GeneRatio", "2/20", "BgRatio", "15/1000", "Raw p", "q-value"):
        assert content in trace.text[0]
    styled = plots.dotplot(table, ids=ids, clusters=(), method="BH",
                           style=plots.PlotStyle(scale=1.5, width=2., color="#112233",
                                                 labels=18, title="Custom <b>", palette="Plasma"))
    changed = styled.data[0].marker
    np.testing.assert_allclose(changed.size, np.asarray(trace.marker.size) * 1.5)
    assert changed.line.width == 2 and changed.line.color == "#112233"
    assert changed.colorbar.title.text == "Adjusted p-value"
    assert styled.layout.yaxis.tickfont.size == 18
    assert "Custom &lt;b&gt;" in styled.layout.title.text
    assert changed.colorscale != trace.marker.colorscale


def _app():
    import streamlit as st

    from survsig_remastered.ontology_plots import render_plots, select_terms

    ids = select_terms(st.session_state.rows, clusters=st.session_state.groups, top=25, order="GeneRatio")
    render_plots(st.session_state.rows, ids=ids, clusters=st.session_state.groups, method="BH", key="bp")


@pytest.fixture
def exports(monkeypatch):
    exports = {}

    def record(files, *, key, render_on_download):
        assert files.keys() == render_on_download.keys() == {"Download PNG", "Download PDF"}
        exports[key] = (files, render_on_download)

    monkeypatch.setattr(plots, "render_plot_downloads", record)
    return exports


def _render(table, groups=()):
    app = AppTest.from_function(_app)
    app.session_state.rows = table
    app.session_state.groups = groups
    app.run(timeout=20)
    assert not app.exception
    return app


def _check_previews(app, exports, suffix=""):
    assert not app.exception
    assert set(exports) == {"bp", "bp_bar"}
    grid, = app.grid
    assert grid.column_count == len(app.get("plotly_chart")) == 2
    figures = []
    for cell, key, kind in zip(grid.children.values(), ("bp", "bp_bar"), ("scatter", "bar"), strict=True):
        chart, = cell.get("plotly_chart")
        assert chart.key == f"{key}:plot"
        assert cell.button(key=f"{key}:reset").label == "Reset to defaults"
        preview = json.loads(chart.proto.spec)
        assert preview["data"][0]["type"] == kind
        files, callbacks = exports[key]
        for fmt in ("png", "pdf"):
            label = f"Download {fmt.upper()}"
            assert files[label] == f"{key}{suffix}.{fmt}"
            callback = callbacks[label]
            snapshot = callback.func.__self__
            assert callback.keywords["format"] == fmt
            assert callback.keywords["height"] == snapshot.layout.height == preview["layout"]["height"]
            assert json.loads(snapshot.to_json()) == preview
        figures.append(snapshot)
    dot, bar = figures
    assert dot.layout.height == bar.layout.height
    assert dot.layout.yaxis.ticktext == bar.layout.yaxis.ticktext
    np.testing.assert_array_equal(dot.layout.yaxis.tickvals, bar.layout.yaxis.tickvals)
    return figures


def test_pagination_download_callbacks_and_reset_keep_preview_in_sync(exports):
    groups = ("01", "1")
    table = pd.DataFrame([_row(f"{i:02}", groups[i % 2], count=2 if i else 8, adjusted=.02 if not i else .01)
                          for i in range(plots.PAGE_SIZE + 1)])
    table.attrs["cluster_palette"] = {"01": "#445566", "1": "#882233"}
    app = _render(table, groups)
    menus = [menu.proto.popover.label for menu in app.get("popover")]
    assert menus.count("Plot advanced settings") == 2
    assert [item.label for item in app.expander].count("Group coloring") == 1
    assert [item.label for item in app.selectbox].count("Plot page") == 1
    original, original_bar = _check_previews(app, exports, "_page_1")
    assert "#445566" in original.layout.xaxis.ticktext[0]
    assert set(original_bar.data[0].marker.color) == {"#445566"}
    assert len(original.layout.yaxis.ticktext) == plots.PAGE_SIZE
    app.text_input(key="bp:title").input("Edited title")
    app.text_input(key="bp_bar:title").input("Edited bars")
    app.color_picker(key="bp:group:'01':#445566").set_value("#156698")
    app.color_picker(key="bp:group:'1':#882233").set_value("#183579")
    app.selectbox(key="bp:page").select_index(1).run()
    dot, bar = _check_previews(app, exports, "_page_2")
    assert "Edited title" in dot.layout.title.text and "Edited bars" in bar.layout.title.text
    assert "#156698" in dot.layout.xaxis.ticktext[0]
    assert len(dot.layout.yaxis.ticktext) == 1
    assert bar.layout.xaxis.range == original_bar.layout.xaxis.range
    assert dot.layout.height < original.layout.height and bar.layout.height < original_bar.layout.height
    assert dot.data[0].marker.size[0] == original.data[0].marker.size[1]
    assert dot.data[0].marker.cmax == original.data[0].marker.cmax == .02
    assert sum(len(trace.x) for trace in bar.data) == 1
    assert "#183579" in dot.layout.xaxis.ticktext[1]
    assert next(trace for trace in bar.data if trace.name == "1").marker.color[0] == "#183579"
    assert table.attrs["cluster_palette"] == {"01": "#445566", "1": "#882233"}
    app.button(key="bp:reset").click().run()
    reset_dot, unchanged_bar = _check_previews(app, exports, "_page_2")
    assert reset_dot.layout.title.text == original.layout.title.text
    assert unchanged_bar.layout.title.text == bar.layout.title.text
    assert "Edited title" in dot.layout.title.text


def test_list_legend_positions_palettes_and_resets_are_independent(exports):
    table = pd.DataFrame([_row("GO:1"), _row("GO:2", count=8, adjusted=.03)])
    original = table.copy()
    app = _render(table)
    dot, bar = _check_previews(app, exports)
    corners = {"Top left", "Top right", "Bottom left", "Bottom right", "Hidden"}
    for key in ("bp:legend", "bp:count", "bp_bar:legend"):
        assert set(app.selectbox(key=key).options) == corners
    assert app.selectbox(key="bp:legend").value == "Bottom left"
    assert app.selectbox(key="bp:count").value == "Bottom right"
    assert app.selectbox(key="bp_bar:count").value == "Outside"
    assert set(app.selectbox(key="bp_bar:count").options) == {"Outside", "Inside", "Hidden"}
    assert app.selectbox(key="bp:palette").value == "Viridis"
    assert not app.toggle(key="bp:reverse").value
    assert dot.data[0].marker.colorbar.x == 0 and dot.data[0].marker.colorbar.y < 0
    assert dot.layout.shapes and all(s.xanchor == 1 and s.yanchor == 0 for s in dot.layout.shapes)
    assert bar.data[0].textposition == "outside"

    app.selectbox(key="bp:legend").select("Top right")
    app.selectbox(key="bp:count").select("Top left")
    app.selectbox(key="bp:palette").select("Magma")
    app.toggle(key="bp:reverse").set_value(True)
    app.selectbox(key="bp_bar:legend").select("Hidden")
    app.selectbox(key="bp_bar:count").select("Inside")
    app.selectbox(key="bp_bar:palette").select("Magma").run()
    changed_dot, changed_bar = _check_previews(app, exports)
    marker = changed_dot.data[0].marker
    assert marker.colorbar.x == 1 and marker.colorbar.y > 1
    assert changed_dot.layout.shapes and all(s.xanchor == 0 and s.yanchor == 1 for s in changed_dot.layout.shapes)
    assert marker.reversescale and marker.colorscale != dot.data[0].marker.colorscale
    assert changed_bar.data[0].marker.colorscale == marker.colorscale
    assert not changed_bar.data[0].marker.reversescale and not changed_bar.data[0].marker.showscale
    assert changed_bar.data[0].textposition == "inside"

    app.button(key="bp_bar:reset").click().run()
    unchanged_dot, reset_bar = _check_previews(app, exports)
    assert unchanged_dot.data == changed_dot.data
    assert reset_bar.data == bar.data
    app.selectbox(key="bp:legend").select("Hidden")
    app.selectbox(key="bp:count").select("Hidden")
    app.selectbox(key="bp_bar:count").select("Hidden").run()
    hidden_dot, hidden_bar = _check_previews(app, exports)
    assert not hidden_dot.data[0].marker.showscale
    assert not hidden_dot.layout.shapes
    assert not any("Count" in note.text for note in hidden_dot.layout.annotations)
    assert hidden_bar.data[0].textposition == "none"
    app.button(key="bp:reset").click().run()
    reset_dot, unchanged_bar = _check_previews(app, exports)
    assert reset_dot.data == dot.data
    assert unchanged_bar.data == hidden_bar.data
    pd.testing.assert_frame_equal(table, original)


def test_cluster_bar_palette_override_leaves_dot_and_group_colors_intact(exports):
    table = _cluster_rows()
    table.attrs["cluster_palette"] = {"01": "#445566", "1": "#882233"}
    app = _render(table, ("01", "1"))
    dot, bar = _check_previews(app, exports)
    palette = app.selectbox(key="bp_bar:palette")
    assert palette.value == "Group colors"
    assert {"Group colors", "Plotly", "Set2"} <= set(palette.options)
    palette.select("Set2")
    app.selectbox(key="bp_bar:legend").select("Hidden").run()
    unchanged_dot, changed_bar = _check_previews(app, exports)
    assert unchanged_dot.data == dot.data
    assert changed_bar.layout.showlegend is False
    for old, new in zip(bar.data, changed_bar.data, strict=True):
        assert old.marker.color != new.marker.color
        assert list(old.x) == list(new.x)
    app.button(key="bp_bar:reset").click().run()
    _, reset_bar = _check_previews(app, exports)
    assert reset_bar.to_json() == bar.to_json()
