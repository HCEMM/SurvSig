"""Observed sample follow-up remains aligned across paging, filtering and exports."""

import json

import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered import statistics_plots
from survsig_remastered import statistics_swimmer as swimmer
from survsig_remastered.statistics_plots_figures import MISSING, PlotStyle

PALETTE = {"S2": "#377EB8", "S10": "#E41A1C"}


def _data(n=7):
    samples = pd.DataFrame({
        "Sample": [f"case-{i}" for i in range(n)], "Cluster": np.resize(["S10", "S2"], n),
        "Time": np.resize([5., 7., 8., 7., 0., 1., 99.], n), "Status": np.arange(n) % 2,
        "Included": np.arange(n) != n - 1,
    })
    annotations = pd.DataFrame({
        "Sex": np.resize(["F", "M", "NA_Sex", "F", None], n),
        "NAPY": np.resize(["ASCL1", "NEUROD1", None], n),
    }, index=samples.Sample)
    return samples, annotations.iloc[::-1]


def test_complete_cases_preserve_ties_zero_times_and_aligned_annotations():
    samples, annotations = _data()
    before = samples.copy()
    rows = swimmer._ordered_samples(samples, PALETTE)
    assert list(rows.index) == ["case-1", "case-3", "case-5", "case-2", "case-0", "case-4"]
    colors = {"Cluster": PALETTE, "Sex": {"M": "#777777", "F": "#FFAA00"}}
    tracks = swimmer._tracks(annotations, rows.index, ["Sex"])
    fig = swimmer.swimmer_plot(rows, tracks, colors, 8, style=PlotStyle(height=500, marker=12, width=2))
    bars = fig.data[0]
    np.testing.assert_array_equal(bars.x, [7, 7, 1, 8, 5, 0])
    assert list(bars.text) == list(rows.index)
    assert list(bars.marker.color) == [PALETTE["S2"]] * 3 + [PALETTE["S10"]] * 3
    assert fig.layout.yaxis.ticktext == ("<b>S2</b>", "<b>S10</b>")
    assert fig.layout.xaxis.range[0] < 0
    event, censored = [trace for trace in fig.data if trace.type == "scatter" and not trace.showlegend]
    assert list(event.y) == [0, 1, 2] and list(censored.y) == [3, 4, 5]
    assert event.marker.size == censored.marker.size == 12
    assert event.marker.line.width == censored.marker.line.width == 2
    assert event.marker.color == (PALETTE["S2"],) * 3
    assert censored.marker.color == "white" and censored.marker.line.color == (PALETTE["S10"],) * 3
    heatmap = next(t for t in fig.data if t.type == "heatmap")
    assert heatmap.xaxis == "x2" and heatmap.x == ("Sex",)
    np.testing.assert_array_equal(heatmap.y, bars.y)
    assert list(heatmap.customdata[:, 0]) == list(rows.index)
    assert list(heatmap.text[:, 0]) == ["M", "F", "F", "Missing", "F", "Missing"]
    assert list(heatmap.z[:, 0]) == [1, 2, 2, 0, 2, 0]
    assert heatmap.colorscale[0][1] == MISSING
    pd.testing.assert_frame_equal(samples, before)


def _app():
    import streamlit as st

    from survsig_remastered.statistics_swimmer import render_swimmer

    s = st.session_state
    render_swimmer(s.samples, s.annotations, s.palette)


def test_swimmer_opens_by_default_with_paging_selection_and_downloads(monkeypatch):
    saved = {}

    def capture(files, *, key, render_on_download):
        assert key == swimmer._KEY
        assert files.keys() == render_on_download.keys() == {"Download PNG", "Download PDF"}
        saved.update(render_on_download)

    monkeypatch.setattr(statistics_plots, "render_plot_downloads", capture)
    app = AppTest.from_function(_app, default_timeout=15)
    state = app.session_state
    state.samples, state.annotations = _data(64)
    state.palette = PALETTE
    app.run()
    assert not app.exception and len(app.get("plotly_chart")) == 1

    def figure():
        assert not app.exception
        result = saved["Download PNG"].func.__self__
        assert saved["Download PDF"].func.__self__ is result
        assert json.loads(app.get("plotly_chart")[0].proto.spec) == json.loads(result.to_json())
        return result

    first = figure()
    assert len(first.data[0].x) == 25
    app.run()
    assert figure() is first
    app.selectbox(key=f"{swimmer._KEY}:25:page:63").select(50).run()
    last = figure()
    assert len(last.data[0].x) == 13 and last.layout.xaxis.range == first.layout.xaxis.range
    assert set(last.data[0].text).isdisjoint(first.data[0].text)
    app.multiselect(key=f"{swimmer._KEY}:clusters").select("S2").run()
    assert set(figure().data[0].marker.color) == {PALETTE["S2"]}
    app.multiselect(key=f"{swimmer._KEY}:tracks").select("Sex").run()
    displayed = figure()
    assert next(t for t in displayed.data if t.type == "heatmap").x == ("Sex",)
    app.number_input(key=f"{swimmer._KEY}:25:marker").set_value(10.).run()
    assert figure().data[1].marker.size == 10
    app.button(key=f"{swimmer._KEY}:25:reset").click().run()
    assert figure().data[1].marker.size == 9
    saved.clear()
    state[swimmer._KEY] = False
    app.run()
    assert not app.exception and not saved and not app.get("plotly_chart")


def test_empty_complete_cases_skip_all_plot_work():
    app = AppTest.from_function(_app)
    state = app.session_state
    state.samples, state.annotations = _data(1)
    state.palette = PALETTE
    app.run()
    assert not app.exception and app.info and not app.multiselect and not app.get("plotly_chart")
