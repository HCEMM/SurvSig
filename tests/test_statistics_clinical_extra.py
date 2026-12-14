"""Clinical chart agreement, complete-path denominators and lazy view integration."""

import json
from unittest.mock import Mock
from uuid import uuid4

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import statistics_clinical_extra as views
from survsig_remastered import statistics_plots
from survsig_remastered.statistics_associations import (
    association_detail,
    association_overview,
)
from survsig_remastered.statistics_clinical_figures import (
    ranking_plot,
    sankey_counts,
    sankey_plot,
)
from survsig_remastered.statistics_plots_figures import PlotStyle

LABELS = pd.Series(["S1"] * 4 + ["S2"] * 4, name="Cluster")
FEATURES = pd.DataFrame({
    "NAPY": ["S1", "S1", "Y", "Y", "S1", "Y", None, "Y"],
    "EMT": ["A", "B", "A", None, "B", "A", "A", None],
    "Age": [33, 40, 35, 58, 60, 53, None, 45],
})
COLORS = {
    "Cluster": {"S1": "#001122", "S2": "#223344"},
    "NAPY": {"S1": "#445566", "Y": "#667788"},
    "EMT": {"A": "#8899AA", "B": "#AABBCC"},
}
DETAIL = association_detail(FEATURES.NAPY, LABELS)
OVERVIEW = association_overview(FEATURES, LABELS)[0]


def test_sankey_preserves_observations_and_stage_identity():
    tracks = pd.concat([LABELS, FEATURES[["NAPY", "EMT"]]], axis=1)
    two = sankey_counts(tracks.iloc[:, :2])[0]
    np.testing.assert_array_equal(two, DETAIL.counts)
    a, b = sankey_counts(tracks)
    assert a.values.sum() == b.values.sum() == 5
    pd.testing.assert_series_equal(a.sum(axis=0), b.sum(axis=1))
    np.testing.assert_array_equal(a, [[2, 1], [1, 1]])
    np.testing.assert_array_equal(b, [[1, 2], [2, 0]])
    # Explicitly reorder the second table to guard against positional joins.
    trace = sankey_plot(a, b.iloc[::-1], colors=COLORS, opacity=.6, link_color="Target").data[0]
    assert list(trace.node.label).count("S1 · 3") == 2
    assert list(trace.link.source) == [0, 0, 1, 1, 3, 2, 2]
    assert list(trace.link.target) == [2, 3, 2, 3, 4, 4, 5]
    assert tuple(trace.link.customdata[0][:2]) == ("S1", "S1")
    assert trace.link.customdata[0][2] == pytest.approx(200 / 3)
    assert tuple(trace.link.customdata[4]) == ("Y", "A", 100, 40)
    assert trace.link.color[0] == "rgba(68,85,102,0.6)"


def test_ranking_proportional_area_original_global_adjustment_and_direction():
    rows = OVERVIEW.loc[OVERVIEW.Type.eq("Categorical")].copy()
    rows["BH p"] = [0., .06]
    before = rows.copy()
    colors = {"Large": "#447799", "Small": "#EE5533"}
    fig = ranking_plot(rows, colors, style=PlotStyle(marker=20, width=3, legend="Hidden"), max_n=12)
    trace = fig.data[0]
    np.testing.assert_array_equal(trace.x, rows["Effect size"])
    np.testing.assert_allclose((trace.marker.size / 20) ** 2, rows.N / 12)
    assert trace.marker.line.width == 3 and not trace.marker.showscale
    np.testing.assert_allclose(trace.marker.color, [4., -np.log10(.06)])
    assert "BH p 0" in trace.customdata[0]
    pd.testing.assert_frame_equal(rows, before)
    numeric = ranking_plot(OVERVIEW.iloc[2:], colors, bubble=False)
    assert numeric.data[0].x[0] == OVERVIEW.iloc[-1]["Effect size"] < 0
    assert "Positive r" in numeric.data[0].customdata[0]


def _app():
    import streamlit as st
    from streamlit.runtime.scriptrunner import get_script_run_ctx

    from survsig_remastered.statistics_clinical_extra import render_clinical_extra

    s = st.session_state
    get_script_run_ctx().session_id = s.sid
    render_clinical_extra(s.overview, s.labels, s.frame, s.palette, "NAPY", s.detail)


@pytest.fixture
def panel(monkeypatch):
    callbacks = {}

    def capture(files, *, key, render_on_download):
        callbacks[key] = render_on_download

    monkeypatch.setattr(statistics_plots, "render_plot_downloads", capture)
    app = AppTest.from_function(_app, default_timeout=15)
    s = app.session_state
    s.sid, s.labels, s.overview, s.detail = str(uuid4()), LABELS, OVERVIEW, DETAIL
    s.frame, s.palette = FEATURES[["NAPY", "EMT"]].iloc[::-1], COLORS["Cluster"]
    return app, callbacks


def test_clinical_plots_start_open_and_collapse_independently(panel):
    app, callbacks = panel
    app.run()
    assert not app.exception and set(callbacks) == {"statistics_sankey", "statistics_ranking"}
    for key, remaining in (("statistics_sankey", {"statistics_ranking"}), ("statistics_ranking", set())):
        callbacks.clear()
        app.session_state[key] = False
        app.run()
        assert not app.exception and set(callbacks) == remaining
        assert len(app.get("plotly_chart")) == len(remaining)


def test_chart_cache_laziness_reset_invalidation_and_exports(panel, monkeypatch):
    app, callbacks = panel
    calls = Mock(wraps=views.sankey_counts)
    monkeypatch.setattr(views, "sankey_counts", calls)
    s = app.session_state
    app.run()
    assert not app.exception and len(app.get("plotly_chart")) == 2
    assert not calls.called  # The selected detail already has this count table.
    app.selectbox(key="statistics_sankey:second:NAPY").select("EMT").run()
    assert not app.exception and calls.call_count == 1
    app.slider(key="statistics_sankey:opacity").set_value(.65).run()
    assert calls.call_count == 1
    app.button(key="statistics_sankey:reset").click().run()
    assert app.slider(key="statistics_sankey:opacity").value == .42
    assert calls.call_count == 1
    s.frame = s.frame.copy()
    s.frame.loc[1, "EMT"] = None
    app.run()
    assert not app.exception and calls.call_count == 2
    assert "4 of 8" in app.caption[0].value
    app.selectbox(key="statistics_ranking:style").select("Bar").run()
    app.selectbox(key="statistics_ranking:effect").select("Rank-biserial r").run()
    assert not app.exception and calls.call_count == 2
    for chart, key in zip(app.get("plotly_chart"), ("statistics_sankey", "statistics_ranking"), strict=True):
        for fmt in ("png", "pdf"):
            callback = callbacks[key][f"Download {fmt.upper()}"]
            assert callback.keywords["format"] == fmt
            assert json.loads(callback.func.__self__.to_json()) == json.loads(chart.proto.spec)
    assert callbacks["statistics_ranking"]["Download PDF"].func.__self__.data[0].type == "bar"


def test_sankey_clear_returns_to_cached_detail_and_colors_stay_scoped(panel):
    app, callbacks = panel
    app.run()

    def trace(key):
        return callbacks[key]["Download PNG"].func.__self__.data[0]

    color = next(widget for widget in app.color_picker if widget.label == "Cluster · S1")
    color.set_value("#00ABCD").run()
    assert trace("statistics_sankey").node.color[0] == "#00ABCD"
    assert trace("statistics_sankey").node.color[2] != "#00ABCD"
    assert COLORS["Cluster"]["S1"] == "#001122"
    key = "statistics_sankey:second:NAPY"
    app.selectbox(key=key).select("EMT").run()
    assert not app.exception and len(trace("statistics_sankey").node.label) == 6
    app.selectbox(key=key).select(None).run()
    assert not app.exception and len(trace("statistics_sankey").node.label) == 4
    assert sum(trace("statistics_sankey").link.value) == 7
    assert trace("statistics_sankey").node.color[0] == "#00ABCD"
    app.selectbox(key="statistics_ranking:palette").select("Teal to purple").run()
    assert not app.exception and trace("statistics_ranking").marker.colorscale[0][1] == "#68C4BC"
    app.button(key="statistics_ranking:reset").click().run()
    assert trace("statistics_ranking").marker.colorscale[0][1] == "#8ECDE8"


def test_no_overlapping_annotations_or_testable_variables(panel):
    app, _ = panel
    s = app.session_state
    s.overview = s.overview.assign(**{"BH p": np.nan})
    s.frame = s.frame.assign(EMT=s.frame.EMT.where(s.frame.NAPY.isna()))
    s.detail = None
    app.run()
    assert not app.exception and len(app.get("plotly_chart")) == 1
    app.selectbox(key="statistics_sankey:second:NAPY").select("EMT").run()
    assert not app.exception and not app.get("plotly_chart")
    assert "No samples" in app.info[0].value and "No global test" in app.info[1].value
