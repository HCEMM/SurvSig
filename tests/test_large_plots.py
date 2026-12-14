"""Dense plots switch rendering backend without dropping statistical observations."""

from dataclasses import replace
from io import BytesIO
from unittest.mock import Mock

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import pytest
from PIL import Image
from streamlit.testing.v1 import AppTest

from survsig_remastered import large_data, large_plots, ssgsea_plots
from survsig_remastered.finder_core import FinderOptions, MANN
from survsig_remastered.finder_plots import distribution, ranking_plot
from survsig_remastered.large_plots import DensePlot, preview_image
from survsig_remastered.ssgsea_compare_plots import export_figure, group_plot, scatter_plot


@pytest.fixture(autouse=True)
def exercise_static_fallback(monkeypatch):
    """Keep fallback rendering, settings and export tests small enough for routine CI."""
    monkeypatch.setattr(large_data, "INTERACTIVE_POINT_LIMIT", 2000)


def _scores(count=2001):
    return pd.DataFrame(np.random.default_rng(42).standard_normal((count, 5)),
                        index=[f"sample_{i}" for i in range(count)], columns=list("ABCDE"))


def _markers(plot):
    fig = large_plots._figure(plot)
    return [trace for trace in fig.axes[0].lines if trace.get_marker() == "o"]


def test_distribution_counts_all_score_cells_and_keeps_each_point_and_color():
    scores = _scores(5000)
    assert isinstance(ssgsea_plots.distribution_plot(scores.iloc[:400]), go.Figure)
    assert isinstance(ssgsea_plots.distribution_plot(scores.iloc[:401]), DensePlot)
    assert isinstance(ssgsea_plots.distribution_plot(scores.iloc[:2001, :1]), DensePlot)
    labels = pd.Series(np.where(scores.A > 0, "A", "B"), index=scores.index[::-1])
    colors = {"A": "#52aa11", "B": "#ee3344"}
    figure = ssgsea_plots.distribution_plot(scores, labels, colors)
    assert figure.y.size == 25000
    markers = _markers(figure)
    assert len(markers) == 2
    for series in markers:
        expected = scores.loc[labels.eq(series.get_label())]
        np.testing.assert_array_equal(series.get_ydata(), expected.to_numpy().T.ravel())
        assert series.get_markerfacecolor() == colors[series.get_label()]
    assert len(_markers(ssgsea_plots.distribution_plot(scores))) == 5


def test_static_correlation_keeps_trend_coefficients_and_no_browser_trace_metadata():
    data = _scores()
    pairs = data[["A", "B"]].set_axis(["X", "Y"], axis=1)
    args = ("ASCL1", "NES", None, {"Monochrome": "#124567"})
    assert isinstance(scatter_plot(pairs.iloc[:-1], *args), go.Figure)
    chart = scatter_plot(pairs, *args, method="Spearman", coefficient=.7, p_value=.025, adjusted=.034)
    assert chart.note == "Spearman ρ = 0.7\nRaw p = 0.025\nBH-adjusted p = 0.034"
    assert not chart.legend and chart.corner
    np.testing.assert_allclose(chart.trend[1], np.polyval(np.polyfit(pairs.X, pairs.Y, 1), chart.trend[0]))
    assert not scatter_plot(pairs, *args, trend=False).trend
    fig = large_plots._figure(chart)
    ax = fig.axes[0]
    assert ax.bbox.width == pytest.approx(ax.bbox.height)
    assert ax.lines[0].get_color() == "red" and ax.lines[0].get_linestyle() == "--"
    assert len(ax.lines[1].get_xdata()) == 2001
    assert export_figure(chart, "pdf").startswith(b"%PDF")
    with Image.open(BytesIO(export_figure(chart, "png"))) as image:
        assert image.width > 1000 and image.width * image.height <= 16_000_000


@pytest.mark.parametrize("unit", ["Expression", "NES"])
def test_profile_uses_exact_eligibility_and_same_violin_offsets(unit):
    data = _scores()
    profile = pd.DataFrame({unit: data.B, "Cluster": np.select(
        [data.B < -.4, data.B >= .4], ["Low", "High"], default="Intermediate")})
    colors = {"Low": "blue", "High": "red", "Intermediate": "grey"}
    args = (profile, (-.4, .4), colors, True)
    jitter = ssgsea_plots.jitter_plot(*args)
    ordered = ssgsea_plots.profile_plot(*args)
    assert jitter.limits[1] == ordered.limits[1] and ordered.excluded
    assert jitter.thresholds == ordered.thresholds == (-.4, .4)
    np.testing.assert_array_equal(ordered.y, np.sort(data.B))
    np.testing.assert_array_equal(jitter.x, ssgsea_plots._violin_offsets(profile))
    for chart in (ordered, jitter):
        markers = _markers(chart)
        assert sum(len(trace.get_ydata()) for trace in markers) == len(data)
        assert markers[-1].get_label() == "Intermediate (excluded)"
        assert markers[-1].get_markerfacecolor() == "none"
    assert ssgsea_plots.export_profile(jitter, "pdf").startswith(b"%PDF")


def test_dense_groups_bridge_adjustment_annotations_and_single_observations():
    data = _scores()
    labels = pd.Series(["small", *(["big"] * 2000)], index=data.index)
    tests = pd.DataFrame({"Group_1": ["big"], "Group_2": ["small"], "P_Value": [.004], "P_Value_FDR": [.09]})
    args = (data.A, "A", labels, {"small": "red", "big": "green"}, ["big"], tests)
    raw = group_plot(*args, "P_Value")
    adjusted = group_plot(*args, "P_Value_FDR")
    assert [name for name, *_ in raw.groups] == ["big", "small"]
    assert raw.brackets[0][0] == (0, 1, "**") and not adjusted.brackets
    assert [len(trace.get_ydata()) for trace in _markers(raw)] == [2000, 1]
    monochrome = distribution(data.A, FinderOptions(), None, {"Monochrome": "#007AAE"})
    assert "n=2,001" in monochrome.title
    assert len(_markers(monochrome)) == 1


def test_dense_finder_preserves_threshold_annotations_and_selected_genes():
    data = _scores()
    table = pd.DataFrame({"Gene": data.index, "Rank": np.arange(1, len(data)+1), "Score": data.A,
                          "Selected": data.B > 0., "Adjusted P": 0., "Difference": data.C})
    options = FinderOptions(method=MANN, groups=("B", "A"), alpha=.01)
    assert isinstance(ranking_plot(table.iloc[:2000], options, 5), go.Figure)
    effect = ranking_plot(table, options, 5)
    assert effect.reference == (2., "α = 0.01") and "B − A" in effect.x_label
    assert "Zero adjusted p" in effect.note and np.isfinite(effect.y).all()
    assert (table["Adjusted P"] == 0.).all()
    markers = _markers(effect)
    assert markers[-1].get_label() == "Sent"
    np.testing.assert_array_equal(markers[-1].get_xdata(), data.loc[table.Selected, "C"])
    assert export_figure(effect, "pdf").startswith(b"%PDF")


def test_cached_preview_uses_all_values_and_styles_without_storing_whole_plots(monkeypatch):
    state = {}
    clock = [1.]
    render = Mock(return_value=b"preview")
    monkeypatch.setattr(large_plots.st, "session_state", state)
    monkeypatch.setattr(large_plots, "monotonic", lambda: clock[0])
    monkeypatch.setattr(large_plots, "render_image", render)
    scores = _scores(5000)
    first = ssgsea_plots.distribution_plot(scores)
    assert preview_image(first) == preview_image(ssgsea_plots.distribution_plot(scores))
    assert render.call_count == 1
    scores.iat[3000, 1] = 100000.
    assert first.y[3000, 1] != scores.iat[3000, 1]
    preview_image(ssgsea_plots.distribution_plot(scores))
    assert render.call_count == 2
    for i in range(10):
        preview_image(replace(first, size=i+1))
    assert render.call_count == 12 and len(state[large_plots._CACHE]) == 6
    clock[0] += large_plots.ML_CACHE_TTL_SECONDS
    preview_image(replace(first, size=10))
    assert render.call_count == 13 and len(state[large_plots._CACHE]) == 1


def _app():
    import numpy as np
    import pandas as pd
    import streamlit as st
    from survsig_remastered.ssgsea_plots import distribution_plot, show_plot

    rows = st.number_input("Rows", value=401)
    scores = pd.DataFrame(np.random.default_rng(10).normal(size=(rows, 5)), columns=list("ABCDE"))
    show_plot(distribution_plot(scores), "distributions")


def test_plot_fragment_preserves_user_settings_and_delays_full_exports(monkeypatch):
    actions = {}
    monkeypatch.setattr(ssgsea_plots, "render_plot_downloads",
                        lambda files, *, key, render_on_download: actions.update(render_on_download))
    app = AppTest.from_function(_app).run(timeout=20)
    assert not app.exception and not app.get("plotly_chart") and len(app.get("image")) == 1
    assert any("2,005 points" in caption.value for caption in app.caption)
    assert actions["Download PNG"]().startswith(b"\x89PNG")
    assert actions["Download PDF"]().startswith(b"%PDF")
    original = actions["Download PDF"].args[0]
    app.number_input(key="ssgsea_marker_size:distributions").set_value(7.)
    app.number_input(key="ssgsea_border_width:distributions").set_value(1.)
    app.color_picker(key="ssgsea_border_color:distributions").set_value("#662288").run()
    edited = actions["Download PDF"].args[0]
    assert (edited.size, edited.width, edited.color) == (7., 1., "#662288")
    assert original.size == 0
    app.number_input[0].set_value(400).run()
    assert not app.exception and len(app.get("plotly_chart")) == 1
    app.number_input[0].set_value(401).run()
    assert not app.exception and len(app.get("image")) == 1
    assert actions["Download PDF"].args[0].color == "#662288"


def _finder_app():
    from functools import partial

    import numpy as np
    import pandas as pd
    from survsig_remastered.finder_core import FinderOptions
    from survsig_remastered.finder_plots import STATUS_COLORS, distribution, ranking_plot
    from survsig_remastered.finder_view import _plot

    ranks = np.arange(1, 2002)
    values = pd.Series(1. / ranks, name="ASCL1")
    table = pd.DataFrame({"Gene": "G" + ranks.astype(str), "Rank": ranks, "Score": values, "Selected": ranks <= 50})
    options = FinderOptions()
    _plot("ranking", partial(ranking_plot, table, options, 50), STATUS_COLORS, "Selection")
    _plot("expression", partial(distribution, values, options, None), {"Monochrome": "#008BC4"}, "Monochrome")


def test_finder_charts_use_static_renderer_and_independent_controls():
    app = AppTest.from_function(_finder_app).run(timeout=20)
    assert not app.exception and not app.get("plotly_chart") and len(app.get("image")) == 2
    assert sum("2,001 points" in caption.value for caption in app.caption) == 2
    assert app.number_input(key="finder_border_width:score_curve").value == 0.
    assert app.number_input(key="finder_border_width:expression").value > 0.
