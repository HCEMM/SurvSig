"""Plot-level checks on the sample and test tables used by Compare."""

from itertools import combinations

import numpy as np
import pandas as pd
import pytest

PAIRS = pd.DataFrame({"X": [8., 1., 2., 1.], "Y": [4., 1., 3., 2.]},
                     index=["03", "02", "04", "01"])
LABELS = pd.Series({"01": "A", "02": "Missing", "03": "B", "04": "A", "other": "B"})
PALETTE = {"A": "#229944", "B": "#225599", "Missing": "#A9A9AB"}
MONO = {"Monochrome": "#DE4080"}


def _points(fig):
    return {t.name: t for t in fig.data if t.type == "scatter" and t.mode == "markers"}


def test_scatter_aligns_labels_by_id_and_fits_one_line_on_original_values():
    from survsig_remastered.ssgsea_compare_plots import scatter_plot

    fig = scatter_plot(PAIRS, "X expression", "Y NES", LABELS, PALETTE)
    points = _points(fig)
    assert set(points) == {"A", "B", "Missing"}
    for label, trace in points.items():
        assert trace.marker.color == PALETTE[label]
        assert all(field in trace.hovertemplate for field in ("%{text}", "%{x", "%{y", "%{fullData.name}"))
        for sample, x, y in zip(trace.text, trace.x, trace.y, strict=True):
            assert LABELS[sample] == label
            assert (x, y) == (PAIRS.at[sample, "X"], PAIRS.at[sample, "Y"])
    assert list(points["Missing"].text) == ["02"]
    assert list(points["A"].text) == ["04", "01"]
    assert list(points["B"].text) == ["03"]
    assert fig.layout.xaxis.title.text == "X expression"
    assert fig.layout.yaxis.title.text == "Y NES"
    line, = [t for t in fig.data if t.mode == "lines"]
    assert line.name == "Linear trend"
    assert list(line.x) == [1, 8]
    np.testing.assert_allclose(line.y, np.polyval(np.polyfit(PAIRS.X, PAIRS.Y, 1), [1, 8]))


@pytest.mark.parametrize("pairs", [PAIRS.iloc[:0], PAIRS.iloc[:1], PAIRS.assign(X=1), PAIRS.assign(Y=1)])
def test_scatter_keeps_points_without_fitting_degenerate_data(pairs):
    from survsig_remastered.ssgsea_compare_plots import scatter_plot

    fig = scatter_plot(pairs, "X", "Y", None, MONO)
    assert not any(t.mode == "lines" for t in fig.data)
    assert sum(len(t.x) for t in _points(fig).values()) == len(pairs)


def test_monochrome_has_one_distribution_no_group_tests_and_optional_line():
    from survsig_remastered.ssgsea_compare_plots import group_plot, scatter_plot

    scatter = scatter_plot(PAIRS, "X", "Y", None, MONO, trend=False)
    groups = group_plot(PAIRS.X, "X", None, MONO, [], pd.DataFrame(), "P_Value")
    assert len(scatter.data) == 1
    violin, = [t for t in groups.data if t.type == "violin"]
    assert list(violin.y) == list(PAIRS.X)
    assert violin.box.visible
    assert not groups.layout.annotations
    assert not groups.layout.shapes
    for fig in (scatter, groups):
        dots, = _points(fig).values()
        assert dots.marker.color == MONO["Monochrome"]
        assert list(dots.text) == list(PAIRS.index)
        assert not dots.showlegend


def test_group_order_aligns_violin_box_and_repeatable_points_including_missing():
    from survsig_remastered.ssgsea_compare_plots import group_plot

    x = group_plot(PAIRS.X, "X", LABELS, PALETTE, ["Missing", "B"], pd.DataFrame(), None)
    y = group_plot(PAIRS.Y, "Y", LABELS, PALETTE, ["A", "B", "Missing"], pd.DataFrame(), None)
    for fig, order, values in ((x, ["Missing", "B", "A"], PAIRS.X), (y, ["A", "B", "Missing"], PAIRS.Y)):
        violins = [t for t in fig.data if t.type == "violin"]
        assert [t.name for t in violins] == order
        assert fig.layout.yaxis.title.text == values.name
        for pos, violin in enumerate(violins):
            label = order[pos]
            dots = _points(fig)[label]
            assert dots.marker.color == violin.line.color == PALETTE[label]
            assert violin.box.visible and not violin.points
            assert "%{text}" in dots.hovertemplate
            ids = [sample for sample in values.index if LABELS[sample] == label]
            assert list(dots.text) == ids
            assert list(dots.y) == list(violin.y) == list(values.loc[ids])
            assert all(abs(offset - pos) < 0.4 for offset in dots.x)
            assert f"n={len(ids)}" in fig.layout.xaxis.ticktext[pos]
    np.testing.assert_allclose(_points(x)["A"].x - 2, _points(y)["A"].x)


def test_significance_boundaries_and_display_order_do_not_modify_group_tests():
    from survsig_remastered.ssgsea_compare_plots import group_plot

    labels = pd.Series(list("ABCD"), index=PAIRS.index)
    tests = pd.DataFrame({
        "Group_1": ["A", "A", "A", "B", "B", "C"],
        "Group_2": ["B", "C", "D", "C", "D", "D"],
        "P_Value": [.001, .01, .049999, .05, .001001, .010001],
        "P_Value_FDR": [.006, .06, .08, .08, .006, .06],
    })
    original = tests.copy()
    options = (PAIRS.Y, "Y", labels, dict.fromkeys(labels, "#334455"), ["B", "D", "C", "A"], tests)
    raw = group_plot(*options, "P_Value")
    adjusted = group_plot(*options, "P_Value_FDR")
    off = group_plot(*options, None)
    assert not off.layout.annotations and not off.layout.shapes
    for fig, method, expected in (
        (raw, "Raw p", [(.5, "**"), (1.5, "***"), (1.5, "*"), (2., "*"), (2.5, "**")]),
        (adjusted, "BH-adjusted p", [(.5, "**"), (1.5, "**")]),
    ):
        assert any(method in a.text for a in fig.layout.annotations)
        stars = [a for a in fig.layout.annotations if a.text in ("*", "**", "***")]
        assert sorted((a.x, a.text) for a in stars) == sorted(expected)
        assert len({(a.x, a.y, a.yshift) for a in stars}) == len(stars)
        assert fig.layout.shapes
    pd.testing.assert_frame_equal(tests, original)


def test_crowded_comparisons_summarize_all_significant_pairs_without_clipping():
    from survsig_remastered.ssgsea_compare_plots import group_plot

    labels = pd.Series(list("ABCDEFGHIJ"))
    tests = pd.DataFrame(combinations(labels, 2), columns=["Group_1", "Group_2"])
    tests["P_Value"] = .001
    fig = group_plot(pd.Series(range(10)), "X", labels, dict.fromkeys(labels, "#334455"),
                     list(labels), tests, "P_Value")
    assert not fig.layout.shapes
    assert any("45" in a.text and "Raw p" in a.text for a in fig.layout.annotations)
    assert len(_points(fig)) == 10


def test_missing_annotation_does_not_change_numeric_group_names():
    from survsig_remastered.ssgsea_compare_plots import scatter_plot

    labels = pd.Series({"01": 2, "02": 1, "03": 1})
    palette = {"1": "#229944", "2": "#225599", "Missing": "#A9A9AB"}
    fig = scatter_plot(PAIRS, "X", "Y", labels, palette)
    points = _points(fig)
    assert set(points) == {"1", "2", "Missing"}
    assert list(points["Missing"].text) == ["04"]


def test_dense_group_views_leave_space_for_values_and_keep_labels_on_hover():
    from survsig_remastered.ssgsea_compare_plots import group_plot, scatter_plot

    labels = pd.Series([f"ST-{i}" for i in range(24)])
    colors = dict.fromkeys(labels, "#229944")
    values = pd.Series(range(24))
    scatter = scatter_plot(pd.DataFrame({"X": values, "Y": -values}), "X", "Y", labels, colors)
    assert scatter.layout.legend.maxheight <= .3
    for count in (24, 48):
        labels = pd.Series([f"ST-{i}" for i in range(count)])
        colors = dict.fromkeys(labels, "#229944")
        groups = group_plot(pd.Series(range(count)), "X", labels, colors, [], pd.DataFrame(), None)
        axis = groups.layout.xaxis
        assert axis.tickangle == -90
        assert len(axis.ticktext) * axis.tickfont.size <= 250
        assert set(_points(groups)) == set(labels)
        assert all("%{fullData.name}" in t.hovertemplate for t in _points(groups).values())


@pytest.fixture
def capture_export(monkeypatch):
    """Capture the figure at the Kaleido boundary without requiring a browser."""
    import plotly.graph_objects as go

    calls = []

    def render(figure, **kwargs):
        calls.append((figure, kwargs))
        return b"rendered"

    monkeypatch.setattr(go.Figure, "to_image", render)
    return calls


@pytest.mark.parametrize(("fmt", "scale"), [("png", 2), ("pdf", 1)])
def test_ordinary_group_export_preserves_download_settings(capture_export, fmt, scale):
    from survsig_remastered.ssgsea_compare_plots import export_figure, group_plot

    fig = group_plot(PAIRS.Y, "Y", LABELS, PALETTE, [], pd.DataFrame(), None)
    assert export_figure(fig, fmt) == b"rendered"
    _, kwargs = capture_export[0]
    assert kwargs == {"format": fmt, "width": 1000, "height": 520, "scale": scale}


def test_scatter_export_allows_a_square_plot_above_its_legend(capture_export):
    from survsig_remastered.ssgsea_compare_plots import export_figure, scatter_plot

    fig = scatter_plot(PAIRS, "X", "Y", LABELS, PALETTE)
    export_figure(fig, "pdf")
    _, kwargs = capture_export[0]
    assert kwargs["height"] > kwargs["width"] >= 700


def test_dense_group_export_restores_all_labels_counts_and_order_without_changing_preview(capture_export):
    from survsig_remastered.ssgsea_compare_plots import export_figure, group_plot

    labels = pd.Series([f"ST-{i}" for i in range(96)] + ["Missing", "ST-0"])
    order = list(reversed(labels.unique()))
    fig = group_plot(pd.Series(range(len(labels))), "Y", labels, dict.fromkeys(labels, "#229944"),
                     order, pd.DataFrame(), None)
    preview = fig.to_json()
    export_figure(fig, "png")
    static, kwargs = capture_export[0]
    assert fig.to_json() == preview
    assert list(static.layout.xaxis.tickvals) == list(range(97))
    assert list(static.layout.xaxis.ticktext) == [f"{name} (n={2 if name == 'ST-0' else 1})" for name in order]
    assert kwargs["width"] > 1600
    assert kwargs["width"] * kwargs["height"] * kwargs["scale"] ** 2 <= 16_000_000


def test_dense_scatter_export_keeps_full_legend_and_bounds_output_size(capture_export):
    from survsig_remastered.ssgsea_compare_plots import export_figure, scatter_plot

    labels = pd.Series([f"Histology subtype {i}" for i in range(143)] + ["a long annotation " * 8 + "final"])
    values = np.arange(len(labels))
    fig = scatter_plot(pd.DataFrame({"X": values, "Y": -values}), "X", "Y",
                       labels, dict.fromkeys(labels, "#229944"))
    preview = fig.to_json()
    export_figure(fig, "png")
    static, kwargs = capture_export[0]
    assert fig.to_json() == preview
    names = [trace.name.replace("<br>", " ") for trace in static.data if trace.showlegend]
    assert names == ["Linear trend", *labels]
    columns = {t.legend for t in static.data if t.showlegend}
    assert len(columns) >= 3
    assert all(static.layout[key].maxheight == 1 for key in columns)
    assert kwargs["height"] > 900
    margin = static.layout.margin
    assert kwargs["height"] - margin.t - margin.b == kwargs["width"] - margin.l - margin.r
    assert kwargs["width"] * kwargs["height"] * kwargs["scale"] ** 2 <= 16_000_000


def test_long_group_names_leave_room_for_distributions_with_bounded_resolution(capture_export):
    from survsig_remastered.ssgsea_compare_plots import export_figure, group_plot

    labels = pd.Series(["Histologic subtype " * 8 + str(i) for i in range(144)])
    fig = group_plot(pd.Series(range(len(labels))), "Y", labels, dict.fromkeys(labels, "#229944"),
                     [], pd.DataFrame(), None)
    export_figure(fig, "png")
    static, kwargs = capture_export[0]
    margin = static.layout.margin
    assert margin.b > 1000
    assert kwargs["height"] - margin.t - margin.b >= kwargs["width"] / 4
    assert kwargs["width"] * kwargs["height"] * kwargs["scale"] ** 2 <= 16_000_000
