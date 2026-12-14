import numpy as np
import pandas as pd
import pytest


def test_heatmap_uses_all_scored_samples_for_zscores_before_exclusion():
    from survsig_remastered.ssgsea_heatmap import survival_inputs

    matrix = pd.DataFrame([[2, 4, 9, 600], [1, 1, 1, 2], [3, 5, 6, 8]],
                          index=["G", "constant", "other"], columns=["02", "01", "03", "outside"])
    groups = pd.Series(["High", "Low"], index=["03", "02"])
    annotations = pd.DataFrame({"Sex": ["M", "F", "F"]}, index=["02", "01", "03"])
    colors = {"Low": "#112233", "High": "#445566", "Intermediate": "#222222"}
    inputs = survival_inputs(matrix, ("constant", "G"), ["01", "02", "03"],
                             groups, annotations, colors, zscore=True)
    assert list(inputs.matrix.index) == ["G"]
    assert list(inputs.matrix.columns) == ["03", "02"]
    np.testing.assert_allclose(inputs.matrix.loc["G"], (np.array([9, 2]) - 5) / np.std([2, 4, 9]))
    assert list(inputs.annotations["Sex"]) == ["F", "M"]
    assert list(inputs.annotations["Cluster"]) == ["High", "Low"]
    assert inputs.annotation_colors["Cluster"] == {"Low": "#112233", "High": "#445566"}
    with pytest.raises(ValueError, match="genes"):
        survival_inputs(matrix, ("constant",), ["01", "02", "03"], groups, annotations, colors, zscore=True)


def test_distribution_and_profile_preserve_ids_and_group_colors():
    from survsig_remastered.ssgsea_plots import distribution_plot, profile_plot

    scores = pd.DataFrame({"Beta": [2., 3., 1.], "Alpha": [1., 0., 0.]}, index=["03", "01", "02"])
    labels = pd.Series({"01": "S1", "02": "S2", "03": "S2"})
    plot = distribution_plot(scores, labels, {"S1": "#bb9977", "S2": "#667799"})
    assert [t.name for t in plot.data if t.type == "violin"] == ["Beta", "Alpha"]
    s1 = next(t for t in plot.data if t.name == "S1")
    assert s1.marker.color == "#bb9977"
    assert list(s1.text) == ["01", "01"]
    assert list(s1.y) == [3., 0.]
    profile = pd.DataFrame({"NES": [4., 1., 2.], "Cluster": ["High", "Low", "Intermediate"]},
                           index=["03", "02", "01"])
    colors = {"Low": "#001122", "Intermediate": "#334455", "High": "#667788"}
    fig = profile_plot(profile, (1.5, 2.5), colors, True)
    assert [line.y0 for line in fig.layout.shapes] == [1.5, 2.5]
    assert len(fig.data) == 3
    middle = next(t for t in fig.data if "excluded" in t.name)
    assert middle.marker.color == colors["Intermediate"]
    assert list(middle.text) == ["01"]


def test_scan_plot_keeps_original_percentiles():
    from survsig_remastered.ssgsea_plots import scan_plot

    table = pd.DataFrame({"Threshold_Percentage": [10, 15, 20], "P_Value": [.1, .2, .2],
                          "P_Value_FDR": [.2, .2, .2]})
    figure = scan_plot(table)
    for trace, field in zip(figure.data, ["P_Value", "P_Value_FDR"], strict=True):
        assert list(trace.x) == [10, 15, 20]
        assert list(trace.y) == list(table[field])


def test_coded_missing_groups_share_colors_and_keep_source_labels():
    from survsig_remastered.ssgsea_plots import group_labels, group_palette

    track = pd.Series(["high", "NA_Race", "NA_Smoking", "NA_Mol_ST", "NA_Smoker", "unknown",
                       "NA_UICC", "low", None, "NTL_TNM", "non_CARCI"])
    labels = group_labels(track)
    assert labels.dropna().tolist() == ["high", "low", "NTL_TNM", "non_CARCI"]
    colors = group_palette("test", labels)
    assert colors["Missing"] == "#A9A9AB"
    assert colors == group_palette("test", labels.dropna())


@pytest.mark.parametrize(("method", "symbol"), [("Spearman", "ρ"), ("Pearson", "r")])
def test_correlation_annotates_square_scatter_with_independent_units(method, symbol):
    from survsig_remastered.ssgsea_compare_plots import scatter_plot

    pairs = pd.DataFrame({"X": [1., 15., 100.], "Y": [0.01, 0.02, 0.03]})
    fig = scatter_plot(pairs, "gene", "set", None, {"Monochrome": "blue"},
                       method=method, coefficient=.875, p_value=.002, adjusted=.013)
    note, = fig.layout.annotations
    assert (note.xref, note.yref) == ("x domain", "y domain")
    assert f"{method} {symbol} = 0.875" in note.text
    assert "p = 0.002" in note.text and "BH-adjusted p = 0.013" in note.text
    x_axis, y_axis = fig.layout.xaxis, fig.layout.yaxis
    assert x_axis.constrain == y_axis.constrain == "domain"
    assert y_axis.scaleanchor == "x"
    assert np.ptp(x_axis.range) == pytest.approx(np.ptp(y_axis.range) * y_axis.scaleratio)
    trend, = [t for t in fig.data if t.mode == "lines"]
    assert trend.line.color == "red" and trend.line.dash == "dash"
    no_line = scatter_plot(pairs, "gene", "set", None, {"Monochrome": "blue"}, trend=False,
                           method=method, coefficient=.875, p_value=.002)
    assert "BH" not in no_line.layout.annotations[0].text
    assert not any(t.mode == "lines" for t in no_line.data)


def test_styling_preserves_violin_shapes_trend_and_automatic_sizes():
    from survsig_remastered.ssgsea_compare_plots import group_plot, scatter_plot
    from survsig_remastered.ssgsea_plots import _styled_points

    data = pd.DataFrame({"X": range(255), "Y": range(255)})
    labels = pd.Series(["big"] * 251 + ["small"] * 4)
    colors = {"big": "red", "small": "blue"}
    figure = group_plot(data.X, "X", labels, colors, [], pd.DataFrame(), None)
    assert _styled_points(figure, "compare_groups_x") is figure
    edited = _styled_points(figure, "compare_groups_x", width=0, color="#AA00BB")
    assert [t.marker.size for t in edited.data if t.type == "scatter"] == [6, 9]
    for after, before in zip(edited.data, figure.data, strict=True):
        if after.type == "violin":
            assert after.to_json() == before.to_json()
        else:
            assert after.marker.line.width == 0
            assert before.marker.line.width == .6
            assert after.marker.color == before.marker.color
            assert after.marker.opacity == before.marker.opacity
            np.testing.assert_array_equal(after.x, before.x)
            np.testing.assert_array_equal(after.y, before.y)
    scatter = scatter_plot(data, "x", "y", labels, colors, method="Spearman", coefficient=1., p_value=0.)
    styled = _styled_points(scatter, "compare_scatter", size=13, width=3, color="#123456")
    assert styled.data[0].to_json() == scatter.data[0].to_json()
    assert styled.layout.annotations == scatter.layout.annotations


def test_hollow_excluded_markers_keep_their_meaning_when_edited():
    from survsig_remastered.ssgsea_plots import _styled_points, jitter_plot

    table = pd.DataFrame({"NES": [1., 2., 3.], "Cluster": ["Low", "Intermediate", "High"]})
    colors = {"Low": "blue", "Intermediate": "green", "High": "red"}
    original = jitter_plot(table, (1.5, 2.5), colors, True)
    sized = _styled_points(original, "profile_jitter", size=12)
    assert sized.data[1].marker.color == "green"
    recolored = _styled_points(original, "profile_jitter", width=2., color="#880055")
    assert recolored.data[1].marker.symbol == "circle-open"
    assert recolored.data[1].marker.color == "#880055"
    assert "excluded" in recolored.data[1].name
    assert recolored.data[0].marker.color == "blue"
    assert recolored.data[2].marker.color == "red"
    assert original.data[1].marker.color == "green"
