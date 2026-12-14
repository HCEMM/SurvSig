"""Both cutoff views and the correction plot must report the applied result."""

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import ssgsea_plots as plots
from survsig_remastered.ssgsea_groups import group_scores

COLORS = {"Low": "#112233", "Intermediate": "#224433", "High": "#554433"}


@pytest.mark.parametrize("webgl", [False, True])
def test_elbow_ring_tracks_the_first_tied_rank_in_each_interval_and_respects_marker_size(monkeypatch, webgl):
    profile = pd.DataFrame({"NES": [4., 1., 1., 2., 4., 0.],
                            "Cluster": ["High", "Intermediate", "Intermediate", "Intermediate", "High", "Low"]})
    args = profile, (1., 4.), COLORS, True
    monkeypatch.setattr(plots, "use_webgl", lambda _: webgl)
    ordered = plots.profile_plot(*args, elbow=True)
    jitter = plots.jitter_plot(*args)
    ring = ordered.data[-1]
    assert ring.name == "Elbow" and ring.marker.symbol == "circle-open"
    assert list(ring.x) == [2, 5] and list(ring.y) == [1., 4.]
    assert [s.y0 for s in ordered.layout.shapes] == [s.y0 for s in jitter.layout.shapes] == [1., 4.]
    styled = plots._styled_points(ordered, "profile", size=17., width=0.)
    assert styled.data[-1].marker.size > styled.data[0].marker.size == 17.
    assert styled.data[-1].marker.line.width > 0
    monkeypatch.setattr(plots, "use_static", lambda _: True)
    assert plots.profile_plot(*args, elbow=True).elbow_points == ((2, 1.), (5, 4.))
    assert not plots.profile_plot(*args).elbow_points


@pytest.mark.parametrize("method,exclude", [
    ("Median", False), ("Single percentile", False), ("NES cutoff", False),
    ("Automatic", False), ("Two percentiles", False), ("Two percentiles", True),
])
def test_profiles_follow_the_same_applied_labels_and_scale(method, exclude):
    tied = 2.123456789012
    ids = ["b", "c", "a", "e", "g", "f", "d", "invalid", "missing"]
    scores = pd.Series([tied, 0, tied, 1, 4, 3, tied, 44, np.nan], index=ids)
    endpoint = pd.DataFrame({"Time": [6, 3, 5, 1, 2, 4, 7, -1, 8],
                             "Status": [1, 1, 0, 0, 1, 1, 1, 1, 0]}, index=ids)
    result = group_scores(scores, endpoint.iloc[::-1], method, interval=(50, 50),
                          limits=(25, 75), exclude=exclude)
    args = result.profile, result.thresholds, COLORS, exclude
    ordered, jitter = plots.profile_plot(*args), plots.jitter_plot(*args)
    assert ordered.layout.yaxis.range == jitter.layout.yaxis.range
    assert ordered.layout.yaxis.range[0] < 0 < 4 < ordered.layout.yaxis.range[1]
    assert [sample for _, sample in sorted((x, s) for t in ordered.data for x, s in zip(t.x, t.text))] == [
        "c", "e", "b", "a", "d", "f", "g",
    ]
    for fig in (ordered, jitter):
        assert tuple(shape.y0 for shape in fig.layout.shapes) == result.thresholds
        assert all(shape.line.dash == "dash" for shape in fig.layout.shapes)
        assert sum(len(t.text) for t in fig.data) == 7
        for trace in fig.data:
            group = trace.name.split()[0]
            expected = result.profile.loc[result.profile.Cluster.eq(group)]
            assert dict(zip(trace.text, trace.y)) == expected.NES.to_dict()
            assert trace.marker.color == COLORS[group]
            omitted = group == "Intermediate" and exclude
            assert (trace.marker.symbol == "circle-open") == omitted
            assert ("excluded" in trace.name) == omitted
            assert ("excluded" if omitted else "included") in trace.hovertemplate
    assert [s.line.color for s in jitter.layout.shapes] == (
        ["green", "red"] if method == "Two percentiles" else ["red"]
    )
    assert not jitter.layout.xaxis.visible
    assert jitter.layout.legend.traceorder == "reversed"
    assert all(t.marker.line.color == "black" for t in jitter.data)


def test_fallback_keeps_ties_in_low_and_jitter_is_stable_by_sample_id():
    scores = pd.Series([0, 0, 1, 1, 2, 3], index=list("abcdef"))
    survival = pd.DataFrame({"Time": range(6), "Status": 1}, index=scores.index)
    result = group_scores(scores, survival, "Automatic")
    assert result.scan is None and result.fallback
    offsets = []
    for profile in (result.profile, result.profile.iloc[::-1]):
        figure = plots.jitter_plot(profile, result.thresholds, COLORS, False)
        assert set(next(t for t in figure.data if t.name == "Low").text) == set("abcd")
        offsets.append({s: x for t in figure.data for s, x in zip(t.text, t.x)})
    assert offsets[0] == offsets[1]
    assert len(set(offsets[0].values())) == len(scores)


def test_jitter_width_follows_both_density_peaks_across_group_boundaries():
    # Two equally populated modes, sparse tails and a sparse central valley.
    nes = np.r_[np.linspace(-4, -3, 10), np.linspace(-1.1, -0.9, 80),
                np.linspace(-0.4, 0.4, 10), np.linspace(0.9, 1.1, 80), np.linspace(3, 4, 10)]
    profile = pd.DataFrame({"NES": nes}, index=[f"s{i}" for i in range(len(nes))])
    profile["Cluster"] = np.select([nes < -1, nes > 1], ["Low", "High"], default="Intermediate")
    figure = plots.jitter_plot(profile, (-1, 1), COLORS, False)
    positions = {s: x for t in figure.data for s, x in zip(t.text, t.x)}
    x = np.array([positions[s] for s in profile.index])
    broad = min(np.ptp(x[10:90]), np.ptp(x[100:180]))
    tails = max(np.ptp(x[:10]), np.ptp(x[180:]))
    valley = np.ptp(x[90:100])
    assert broad > 3 * tails and broad > 1.5 * valley
    # Changing the cutoffs, coloring, sample order or inclusion cannot move a sample.
    changed = profile.iloc[::-1].copy()
    changed["Cluster"] = np.select([changed.NES < -2, changed.NES > 2], ["Low", "High"], default="Intermediate")
    redrawn = plots.jitter_plot(changed, (-2, 2), dict(COLORS, Low="grey"), True)
    assert {s: x for t in redrawn.data for s, x in zip(t.text, t.x)} == positions


def test_tied_peak_has_evenly_separated_samples():
    profile = pd.DataFrame({"NES": [-1] + [0] * 8 + [1], "Cluster": ["Low"] + ["Intermediate"] * 8 + ["High"]})
    figure = plots.jitter_plot(profile, (-0.5, 0.5), COLORS, False)
    peak = next(t for t in figure.data if t.name == "Intermediate")
    gaps = np.diff(np.sort(peak.x))
    assert gaps.min() > 0.05
    assert gaps.max() < 3 * gaps.min()


@pytest.mark.parametrize("step", [1, 5, 10])
def test_scan_uses_the_exported_grid_and_first_raw_minimum(step):
    scores = pd.Series([0, 1, 1, 2, 2, 2, 3, 4, 4, 5, 6, 6, 7, 8, 9], name="A")
    survival = pd.DataFrame({"Time": [7, 3, 14, 9, 13, 6, 2, 8, 7, 5, 12, 10, 8, 4, 9],
                             "Status": [1, 0, 1] * 5})
    result = group_scores(scores, survival, "Automatic", step=step)
    table = result.scan
    fig = plots.scan_plot(table)
    assert fig.layout.xaxis.range == (0, 100)
    assert fig.layout.yaxis.type == "log"
    bottom, top = fig.layout.yaxis.range
    assert bottom < np.log10(min(0.05, table.P_Value.min())) < 0 < top
    assert 0.05 in fig.layout.yaxis.tickvals
    assert [(s.x0, s.x1) for s in fig.layout.shapes if s.type == "rect"] == [(0, 10), (90, 100)]
    assert any(s.y0 == s.y1 == 0.05 and s.line.dash == "dash" for s in fig.layout.shapes)
    raw, adjusted, minimum = fig.data
    for trace, field in ((raw, "P_Value"), (adjusted, "P_Value_FDR")):
        assert trace.mode == "lines+markers"
        assert list(trace.x) == list(range(10, 91, step))
        np.testing.assert_array_equal(trace.y, table[field])
        np.testing.assert_array_equal(trace.customdata, table[["Threshold_Value", "P_Value", "P_Value_FDR"]])
    best = table.loc[table.P_Value.idxmin()]
    assert list(minimum.x) == [best.Threshold_Percentage]
    assert list(minimum.y) == [best.P_Value]
    assert minimum.marker.color == "yellow" and minimum.marker.line.color == "black"
    assert minimum.customdata[0][0] == result.thresholds[0]


def test_log_plot_marks_numeric_zero_without_modifying_scan_or_hover_values():
    table = pd.DataFrame({"Threshold_Percentage": [21, 26, 31], "Threshold_Value": [.03, .04, .05],
                          "P_Value": [1e-22, 0., 0.], "P_Value_FDR": [2e-22, 0., 0.]},
                         index=[3, 8, 9])
    original = table.copy()
    fig = plots.scan_plot(table)
    pd.testing.assert_frame_equal(table, original)
    raw, adjusted, minimum = fig.data
    assert list(minimum.x) == [26]
    assert 0 < raw.y[1] == adjusted.y[1] == minimum.y[0] < 1e-22
    assert list(minimum.customdata[0]) == [.04, 0., 0.]
    assert any("zero" in a.text.lower() for a in fig.layout.annotations)
    assert fig.layout.yaxis.range[0] < np.log10(raw.y[1])


def _survival_app():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.analysis_tabs import legacy_views
    from survsig_remastered.cohort import CohortData
    from survsig_remastered.ssgsea_groups import group_scores
    from survsig_remastered.ssgsea_survival import _results

    ids = pd.Index([f"s{i}" for i in range(30)])
    rng = np.random.default_rng(42)
    genes = ("A", "B", "C")
    matrix = pd.DataFrame(rng.random((3, 30)), index=genes, columns=ids)
    status = pd.DataFrame({"Time": rng.random(30) * 90, "Status": [1, 0, 1] * 10}, index=ids)
    data = CohortData("George-SCLC", matrix, pd.DataFrame(index=ids), status, "OS", ())
    scores = pd.DataFrame({"A": np.arange(30.)}, index=ids)
    if st.session_state.get("ties"):
        scores.iloc[:10, 0] = 0  # empty Low group at the first scan percentile
    method = st.session_state.get("method", "Automatic")
    result = group_scores(scores.A, status, method, step=10)
    exports = {}
    _results(data, legacy_views(data), {"A": genes}, scores, ("A", method, {}, result, "test"), exports)
    st.session_state.exported = list(exports)


def test_scan_visible_outside_table_and_removed_on_manual_or_fallback_grouping():
    app = AppTest.from_function(_survival_app)
    for method, ties in (("Automatic", False), ("Median", False), ("Automatic", True)):
        app.session_state.method = method
        app.session_state.ties = ties
        app.run(timeout=30)
        assert not app.exception and not app.error
        keys = [chart.proto.id for chart in app.get("plotly_chart")]
        assert any(k.endswith("ssgsea_plot_profile") for k in keys)
        assert any(k.endswith("ssgsea_plot_profile_jitter") for k in keys)
        scanned = method == "Automatic" and not ties
        assert any(k.endswith("ssgsea_plot_threshold_scan") for k in keys) == scanned
        assert ("ssgsea_threshold_scan.csv" in app.session_state.exported) == scanned
        assert not any(chart.proto.id.endswith("ssgsea_plot_threshold_scan")
                       for panel in app.expander for chart in panel.get("plotly_chart"))
        if ties:
            assert any("fallback" in w.value for w in app.warning)


def test_profiles_have_square_plot_areas_with_distinct_units_and_common_nes_scale():
    profile = pd.DataFrame({"NES": np.linspace(-.04, .015, 310), "Cluster": ["Low"] * 140 + ["High"] * 170})
    for source in (profile, profile.assign(NES=0.)):
        ordered, jitter = [f(source, (0.,), COLORS, False) for f in (plots.profile_plot, plots.jitter_plot)]
        assert ordered.layout.yaxis.range == jitter.layout.yaxis.range
        for fig in (ordered, jitter):
            x, y = fig.layout.xaxis, fig.layout.yaxis
            assert x.constrain == y.constrain == "domain"
            assert y.scaleanchor == "x"
            assert np.ptp(x.range) == pytest.approx(np.ptp(y.range) * y.scaleratio)
            assert np.ptp(y.range) > 0
            assert not x.fixedrange
            assert all(x.range[0] < min(t.x) <= max(t.x) < x.range[1] for t in fig.data)


def test_cutoffs_precede_the_paired_km_and_heatmap_and_each_has_a_plot_menu():
    app = AppTest.from_function(_survival_app).run(timeout=30)
    assert not app.exception and not app.error
    headings = [e.value for e in app.subheader]
    positions = [next(i for i, title in enumerate(headings) if part in title) for part in (
        "NES by sample", "Kaplan–Meier", "Expression heatmap", "BH-adjusted", "Multivariable Cox",
    )]
    assert positions == sorted(positions)
    menus = [e.proto.popover.label for e in app.get("popover")]
    assert "Group colors" in menus
    assert menus.count("Plot advanced settings") == 5
    assert "Heatmap settings" not in [e.label for e in app.expander]
