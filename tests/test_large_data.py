"""Public sample admission happens before allocating analysis inputs or dropping missing data."""
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.large_data import LIMIT_ENV, check_gene_count, gene_limit, over_limit, sample_limit, use_static


@pytest.mark.parametrize("configured", [None, "", "invalid", "5.5", "-1"])
def test_limit_and_display_budget(monkeypatch, configured):
    monkeypatch.delenv(LIMIT_ENV, raising=False)
    if configured is not None:
        monkeypatch.setenv(LIMIT_ENV, configured)
    assert sample_limit() == 10_205
    assert not over_limit(10_205) and over_limit(10_206)
    assert not use_static(1_000_000) and use_static(1_000_001)


@pytest.mark.parametrize("samples,allowed", [
    (0, 3000), (1, 3000), (2500, 3000), (2501, 2998),
    (5000, 1500), (10_000, 750), (10_205, 734),
])
def test_matrix_budget_uses_all_selected_samples_and_rounds_down(monkeypatch, samples, allowed):
    monkeypatch.setenv(LIMIT_ENV, "0")
    assert gene_limit(samples) == allowed
    assert samples * allowed <= 7_500_000
    check_gene_count(samples, allowed)
    with pytest.raises(ValueError, match=f"at most {allowed:,} genes"):
        check_gene_count(samples, allowed + 1)


def _selection(samples=5001):
    import pandas as pd
    import streamlit as st
    from survsig_remastered.cohort import CohortData
    from survsig_remastered.selection import render_global_subtypes

    ids = pd.Index([f"S{i}" for i in range(samples)])
    data = CohortData(
        "George-SCLC", pd.DataFrame([range(len(ids))], index=["G"], columns=ids),
        pd.DataFrame({"Subtype": ["A"] * (samples - 1) + ["B"]}, index=ids),
        pd.DataFrame({"Time": [4], "Status": [1]}, index=ids[:1]), "OS", ("Subtype",), "test",
    )
    result = render_global_subtypes(data, (data.cohort, (), False))
    st.session_state["selected_ids"] = None if result is None else list(result.expression)


@pytest.mark.parametrize("samples,allowed", [
    (81, 3000), (2500, 3000), (2501, 2998), (5000, 1500), (10_205, 734),
])
def test_sidebar_explains_the_gene_limit_for_all_selected_samples(monkeypatch, samples, allowed):
    monkeypatch.delenv(LIMIT_ENV, raising=False)
    app = AppTest.from_function(_selection, args=(samples,), default_timeout=20).run()
    assert not app.exception
    caption = app.sidebar.caption[-1]
    assert f"{allowed:,} genes" in caption.value and f"{samples:,} samples" in caption.value
    assert "3,000 genes" in caption.help and "2,500 samples" in caption.help
    assert "5,000 samples" in caption.help and "1,500 genes" in caption.help
    assert "7.5 million" in caption.help and "without survival data" in caption.help
    # Only the first sample in A has a survival record. B still counts.
    app.multiselect[0].select("B").run()
    assert not app.exception
    assert "3,000 genes" in app.sidebar.caption[-1].value
    assert app.sidebar.caption[-1].value.endswith("1 sample")


def test_admission_counts_all_selected_samples_and_recovers_on_filter(monkeypatch):
    monkeypatch.setenv(LIMIT_ENV, "5000")
    app = AppTest.from_function(_selection).run(timeout=20)
    assert not app.exception and app.session_state["selected_ids"] is None
    assert "5,001" in app.sidebar.warning[0].value and "5,000" in app.sidebar.warning[0].value
    app.multiselect[0].select("A").run()
    assert not app.exception and not app.warning
    assert app.session_state["selected_ids"] == [f"S{i}" for i in range(5000)]
    monkeypatch.setenv(LIMIT_ENV, "2000")
    app.run()
    assert app.session_state["selected_ids"] is None
    monkeypatch.setenv(LIMIT_ENV, "0")
    app.multiselect[0].unselect("A").run()
    assert not app.exception and not app.warning
    assert app.session_state["selected_ids"] == [f"S{i}" for i in range(5001)]
    assert not use_static(5001) and use_static(1_000_001)


def test_real_display_boundaries_and_violin_alignment():
    import numpy as np
    import pandas as pd
    from survsig_remastered.large_data import use_webgl
    from survsig_remastered.large_plots import DensePlot
    from survsig_remastered.ssgsea_plots import distribution_plot, _styled_points
    from survsig_remastered.scatter_settings import marker_traces

    assert not use_webgl(2_000)
    assert use_webgl(2_001) and use_webgl(1_000_000)
    assert not use_webgl(1_000_001)
    scores = pd.DataFrame(np.random.default_rng(42).standard_normal((5000, 5)), columns=list("ABCDE"),
                          index=[f"sample_{i}" for i in range(5000)])
    assert {t.type for t in distribution_plot(scores.iloc[:400]).data} == {"violin", "scatter"}
    chart = distribution_plot(scores)
    assert [t.x0 for t in chart.data if t.type == "violin"] == list(range(5))
    assert {t.type for t in marker_traces(chart)} == {"scattergl"}
    series = list(marker_traces(chart))
    assert sum(len(t.y) for t in series) == 25_000
    for series_markers in series:
        np.testing.assert_array_equal(series_markers.y, scores[series_markers.name])
        np.testing.assert_array_equal(series_markers.text, scores.index)
    edited = _styled_points(chart, "distributions", size=5., width=1., color="#121212")
    assert all(t.marker.size == 5. and t.marker.line.color == "#121212" for t in marker_traces(edited))
    labels = pd.Series(np.where(scores.A > 0, "A", "B"), index=scores.index[::-1])
    colors = {"A": "#52aa11", "B": "#ee3344"}
    colored = distribution_plot(scores, labels, colors)
    for t in marker_traces(colored):
        expected = scores.loc[labels.eq(t.name)]
        np.testing.assert_array_equal(t.text, np.tile(expected.index, 5))
        np.testing.assert_array_equal(t.y, expected.to_numpy().T.ravel())
    # Exercise an actual over-budget matrix without rendering or serializing it.
    huge = pd.DataFrame(np.zeros((5000, 201)), columns=[str(i) for i in range(201)])
    assert isinstance(distribution_plot(huge), DensePlot)


def test_large_compare_and_survival_profiles_are_interactive():
    import numpy as np
    import pandas as pd
    from survsig_remastered.ssgsea_compare_plots import group_plot, scatter_plot
    from survsig_remastered.ssgsea_plots import jitter_plot, profile_plot
    from survsig_remastered.scatter_settings import marker_traces

    pairs = pd.DataFrame(np.random.default_rng(42).normal(size=(5000, 2)), columns=["X", "Y"],
                         index=[f"S{i}" for i in range(5000)])
    profile = pd.DataFrame({"NES": pairs.Y, "Cluster": np.where(pairs.Y < 0, "Low", "High")})
    colors = {"High": "red", "Low": "blue"}
    for fig in [
        group_plot(pairs.Y, "NES", profile.Cluster, colors, [], None, None),
        scatter_plot(pairs, "A", "B", profile.Cluster, colors),
        profile_plot(profile, (0,), colors, False), jitter_plot(profile, (0,), colors, False),
    ]:
        traces = list(marker_traces(fig))
        assert {t.type for t in traces} == {"scattergl"}
        assert sum(len(t.y) for t in traces) == 5000
        assert {name for t in traces for name in t.text} == set(pairs.index)


def test_wide_violin_uses_sparse_ticks_and_keeps_each_gene_set_on_hover():
    import numpy as np
    import pandas as pd
    from survsig_remastered.ssgsea_plots import distribution_plot
    from survsig_remastered.scatter_settings import marker_traces

    names = [f"Set {i}" for i in range(200)]
    scores = pd.DataFrame(np.random.default_rng(42).standard_normal((11, 200)), columns=names)
    labels = pd.Series(["a", "b"] * 5 + ["a"])
    plot = distribution_plot(scores, labels, {"a": "red", "b": "blue"})
    assert len(plot.layout.xaxis.ticktext) <= 24
    assert sum(t.type == "violin" for t in plot.data) == 200
    for t in marker_traces(plot):
        assert "%{customdata}" in t.hovertemplate
        np.testing.assert_array_equal(t.customdata, np.repeat(names, labels.eq(t.name).sum()))
