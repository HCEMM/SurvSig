"""Finder previews use the applied reference rows and preserve the complete exports."""

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.cohort import CohortData
from survsig_remastered.finder_core import (
    CONTINUOUS,
    KRUSKAL,
    MANN,
    FinderOptions,
    FinderResult,
)
from survsig_remastered.finder_plots import distribution, ranking_plot
from survsig_remastered.finder_view import selection_steps
from survsig_remastered.results_export import CsvResult


def _reference():
    expr = pd.DataFrame([[4, 5, np.inf, 9], [0, np.nan, 3, 5], [np.nan] * 4],
                        index=["A", "B.1", "C"], columns=["s0", "s1", "s2", "s3"])
    meta = pd.DataFrame({"NE": ["X", "Y", "X", "Y"]}, index=expr.columns)
    return CohortData("Fixture", expr, meta, pd.DataFrame(columns=["Time", "Status"]), "OS", ("NE",))


def _result():
    rows = pd.DataFrame({
        "Gene": ["A", "B.1", "C"], "Rank": [2, 1, np.nan], "Score": [1., 2., np.nan],
        "N": [2, 2, 0], "Reason": ["", "Unavailable", "Missing"],
        "Top K": [True, True, False], "Reference selected": [True, True, False],
        "Available": [True, False, True], "Selected": [True, False, False],
        "Active order": [1., np.nan, np.nan],
    })
    return FinderResult(rows, pd.Index(["A"]), pd.Index(["s2", "s0", "s1"]),
                        counts=pd.DataFrame({"Stage": ["Reference samples"], "Count": [4]}),
                        details={"Eligible genes": 2, "Top K": 2, "Found in active cohort": 1})


def test_variance_source_changes_summary_order():
    result = _result()
    result.details.update({"Passed variance": 1, "Variance threshold": 0.1})
    for source, reverse in (("Active cohort", False), ("Reference cohort", True)):
        options = FinderOptions(count=2, percentile=90., variance_source=source)
        steps = selection_steps(options, result)
        assert steps["Top K"] == 2 and steps["Sent"] == 1
        assert (list(steps).index("Passed variance") < list(steps).index("Found in active cohort")) == reverse


def test_dense_score_plot_keeps_every_rank_without_occluding_white_borders():
    ranks = np.arange(1, 20002)
    rows = pd.DataFrame({"Rank": ranks, "Gene": ranks.astype(str), "Score": 1 / ranks,
                         "Selected": ranks <= 100})
    figure = ranking_plot(rows, FinderOptions(), 100)
    assert [trace.name for trace in figure.data] == ["Excluded", "Sent"]
    assert all(trace.type == "scattergl" and trace.marker.line.width == 0 for trace in figure.data)
    np.testing.assert_array_equal(np.sort(np.concatenate([trace.x for trace in figure.data])), ranks)
    for trace in figure.data:
        np.testing.assert_array_equal(np.asarray(trace.text, dtype=int), trace.x)
        np.testing.assert_allclose(trace.y, 1 / trace.x)
        assert trace.customdata is None and "%{y:" in trace.hovertemplate
    assert figure.layout.shapes[0].x0 == 100
    assert any(note.text == "K = 100" for note in figure.layout.annotations)


def test_elbow_plot_distinguishes_applied_and_suggested_k_on_both_backends(monkeypatch):
    from survsig_remastered import finder_plots
    from survsig_remastered.large_plots import render_image

    ranks = np.arange(1, 21)
    rows = pd.DataFrame({"Rank": ranks, "Gene": ranks.astype(str), "Score": 1 / ranks,
                         "Selected": ranks <= 10})
    plot = ranking_plot(rows, FinderOptions(), 10, elbow_rank=4)
    assert [shape.x0 for shape in plot.layout.shapes] == [10, 4]
    assert plot.layout.shapes[0].line.color != plot.layout.shapes[1].line.color
    merged = ranking_plot(rows, FinderOptions(), 10, elbow_rank=10)
    assert len(merged.layout.shapes) == 1 and "Elbow" in merged.layout.annotations[0].text
    monkeypatch.setattr(finder_plots, "use_static", lambda n: True)
    dense = ranking_plot(rows, FinderOptions(), 10, elbow_rank=4)
    assert dense.reference[0] == 10 and dense.elbow_rank == 4
    assert render_image(dense, "png").startswith(b"\x89PNG")


@pytest.mark.parametrize("count,backend", [(2000, "scatter"), (2001, "scattergl"), (20001, "scattergl")])
def test_effect_plot_keeps_gene_hover_and_original_p_values_across_backends(count, backend):
    ranks = np.arange(1, count + 1)
    rows = pd.DataFrame({"Rank": ranks, "Gene": ranks.astype(str), "Difference": ranks - 123,
                         "Adjusted P": (ranks - 1) / count, "Selected": ranks <= 50})
    options = FinderOptions(method=MANN, groups=("Y", "X"))
    fig = ranking_plot(rows, options, 50)
    assert sum(len(trace.x) for trace in fig.data) == count
    for trace in fig.data:
        assert trace.type == backend and np.isfinite(trace.y).all()
        genes = np.asarray(trace.text, dtype=int)
        np.testing.assert_array_equal(trace.x, genes - 123)
        np.testing.assert_array_equal(trace.customdata, (genes - 1) / count)
    assert fig.layout.shapes[0].y0 == pytest.approx(-np.log10(options.alpha))


def _webgl_app():
    from functools import partial

    import numpy as np
    import pandas as pd
    from survsig_remastered.finder_core import FinderOptions
    from survsig_remastered.finder_plots import STATUS_COLORS, ranking_plot
    from survsig_remastered.finder_view import _plot

    ranks = np.arange(1, 20002)
    rows = pd.DataFrame({"Rank": ranks, "Gene": ranks.astype(str), "Score": 1 / ranks,
                         "Selected": ranks <= 100})
    _plot("ranking", partial(ranking_plot, rows, FinderOptions(), 100), STATUS_COLORS, "Selection")


def test_webgl_downloads_are_lazy_and_use_edited_markers(monkeypatch):
    import plotly.graph_objects as go
    from survsig_remastered import finder_view

    actions = {}
    formats = []

    def render(figure, **kwargs):
        assert all(trace.type == "scattergl" and trace.marker.size == 8. for trace in figure.data)
        assert sum(len(trace.x) for trace in figure.data) == 20001
        formats.append(kwargs["format"])
        return b"rendered"

    monkeypatch.setattr(go.Figure, "to_image", render)
    monkeypatch.setattr(finder_view, "render_plot_downloads",
                        lambda files, *, key, render_on_download: actions.update(render_on_download))
    app = AppTest.from_function(_webgl_app).run(timeout=20)
    assert not app.exception and len(app.get("plotly_chart")) == 1
    app.number_input(key="finder_marker_size:score_curve").set_value(8.).run()
    assert not app.exception and formats == []
    assert actions["Download PNG"]() == actions["Download PDF"]() == b"rendered"
    assert formats == ["png", "pdf"]


def test_f_scores_use_effective_k_and_mark_infinity():
    table = _result().table
    table.loc[1, "Score"] = np.inf
    figure = ranking_plot(table, FinderOptions(method=CONTINUOUS, count=10), 2)
    assert figure.layout.shapes[0].x0 == 2
    assert all(np.isfinite(trace.y).all() for trace in figure.data)
    assert any("∞" in note.text for note in figure.layout.annotations)
    assert np.isinf(table.Score.iloc[1])


@pytest.mark.parametrize("method,model", [
    ("Artificial Neural Network", "ANN"), ("Nearest Centroid", "Nearest Centroid"), ("Naive Bayes", "Naive Bayes"),
])
def test_classifier_plots_distinguish_training_f_scores_from_model_predictions(method, model):
    options = FinderOptions(method=method, groups=("Y", "X"))
    fig = ranking_plot(_result().table, options, 2)
    assert model in fig.layout.title.text
    assert fig.layout.yaxis.title.text == "F statistic"
    data = _reference()
    values = data.expression.loc["A", _result().samples]
    fig = distribution(values, options, data.annotations.NE, {"X": "#446677", "Y": "#669955"})
    assert "Reference training" in fig.layout.title.text


@pytest.mark.parametrize("method", [KRUSKAL, MANN])
def test_two_groups_display_adjusted_p_with_zero_floor(method):
    table = _result().table.assign(Difference=[-1., 2., np.nan], **{"Adjusted P": [.04, 0., np.nan]})
    options = FinderOptions(method=method, groups=("X", "Y"), alpha=.01)
    fig = ranking_plot(table, options, 1)
    assert sorted(x for trace in fig.data for x in trace.x) == [-1, 2]
    assert all(np.isfinite(trace.y).all() for trace in fig.data)
    assert "X − Y" in fig.layout.xaxis.title.text
    assert fig.layout.shapes[0].y0 == pytest.approx(2)
    assert any("shown at" in note.text for note in fig.layout.annotations)
    assert table["Adjusted P"].iloc[1] == 0


def test_multigroup_uses_top_h_and_reports_p():
    table = _result().table.assign(**{"Adjusted P": [.04, 0., np.nan]})
    fig = ranking_plot(table, FinderOptions(method=KRUSKAL, groups=("X", "Y", "Z")), 1)
    assert "H" in fig.layout.xaxis.title.text
    assert "0.04" in " ".join(fig.layout.yaxis.ticktext)
    assert sorted(x for trace in fig.data for x in trace.x) == [1, 2]


def test_applied_training_subset_group_order_and_sample_count():
    data = _reference()
    labels = data.annotations.NE
    values = data.expression.loc["A", _result().samples]
    figure = distribution(values, FinderOptions(method=CONTINUOUS, groups=("Y", "X")), labels,
                          {"X": "#446677", "Y": "#669955"})
    assert "A" in figure.layout.title.text and "n=2" in figure.layout.title.text
    points = [t for t in figure.data if t.type == "scatter"]
    assert [t.name for t in points] == ["Y", "X"]
    assert [t.text[0] for t in points] == ["s1", "s0"]


def _app():
    import streamlit as st

    from survsig_remastered.finder_view import render_results

    render_results(*st.session_state["fixture"])


def test_scoped_plot_controls_and_filter_do_not_change_handoff(monkeypatch):
    from survsig_remastered import finder_view

    plots = {}
    monkeypatch.setattr(finder_view, "render_plot_downloads",
                        lambda files, *, key, render_on_download: plots.update({key: render_on_download}))
    data, result = _reference(), _result()
    exports = {
        "gene_list.csv": CsvResult(result.genes.to_series(), index=False, header=False),
        "finder_ranking.csv": CsvResult(result.table, index=False),
        "finder_samples.csv": CsvResult(result.counts, index=False),
    }
    original = result.table.copy()
    app = AppTest.from_function(_app)
    app.session_state["fixture"] = data, FinderOptions(count=2), result, exports
    app.run(timeout=20)
    assert not app.exception and not app.error
    assert len(plots) == 2 and all(len(actions) == 2 for actions in plots.values())
    assert len(app.get("plotly_chart")) == 2
    assert [p.proto.popover.label for p in app.get("popover")].count("Plot advanced settings") == 2
    app.text_input(key="finder_search").input(".")
    app.segmented_control(key="finder_filter").set_value("Excluded")
    app.selectbox(key="finder_gene").select("B.1")
    app.number_input(key="finder_marker_size:ranking").set_value(12.).run()
    assert not app.exception and not app.error
    assert app.dataframe[-1].value.Gene.tolist() == ["B.1"]
    assert app.number_input(key="finder_marker_size:expression").value == 0
    pd.testing.assert_frame_equal(exports["finder_ranking.csv"].table, original)
    assert exports["gene_list.csv"].table.tolist() == ["A"]
    app.selectbox(key="finder_gene").select("C").run()
    assert len(app.get("plotly_chart")) == 1 and not app.exception
    assert any("finite" in message.value for message in app.info)


@pytest.mark.parametrize("method,groups", [
    (CONTINUOUS, ("B", "A")), (MANN, ("B", "A")), (KRUSKAL, ("A", "B", "C")),
])
def test_applied_clinical_results_show_actual_ranked_samples_and_zero_hits(method, groups):
    from survsig_remastered.finder_core import FinderCache
    from survsig_remastered.finder_expression import project_result
    from survsig_remastered.finder_stats import clinical_result

    samples = [f"S{i}" for i in range(12)]
    meta = pd.DataFrame({"NE": list("AAAABBBBCCCC")}, index=samples)
    expr = pd.DataFrame(np.tile(np.arange(4), (5, 3)), columns=samples, index=list("abcde"))
    data = CohortData("Fixture", expr, meta, pd.DataFrame(columns=["Time", "Status"]), "OS", ("NE",))
    options = FinderOptions(method=method, field="NE", groups=groups,
                            top=4 if method == KRUSKAL else None)
    cache = FinderCache()
    raw = clinical_result(data, options, cache, None)
    result = project_result(raw, data, options, cache, None)
    app = AppTest.from_function(_app)
    app.session_state["fixture"] = data, options, result, {"finder_ranking.csv": CsvResult(result.table)}
    app.run(timeout=20)
    assert not app.exception and not app.error
    assert len(app.get("plotly_chart")) == 2
    assert any("ranking: " + str(len(result.samples)) in c.value for c in app.caption)
    if method != CONTINUOUS:
        assert not len(result.genes)
        assert any("No genes were sent" in msg.value for msg in app.info)
