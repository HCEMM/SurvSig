"""Integration across clinical data, applied clusters, session caching and Download Result."""

from dataclasses import replace
from io import BytesIO
from types import SimpleNamespace
from unittest.mock import Mock
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import finder_core, statistics, statistics_associations as engine, statistics_plots
from survsig_remastered.cohort import CohortData
from survsig_remastered.results_export import CsvResult, build_result_zip
from survsig_remastered.statistics_session import (
    EXPLORATORY, AssociationSession, Options, finder_outcome, sample_labels,
)


@pytest.fixture
def study():
    ids = pd.Index([f"sample-{n}" for n in range(60)], name="Samples")
    annotations = pd.DataFrame({
        "NAPY": list("AABBCC") * 10, "Sex": ["M", "F", "NA_Sex", "F"] * 15,
        "Diagnosis Age": np.arange(60) + 35, "UICC": ["IA"] * 60, "Chemotherapy": ["NA"] * 60,
        "Status": np.arange(60) % 2, "OS.time": np.arange(60), "Sample ID": ids,
    }, index=ids)
    rng = np.random.default_rng(832)
    survival = pd.DataFrame({"Time": rng.exponential(10, len(ids)), "Status": rng.binomial(1, .7, len(ids))},
                            index=ids).iloc[3:]
    data = CohortData("George-SCLC", pd.DataFrame(columns=ids), annotations, survival, "OS",
                      ("NAPY", "Sex", "UICC"), "revision")
    samples = pd.DataFrame({"Cluster": ["S1", "S2", "S3"] * 20}, index=ids[::-1])
    return data, samples


def test_relevant_fields_are_aligned_with_clusters_without_endpoint_filtering(study):
    data, samples = study
    session = AssociationSession()
    labels = sample_labels(samples, data)
    base, source, raw = session.inputs(data, labels)
    fields, excluded = session.features(source, raw)
    assert list(fields) == ["NAPY", "Sex", "Age"]
    assert fields.index.equals(labels.index)
    assert fields.Age.iloc[0] == 94 and fields.Sex.isna().sum() == 15
    assert excluded == {"UICC": "One observed value", "Chemotherapy": "No observed values"}
    for changed in [replace(data, endpoint="DFI", survival=data.survival.iloc[:0]),
                    replace(data, annotations=data.annotations.assign(Status=0))]:
        assert session.inputs(changed, labels)[:2] == (base, source)
    for changed in [replace(data, cache_token="new"),
                    replace(data, annotations=data.annotations.assign(NAPY="A"))]:
        assert session.inputs(changed, labels)[1] != source
    for other in (labels.iloc[:-1], labels.iloc[::-1], labels.replace("S2", "S3")):
        assert session.inputs(data, other)[1] != source
    with pytest.raises(ValueError, match="unique"):
        sample_labels(pd.concat([samples, samples.iloc[:1]]), data)
    with pytest.raises(ValueError, match="current cohort"):
        sample_labels(samples.rename(index={samples.index[0]: "new"}), data)


def test_overview_reuses_global_tests_but_recomputes_bh_and_never_crosses_sessions(study, monkeypatch):
    data, samples = study
    labels = sample_labels(samples, data)
    session = AssociationSession()
    base, source, raw = session.inputs(data, labels)
    features, _ = session.features(source, raw)
    fn = Mock(wraps=engine._field_result)
    monkeypatch.setattr(engine, "_field_result", fn)
    options = Options(resamples=999)
    key, (full, table) = session.overview(base, features, labels, options)
    dkey, detail = session.detail(base, features.NAPY, labels, options)
    session.current = source, key, dkey, "NAPY"
    assert fn.call_count == 3 and full.N.to_list() == [60, 45, 60]
    assert AssociationSession().cache.get(key) is None
    _, (subset, _) = session.overview(base, features[["Sex"]], labels, options)
    assert fn.call_count == 3
    assert subset.iloc[0]["BH p"] == full.p.iloc[1]
    session.overview(base, features, labels, replace(options, seed=3))
    assert fn.call_count == 5  # Only categorical tests depend on the Monte Carlo options.
    current = session.restore(source)
    pd.testing.assert_frame_equal(current[0], full)
    pd.testing.assert_frame_equal(current[1], table)
    pd.testing.assert_frame_equal(current[3].counts, detail.counts)
    monkeypatch.setattr(finder_core, "ML_CACHE_TTL_SECONDS", 0)
    assert session.restore(source) is None and session.cache.size == 0
    assert session.current is None


def _app():
    import streamlit as st
    from types import SimpleNamespace
    from streamlit.runtime.scriptrunner import get_script_run_ctx
    from survsig_remastered.statistics import render_statistics

    state = st.session_state
    get_script_run_ctx().session_id = state.test_session_id
    exports = dict(state.finder)
    render_statistics(state.data, SimpleNamespace(samples=state.samples), exports, active=state.visible)
    state.exported = exports


def _panel(study, visible=True, outcome=""):
    from uuid import uuid4
    app = AppTest.from_function(_app, default_timeout=15)
    app.session_state.test_session_id = str(uuid4())
    app.session_state.data, app.session_state.samples = study
    app.session_state.visible = visible
    app.session_state.finder = _finder(outcome) if outcome else {}
    return app.run()


def _finder(outcome, cohort="George-SCLC"):
    return {"finder_settings.csv": CsvResult(pd.DataFrame([{
        "Reference": cohort, "Ranking samples": 40, "Clinical detail": outcome,
    }]), index=False)}


def test_hidden_export_never_refits_renders_or_mixes_selections(study, monkeypatch):
    calls = Mock(wraps=engine.association_overview)
    monkeypatch.setattr(engine, "association_overview", calls)
    app = _panel(study, visible=False)
    state = app.session_state
    assert not app.exception and not app.error and not state.exported and not calls.called
    assert "_statistics_session" not in state
    state.visible = True
    app.run()
    assert not app.exception and not app.error
    assert len(app.get("plotly_chart")) == 4 and calls.call_count == 1
    archive = build_result_zip(None, tables=state.exported)
    with ZipFile(BytesIO(archive)) as z:
        assert len(z.namelist()) == 9
        assert all(path.endswith(".csv") for path in z.namelist())
        assert pd.read_csv(z.open("statistics_counts.csv"), index_col=0).values.sum() == 60
        matrix = pd.read_csv(z.open("statistics_pairwise_bh.csv"), index_col=0)
        pairs = state.exported["statistics_pairwise.csv"].table
        assert matrix.notna().sum().sum() == 3
        for _, pair in pairs.iterrows():
            assert matrix.loc[pair.B, pair.A] == pytest.approx(pair["BH p"])
            assert pd.isna(matrix.loc[pair.A, pair.B])
    selector = next(item for item in app.selectbox if item.label == "Compare clusters by")
    selector.select("Age").run()
    assert not app.exception and not app.error and calls.call_count == 1
    table_key = selector.key.replace("statistics_variable_", "statistics_rows_")
    assert state[table_key]["selection"]["rows"] == [2]
    assert "statistics_counts.csv" not in state.exported
    assert state.exported["statistics_pairwise.csv"].table.Variable.eq("Age").all()
    state.visible = False
    state.data = replace(state.data, endpoint="PFI", survival=state.data.survival.iloc[0:0])
    app.run()
    assert not app.exception and not app.error and not app.get("plotly_chart")
    assert len(state.exported) == 6 and calls.call_count == 1
    state.samples = state.samples.iloc[1:]
    app.run()
    assert not state.exported and calls.call_count == 1
    state.samples = None
    app.run()
    assert "_statistics_session" not in state and not state.exported


def test_no_endpoint_allows_comparisons_and_marks_finder_selection(study):
    data, samples = study
    app = _panel((replace(data, survival=data.survival.iloc[:0]), samples), outcome="NAPY")
    assert not app.error and not app.exception and EXPLORATORY in app.warning[0].value
    results = app.session_state.exported
    overview = results["statistics_overview.csv"].table
    assert overview["Selection note"].to_list() == [EXPLORATORY, "", ""]
    assert results["statistics_pairwise.csv"].table["Selection note"].eq(EXPLORATORY).all()
    assert finder_outcome(_finder("NAPY", cohort="Jiang-SCLC"), data) == ""
    app.segmented_control(key="statistics_view").set_value("Cox regression").run()
    assert not app.exception and not app.error and "No OS survival data" in app.info[0].value
    assert "statistics_overview.csv" in app.session_state.exported


def test_cox_and_association_exports_share_only_the_applied_clusters(study):
    app = _panel(study, outcome="OS Status (event)")
    state = app.session_state
    app.segmented_control(key="statistics_view").set_value("Cox regression").run()
    assert not app.exception and not app.error and EXPLORATORY in app.warning[0].value
    next(button for button in app.button if button.label == "Fit Cox model").click().run()
    assert not app.exception and not app.error
    test = "statistics_cox_global_test.csv"
    assert state.exported[test].table.Interpretation.iat[0] == EXPLORATORY
    assert state.exported[test].table.Samples.iat[0] == 57
    app.segmented_control(key="statistics_view").set_value("Clinical associations").run()
    assert not app.error and test in state.exported
    state.visible = False
    state.data = replace(state.data, endpoint="PFI")
    app.run()
    assert not app.exception and test not in state.exported and "statistics_overview.csv" in state.exported


def test_cluster_order_prefers_current_heatmap_then_falls_back_to_grouping(study, monkeypatch):
    _, samples = study
    labels = samples.Cluster
    style = SimpleNamespace(order=SimpleNamespace(columns=SimpleNamespace(order=labels.index[::-1])))
    monkeypatch.setattr(statistics.st, "session_state", {"_clustering_heatmap_render": (None, style)})
    assert statistics._annotation_order(labels).index.equals(labels.index[::-1])
    short = labels.iloc[:-1]
    assert statistics._annotation_order(short).equals(short.sort_values(kind="stable"))


def test_same_chart_is_reused_and_style_changes_only_redraw_that_chart(study, monkeypatch):
    original = statistics_plots.composition_plot
    calls = []

    def composition_plot(*args, **kwargs):
        calls.append(kwargs["style"].font)
        return original(*args, **kwargs)

    monkeypatch.setattr(statistics_plots, "composition_plot", composition_plot)
    app = _panel(study)
    app.run()
    assert not app.error and not app.exception and calls == [13]
    app.number_input(key="statistics_composition:font").set_value(16).run()
    assert not app.error and not app.exception and calls == [13, 16]
    _panel(study)
    assert calls == [13, 16, 13]


def test_matrix_distinguishes_blank_diagonal_and_skipped_pairs():
    labels = pd.Series(["S1", "S2", "S3", "S4"] * 4)
    values = pd.Series(["X", "Y", "X", None] * 4)
    detail = engine.association_detail(values, labels)
    for column, matrix in detail.matrices.items():
        assert matrix.loc["S1", "S1"] == matrix.loc["S1", "S2"] == ""
        assert matrix.loc["S3", "S1"] == matrix.loc["S4", "S3"] == "NA"
        assert float(matrix.loc["S3", "S2"]) == detail.pairwise.loc[3, column]



def test_table_and_pairwise_matrix_open_without_touching_clustering(study):
    app = _panel(study)
    before = app.session_state.samples.copy()
    app.session_state.statistics_pairs = True
    app.session_state.statistics_table1 = True
    app.run()
    assert not app.exception and not app.error
    assert len(app.dataframe) == 4
    app.segmented_control(key="statistics_matrix").set_value("p").run()
    assert not app.exception and not app.error
    pd.testing.assert_frame_equal(app.session_state.samples, before)


def test_statistics_downloads_only_register_current_tables_while_open(study):
    app = _panel(study)
    assert not any(key.startswith("statistics_download:") for key in (d.key or "" for d in app.download_button))
    app.session_state.statistics_tables = True
    app.run()
    assert not app.exception
    assert app.download_button(key="statistics_download:statistics_counts.csv").label == "Observed counts"
    next(item for item in app.selectbox if item.label == "Compare clusters by").select("Age").run()
    assert "Observed counts" not in [item.label for item in app.download_button]
    assert "Pairwise comparisons" in [item.label for item in app.download_button]
    app.segmented_control(key="statistics_view").set_value("Cox regression").run()
    assert not app.exception
    assert "Pairwise comparisons" not in [item.label for item in app.download_button]


def test_empty_cluster_state_and_unusable_fields_do_not_keep_exports(study):
    data, samples = study
    app = _panel(study)
    app.session_state.data = replace(data, annotations=data.annotations.assign(
        Sex="F", NAPY="A", **{"Diagnosis Age": np.nan},
    ))
    app.run()
    assert not app.error and not app.exception and not app.session_state.exported
    assert "No clinical" in app.info[0].value
    app.session_state.samples = samples.assign(Cluster="S1")
    app.run()
    assert not app.error and not app.exception and "at least two" in app.info[0].value
    assert "_statistics_session" not in app.session_state


@pytest.mark.parametrize("one_cluster", [False, True])
def test_annotation_preview_before_clustering_is_lazy_and_preserves_sidebar_samples(study, monkeypatch, one_cluster):
    from survsig_remastered import statistics_session

    data, samples = study
    data = replace(data, survival=data.survival.iloc[:0])
    samples = samples.assign(Cluster="S1") if one_cluster else None
    clean = Mock(wraps=statistics_session._features)
    render = Mock(wraps=statistics_plots.annotation_plot)
    render.__name__ = "annotation_plot"
    monkeypatch.setattr(statistics_session, "_features", clean)
    monkeypatch.setattr(statistics_plots, "annotation_plot", render)
    app = _panel((data, samples))
    state = app.session_state
    assert not app.error and not app.exception and not app.get("plotly_chart")
    assert not clean.called and not render.called and not state.exported
    state.statistics_annotations = True
    app.run()
    assert not app.error and not app.exception and len(app.get("plotly_chart")) == 1
    tracks = render.call_args.args[0]
    assert tracks.index.equals(data.annotations.index)
    assert list(tracks) == ["NAPY", "Sex", "UICC"]
    assert tracks.Sex.isna().sum() == 15
    assert "Cluster" not in tracks and "Status" not in tracks
    assert not state.exported and "_statistics_session" not in state
    app.run()
    assert clean.call_count == render.call_count == 1
    state.samples = None
    state.data = data.for_samples(data.annotations.index[::-3])
    app.run()
    assert not app.error and not app.exception and clean.call_count == render.call_count == 2
    assert render.call_args.args[0].index.equals(state.data.annotations.index)
    state.visible = False
    app.run()
    assert not app.error and not app.exception and not app.get("plotly_chart") and not state.exported


def test_annotation_preview_resets_unavailable_tracks_on_cohort_change(study):
    data, _ = study
    app = _panel((data, None))
    app.session_state.statistics_annotations = True
    app.run()
    key = "statistics_annotations:tracks"
    app.multiselect(key=key).set_value(["Sex"]).run()
    app.session_state.data = replace(data, cohort="TCGA", subtype_fields=("Cancer Type",),
                                     annotations=pd.DataFrame({"Cancer Type": "CHOL"}, index=data.annotations.index))
    app.run()
    assert not app.error and not app.exception and len(app.get("plotly_chart")) == 1
    assert app.multiselect(key=key).value == ["Cancer Type"]
    app.multiselect(key=key).set_value([]).run()
    assert not app.get("plotly_chart")
