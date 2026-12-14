from dataclasses import replace
from io import BytesIO

import numpy as np
import pandas as pd
import pytest
from PIL import Image
from scipy.stats import chi2
from statsmodels.duration.hazard_regression import PHReg

from survsig_remastered.cohort import CohortData
from survsig_remastered.statistics_cox import _identity
from survsig_remastered.statistics_cox_model import (
    cox_samples, fit_cluster_cox, prepare_statistics_cox, selected_cox_frame,
)
from survsig_remastered.statistics_cox_plots import cox_plot_bytes


@pytest.fixture
def rows():
    rng = np.random.default_rng(814)
    frame = pd.DataFrame({
        "Time": rng.integers(1, 21, 180),
        "Status": rng.binomial(1, .7, 180),
        "Cluster": np.tile(["S1", "S2", "S3"], 60),
        "Sex": rng.choice(["F", "M"], 180),
        "Age": rng.integers(40, 80, 180).astype(float),
    }, index=[f"sample_{i}" for i in range(180)])
    frame.loc[frame.index[:5], "Age"] = np.nan
    frame.loc[frame.index[4:11], "Sex"] = None
    return frame


def _cohort(rows, cohort="George-SCLC"):
    source = {"George-SCLC": "Diagnosis Age", "TCGA": "age_at_initial_pathologic_diagnosis"}[cohort]
    annotations = rows[["Age", "Sex"]].rename(columns={"Age": source})
    return CohortData(cohort, pd.DataFrame(columns=rows.index), annotations,
                      rows[["Time", "Status"]].iloc[2:], "OS", ())


@pytest.mark.parametrize("cohort", ["George-SCLC", "TCGA"])
def test_endpoint_age_rare_levels_and_exclusions(rows, cohort):
    data = _cohort(rows, cohort)
    labels = rows.Cluster.iloc[::-1].copy()
    labels.iloc[0] = "Rare"
    inputs = prepare_statistics_cox(data, labels)
    assert inputs.frame.index.equals(labels.index[:-2])
    assert inputs.frame.Cluster.isna().sum() == 1
    assert inputs.frame.Age.isna().sum() == 3
    assert prepare_statistics_cox(data, labels, 1).frame.Cluster.notna().all()
    samples = cox_samples(labels, inputs.frame, ("Cluster", "Age"))
    assert samples.Included.sum() == len(rows) - 6
    assert samples.Sample.tolist() == labels.index.tolist()
    assert samples["Missing or filtered"].value_counts().to_dict() == {
        "": 174, "Missing or invalid endpoint": 2, "Age": 3, "Cluster": 1,
    }


@pytest.mark.parametrize("cohort", [
    "Jiang-SCLC", "George-LCNEC", "Fernandez-Carcinoid", "Alcala-Carcinoid", "Liu-SCLC",
])
def test_original_cluster_cox_annotations_are_available_and_invalidate_cache_only_in_statistics(rows, cohort):
    from survsig_remastered.ssgsea_cox_model import prepare_cox_data

    data = _cohort(rows)
    annotations = data.annotations.assign(EMT=["E", "M"] * 90, NE=["L", "H"] * 90,
                                          NAPY=list("ABCD") * 45)
    data = replace(data, cohort=cohort, annotations=annotations)
    expected = {"EMT", "NE"} if cohort == "Jiang-SCLC" else {"EMT", "NE", "NAPY"}
    inputs = prepare_statistics_cox(data, rows.Cluster)
    assert set(inputs.options) == {"Cluster", *expected}
    assert set(inputs.filtered) == set(inputs.options)
    assert not expected.intersection(inputs.defaults)
    assert prepare_cox_data(data, rows).options == ("Cluster",)
    initial = _identity(data, rows.Cluster)
    for field in expected:
        assert _identity(replace(data, annotations=annotations.assign(**{field: "Changed"})), rows.Cluster) != initial


def test_minimum_category_size_is_checked_before_and_after_intersecting_selected_fields(rows):
    rows = rows.iloc[:13]
    data = _cohort(rows)
    annotations = data.annotations.assign(
        EMT=list("AAAAABBBCCCCC"), NE=[*list("XXXXYYY"), None, *list("ZZZZZ")],
        NAPY=list("AB" + "A" * 10 + "B"), Gender=list("FFFFFFMMMMMMM"),
    )
    data = replace(data, cohort="Alcala-Carcinoid", annotations=annotations, survival=rows[["Time", "Status"]])
    inputs = prepare_statistics_cox(data, rows.Cluster)
    assert "NAPY" not in inputs.options
    assert "NAPY" in prepare_statistics_cox(data, rows.Cluster, minimum=2).options
    before = inputs.frame.copy()
    fields = ("EMT", "NE")
    frame = selected_cox_frame(inputs, fields, 3)
    # One missing NE leaves two B, and removing those leaves only one Y.
    assert frame.dropna().index.equals(rows.index[[0, 1, 2, 3, 8, 9, 10, 11, 12]])
    assert frame.dropna().EMT.value_counts().to_dict() == {"C": 5, "A": 4}
    assert cox_samples(rows.Cluster, frame, fields)["Missing or filtered"].value_counts().to_dict() == {
        "": 9, "EMT": 2, "NE": 2,
    }
    pd.testing.assert_frame_equal(inputs.frame, before)


def test_statistics_minimum_also_applies_to_optional_fields_without_changing_score_based_cox(rows):
    from survsig_remastered.ssgsea_cox_model import prepare_cox_data

    data = _cohort(rows)
    data.annotations["Sex"] = "F"
    data.annotations.loc[rows.index[-2:], "Sex"] = "M"
    assert "Sex" not in prepare_statistics_cox(data, rows.Cluster).options
    assert "Sex" in prepare_statistics_cox(data, rows.Cluster, minimum=2).options
    assert "Sex" in prepare_cox_data(data, rows).options


def _comparison(cases, covariates):
    return PHReg(cases.Time, covariates, status=cases.Status, ties="efron").fit()


def test_nested_lrt_and_all_three_models_match_independent_phreg_on_the_same_rows(rows):
    result = fit_cluster_cox(rows, ("Age", "Sex"), {"Cluster": "S1", "Sex": "F"}, total=190)
    cases = rows.dropna()
    assert len(cases) == 169
    assert result.estimates["Excluded"].eq(21).all()
    assert result.models.Samples.eq(len(cases)).all()
    assert result.models.Events.eq(cases.Status.sum()).all()
    groups = pd.get_dummies(cases.Cluster, drop_first=True, dtype=float)
    clinical = pd.DataFrame({"Age": cases.Age, "Sex": cases.Sex.eq("M").astype(float)})
    expected = {
        "Adjusted": _comparison(cases, pd.concat([groups, clinical], axis=1)),
        "Clinical only": _comparison(cases, clinical),
        "Unadjusted": _comparison(cases, groups),
    }
    for model, fit in expected.items():
        terms = result.estimates.loc[result.estimates.Model.eq(model)]
        np.testing.assert_allclose(terms.HR, np.exp(fit.params), rtol=1e-6)
        np.testing.assert_allclose(terms[["Lower 95% CI", "Upper 95% CI"]], np.exp(fit.conf_int()), rtol=1e-6)
        np.testing.assert_allclose(terms["Wald p"], fit.pvalues, atol=1e-6)
    lr = 2 * (expected["Adjusted"].llf - expected["Clinical only"].llf)
    test = result.global_test.iloc[0]
    assert test.df == 2
    assert test["LR statistic"] == pytest.approx(lr)
    assert test["Global cluster p"] == pytest.approx(chi2.sf(lr, 2))
    assert not result.diagnostic_issue
    assert result.diagnostics["PH p"].between(0, 1).all()
    assert result.diagnostics.Variable.tolist() == ["Cluster", "Cluster", "Age", "Sex"]
    assert result.residuals.columns[2:].tolist() == result.diagnostics.Term.tolist()
    assert set(result.residuals.Sample) == set(cases.index[cases.Status.eq(1)])
    np.testing.assert_array_equal(result.residuals.Time, cases.loc[result.residuals.Sample, "Time"])


def test_one_model_without_covariates_and_reference_reversal(rows):
    frame = rows[rows.Cluster.ne("S3")]
    a = fit_cluster_cox(frame, (), {"Cluster": "S1"})
    b = fit_cluster_cox(frame, (), {"Cluster": "S2"})
    assert a.models.Model.tolist() == ["Unadjusted"]
    assert a.global_test.Baseline.tolist() == ["Null"]
    assert a.models.Samples.iat[0] == len(frame)
    assert len(a.estimates) == len(b.estimates) == 1
    assert a.estimates.HR.iat[0] == pytest.approx(1 / b.estimates.HR.iat[0])
    assert a.estimates["Lower 95% CI"].iat[0] == pytest.approx(1 / b.estimates["Upper 95% CI"].iat[0])
    assert a.global_test["Global cluster p"].iat[0] == pytest.approx(b.global_test["Global cluster p"].iat[0])


def test_standalone_clinical_model_accepts_five_fields_and_does_not_require_cluster_contrasts(rows):
    rng = np.random.default_rng(815)
    fields = ("Age", "Sex", "NE", "EMT", "NAPY")
    refs = {"Sex": "F", "NE": "A", "EMT": "A", "NAPY": "A"}
    frame = rows.drop(columns="Cluster").assign(**{
        field: rng.choice(["A", "B"], len(rows)) for field in fields[2:]
    })
    result = fit_cluster_cox(frame, fields, refs, include_cluster=False)
    assert result.models.Model.tolist() == ["Clinical only"]
    assert result.global_test.empty and result.prediction is None
    assert result.diagnostics.Variable.tolist() == result.estimates.Variable.tolist() == list(fields)
    cases = frame.dropna()
    design = pd.DataFrame({field: cases[field].ne(ref) for field, ref in refs.items()})
    expected = _comparison(cases, pd.concat([cases.Age, design.astype(float)], axis=1))
    np.testing.assert_allclose(result.estimates.HR, np.exp(expected.params), rtol=1e-6)


def test_age_decade_changes_units_only(rows):
    one = fit_cluster_cox(rows, ("Age",), {"Cluster": "S1"})
    ten = fit_cluster_cox(rows, ("Age",), {"Cluster": "S1"}, age_years=10)
    ages = one.estimates.Variable.eq("Age")
    np.testing.assert_allclose(ten.estimates.loc[ages, "HR"], one.estimates.loc[ages, "HR"] ** 10)
    assert ten.estimates.loc[ages, "Contrast"].eq("Per 10 years").all()
    np.testing.assert_allclose(ten.estimates["Wald p"], one.estimates["Wald p"])
    np.testing.assert_allclose(ten.diagnostics["PH p"], one.diagnostics["PH p"])


def test_invalid_levels_events_and_collinearity(rows):
    with pytest.raises(ValueError, match="No events remain"):
        fit_cluster_cox(rows.assign(Status=0), (), {"Cluster": "S1"})
    rows.loc[rows.Cluster.eq("S1"), "Age"] = np.nan
    with pytest.raises(ValueError, match="absent from complete cases"):
        fit_cluster_cox(rows, ("Age",), {"Cluster": "S1"})
    with pytest.raises(ValueError, match="collinear"):
        fit_cluster_cox(rows.assign(Copy=rows.Cluster), ("Copy",), {"Cluster": "S1", "Copy": "S1"})
    rows.loc[rows.Cluster.eq("S3"), "Status"] = 0
    with pytest.raises(ValueError, match="No events for Cluster = S3"):
        fit_cluster_cox(rows, (), {"Cluster": "S1"})


def test_export_identity_includes_survival_covariates_cluster_labels_and_order(rows):
    data = _cohort(rows)
    labels = rows.Cluster
    source = _identity(data, labels)
    assert source == _identity(data, labels.copy())
    assert source != _identity(replace(data, cache_token="new"), labels)
    assert source != _identity(replace(data, endpoint="PFI"), labels)
    assert source != _identity(data, labels.iloc[::-1])
    assert source != _identity(data, labels.replace("S2", "S1"))
    data.survival.iloc[0, 0] += 1
    assert source != _identity(data, labels)
    data.survival.iloc[0, 0] -= 1
    assert source == _identity(data, labels)
    data.annotations.iloc[-1, 0] += 5
    assert source != _identity(data, labels)


def test_both_figures_download_png_and_vector_pdf(rows):
    result = fit_cluster_cox(rows, ("Age",), {"Cluster": "S1"})
    forest = result.estimates[result.estimates.Model.ne("Clinical only")]
    residuals = result.residuals[["Time", "x0"]].rename(columns={"x0": "Residual"})
    for table, colors, title in (
        (forest, {"S2": "#377eb8", "S3": "#4daf4a", "Covariates": "#156790"}, ""),
        (residuals, {"Events": "#156790", "Trend": "#D23932"}, "S2 vs S1"),
    ):
        png = cox_plot_bytes(table, colors, "png", title=title)
        assert Image.open(BytesIO(png)).width >= 1000
        assert cox_plot_bytes(table, colors, "pdf", title=title).startswith(b"%PDF")


def _app(rows):
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.statistics_cox import render_statistics_cox
state = st.session_state
exports = {"other.csv": True}
render_statistics_cox(state.data, state.labels, state.palette, exports,
                      active=state.active, exploratory=state.exploratory)
state.exports = exports
""", default_timeout=15)
    app.session_state["data"] = _cohort(rows)
    app.session_state["labels"] = rows.Cluster
    app.session_state["palette"] = {"S1": "#3388AA", "S2": "#1122AA", "S3": "#993344"}
    app.session_state["active"] = True
    app.session_state["exploratory"] = True
    return app.run()


def test_session_caches_fits_and_only_exports_matching_nonexpired_results(rows, monkeypatch):
    from unittest.mock import Mock

    import survsig_remastered.finder_core as cache
    import survsig_remastered.statistics_cox as ui
    import survsig_remastered.statistics_cox_plots as plots

    fit = Mock(wraps=ui.fit_cluster_cox)
    render = Mock(wraps=plots.cox_plot_bytes)
    monkeypatch.setattr(ui, "fit_cluster_cox", fit)
    monkeypatch.setattr(plots, "cox_plot_bytes", render)
    app = _app(rows)
    state = app.session_state
    assert not app.exception
    assert state["exports"] == {"other.csv": True}
    assert not fit.called
    app.button[0].click().run()
    assert not app.exception
    assert fit.call_count == 1
    assert len(state["exports"]) == 7
    assert state["exports"]["statistics_cox_global_test.csv"].table.Interpretation.str.contains("Exploratory").all()
    app.run()
    assert fit.call_count == render.call_count == 1
    app.number_input[0].set_value(4).run()
    assert not app.exception
    assert state["exports"] == {"other.csv": True}
    app.number_input[0].set_value(3).run()
    app.button[0].click().run()
    assert not app.exception
    assert fit.call_count == 1
    assert len(state["exports"]) == 7
    state["palette"]["S1"] = "#000000"
    app.run()
    assert fit.call_count == 1
    assert render.call_count == 2
    assert not app.exception
    state["active"] = False
    app.run()
    assert not app.exception and not app.button and not app.multiselect
    assert len(state["exports"]) == 7
    state["data"] = replace(state["data"], endpoint="DSS")
    app.run()
    assert not app.exception
    assert state["exports"] == {"other.csv": True}
    state["active"] = True
    app.run().button[0].click().run()
    assert not app.exception
    assert fit.call_count == 2
    assert len(state["exports"]) == 7
    state["active"] = False
    monkeypatch.setattr(cache, "ML_CACHE_TTL_SECONDS", 0)
    app.run()
    assert state["exports"] == {"other.csv": True}


def test_missing_endpoint_and_hidden_initial_view_do_no_work(rows):
    app = _app(rows)
    state = app.session_state
    state["data"] = replace(state["data"], survival=rows[["Time", "Status"]].iloc[:0])
    app.run()
    assert not app.exception and not app.button
    assert app.info and "No OS survival data" in app.info[0].value
    assert state["exports"] == {"other.csv": True}
    state["active"] = False
    app.run()
    assert not app.exception and not app.info and not app.button
    assert "_statistics_cox" not in state


def test_standalone_toggle_drops_stale_cluster_exports_and_ignores_small_cluster_levels(rows):
    app = _app(rows)
    state = app.session_state
    state["labels"] = rows.Cluster.copy()
    state["labels"].iloc[-1] = "S4"
    app.run().button[0].click().run()
    assert not app.exception
    assert "statistics_cox_global_test.csv" in state["exports"]
    models = "statistics_cox_models.csv"
    count = state["exports"][models].table.Samples.iat[0]
    toggle = next(item for item in app.toggle if item.label == "Include sample cluster")
    toggle.set_value(False).run()
    assert state["exports"] == {"other.csv": True}
    app.button[0].click().run()
    assert not app.exception and not app.error
    assert "statistics_cox_global_test.csv" not in state["exports"]
    assert state["exports"][models].table.Model.tolist() == ["Clinical only"]
    assert state["exports"][models].table.Samples.iat[0] == count + 1
    assert not any("survival curves" in panel.label.lower() for panel in app.expander)
    assert any("Clinical only forest plot" in md.value for md in app.markdown)
    app.toggle(key=toggle.key).set_value(True).run()
    assert not app.exception and state["exports"] == {"other.csv": True}


def test_curves_and_swimmer_open_after_fit_and_reuse_predictions(rows, monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import statistics_cox, statistics_prediction

    fit = Mock(wraps=statistics_cox.fit_cluster_cox)
    predict = Mock(wraps=statistics_prediction.survival_curves)
    monkeypatch.setattr(statistics_cox, "fit_cluster_cox", fit)
    monkeypatch.setattr(statistics_prediction, "survival_curves", predict)
    app = _app(rows)
    assert not predict.called and not app.get("plotly_chart")
    app.button[0].click().run()
    assert not app.exception and len(app.get("plotly_chart")) == 2
    assert predict.call_count == 1
    app.session_state["statistics_cox_curves"] = False
    app.run()
    assert not app.exception and len(app.get("plotly_chart")) == 1
    assert any(widget.label == "Samples per page" for widget in app.selectbox)
    app.session_state["statistics_cox_curves"] = True
    app.run()
    assert not app.exception and len(app.get("plotly_chart")) == 2
    assert predict.call_count == 1
    key = "statistics_cox_curves:"
    app.segmented_control(key=key + "mode").set_value("Both").run()
    app.multiselect(key=key + "months").set_value(["6", "12", "24"]).run()
    assert not app.exception and predict.call_count == 1
    assert app.dataframe[0].value.shape == (6, 5)
    assert app.dataframe[0].value["24 mo"].eq("—").all()
    app.toggle(key=key + "ci").set_value(True).run()
    app.slider(key=key + "line").set_value(4.).run()
    assert not app.exception and predict.call_count == 2
    assert app.dataframe[0].value["6 mo"].str.contains("–").all()
    app.toggle(key=key + "ci").set_value(False).run()
    assert app.dataframe[0].value["6 mo"].str.contains("–").sum() == 0
    assert fit.call_count == 1 and predict.call_count == 2
    app.multiselect[0].set_value([]).run()
    assert not app.exception and not app.get("plotly_chart")
    app.button[0].click().run()
    assert not app.exception and len(app.get("plotly_chart")) == 2
    assert not [widget for widget in app.segmented_control if widget.key == key + "mode"]
    assert app.dataframe[0].value.Model.eq("Unadjusted").all()
    assert fit.call_count == 2 and predict.call_count == 3
    state = app.session_state["_statistics_cox"]
    assert 0 < state.curves.size <= 8 * 1024**2
    app.session_state["active"] = False
    app.run()
    assert not app.exception and not app.get("plotly_chart") and predict.call_count == 3


def test_landmarks_use_right_continuous_steps_without_extrapolation_and_export(rows):
    from survsig_remastered.statistics_curves import _csv, _months, survival_at, survival_plot
    from survsig_remastered.statistics_plots_figures import PlotStyle
    from survsig_remastered.statistics_prediction import survival_curves

    rows.iloc[12, 0] = 0
    rows.iloc[12, 1] = 1
    result = fit_cluster_cox(rows, ("Age",), {"Cluster": "S1"})
    curves = survival_curves(result.prediction, confidence=True)
    times = _months(["1", "0", "0.5", "1.0", "32"])
    assert times == [0, .5, 1, 32]
    for bad in ["-1", "NaN", "inf", "one"]:
        with pytest.raises(ValueError):
            _months([bad])
    table = survival_at(curves, times)
    assert table.loc[table.Time.eq(32), "Survival"].isna().all()
    initial = table.loc[table.Time.eq(0), "Survival"]
    assert initial.lt(1).all()
    np.testing.assert_array_equal(initial, table.loc[table.Time.eq(.5), "Survival"])
    variables = result.models.set_index("Model").Variables.to_dict()
    csv = pd.read_csv(BytesIO(_csv(table, "study", "OS", variables, True)))
    assert len(csv) == 24 and "Time (months)" in csv
    assert csv.Interpretation.str.contains("Exploratory").all()
    assert csv.loc[csv.Model.eq("Unadjusted"), "Variables"].eq("Cluster").all()
    colors = {"S1": "#3388AA", "S2": "#1122AA", "S3": "#993344"}
    fig = survival_plot(curves, "OS", colors, style=PlotStyle(), width=3., opacity=.14)
    assert len(fig.data) == 18 and all(trace.line.shape == "hv" for trace in fig.data)
    assert sum(trace.fill == "tonexty" for trace in fig.data) == 6
    assert [t.line.dash for t in fig.data[-6:]] == ["solid"] * 3 + ["dash"] * 3
    assert fig.data[-1].line.color == colors["S3"]
