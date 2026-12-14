from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest
from lifelines import CoxPHFitter
from streamlit.testing.v1 import AppTest

from survsig_remastered import ssgsea_cox, ssgsea_km
from survsig_remastered.numerical_cache import _content_key
from survsig_remastered.ssgsea_cox_model import fit_cox


@pytest.mark.parametrize("intermediate", [False, True])
def test_gene_pairwise_hr_keeps_high_first_while_risk_curves_start_with_low(intermediate):
    rng = np.random.default_rng(745)
    rows = pd.DataFrame({
        "Time": rng.integers(1, 21, 60), "Status": rng.binomial(1, 0.7, 60),
        "Cluster": np.tile(["Low", "High", "Intermediate"], 20),
    })
    if not intermediate:
        rows = rows[rows.Cluster != "Intermediate"]
    plot, summary, comparisons = ssgsea_km._km_analysis(_content_key(rows), "OS", rows, scope="gene")
    assert plot.groups == (("Low", "Intermediate", "High") if intermediate else ("Low", "High"))
    assert summary.Cluster_ID.tolist() == list(plot.groups)
    assert summary.Cluster_Size.tolist() == [curve[-1][0] for curve in plot.curves] == [20] * len(plot.groups)
    assert summary.Events.sum() == rows.Status.sum()
    assert ("Log-rank p" if intermediate else "Cox Wald p") in plot.annotation
    expected = ["High vs Intermediate", "High vs Low", "Intermediate vs Low"] if intermediate else ["High vs Low"]
    assert comparisons.Comparison.tolist() == expected
    for pair in comparisons.itertuples():
        first, second = pair.Comparison.split(" vs ")
        subset = rows.loc[rows.Cluster.isin([first, second])]
        design = subset[["Time", "Status"]].assign(first=subset.Cluster.eq(first).astype(int))
        model = CoxPHFitter().fit(design, "Time", "Status")
        assert pair.HR == pytest.approx(model.hazard_ratios_["first"])


def _km_app():
    import pandas as pd
    import streamlit as st

    from survsig_remastered.ssgsea_km import render_km

    rows = pd.DataFrame({
        "Time": [2, 4, 5, 6, 8, 3, 5, 6, 7, 9],
        "Status": [1, 1, 1, 0, 0, 1, 0, 1, 1, 0],
        "Cluster": ["Low"] * 5 + ["High"] * 5,
    })
    exports = {}
    for scope in ("gene", "ssgsea"):
        render_km(rows, {"High": "red", "Low": "blue"}, "OS", exports, scope=scope)
    st.session_state.tables = {name: csv.table for name, csv in exports.items()}


def test_km_settings_downloads_and_contrast_caches_are_independent(monkeypatch):
    downloads = {}
    fit = Mock(wraps=ssgsea_km.prepare_cluster_survival_plot)
    monkeypatch.setattr(ssgsea_km, "prepare_cluster_survival_plot", fit)
    monkeypatch.setattr(ssgsea_km, "render_plot_downloads",
                        lambda files, *, key, render_on_download: downloads.update({key: (files, render_on_download)}))
    app = AppTest.from_function(_km_app, default_timeout=20).run()
    assert not app.exception
    tables = app.session_state.tables
    assert set(tables) == {"gene_pairwise.csv", "gene_survival_summary.csv",
                           "ssgsea_pairwise.csv", "ssgsea_survival_summary.csv"}
    assert tables["gene_pairwise.csv"].Comparison.tolist() == ["High vs Low"]
    assert tables["ssgsea_pairwise.csv"].Comparison.tolist() == ["Low vs High"]
    assert fit.call_count == 2
    app.number_input(key="gene_km_curve_width").set_value(3.2)
    app.toggle(key="gene_km_ticks").set_value(False)
    app.selectbox(key="gene_km_hr_position").select("Bottom left").run()
    assert not app.exception
    assert app.number_input(key="ssgsea_km_curve_width").value == 1.8
    assert app.toggle(key="ssgsea_km_ticks").value
    files, callbacks = downloads["gene-survival"]
    assert files == {"Download PNG": "gene_survival.png", "Download PDF": "gene_survival.pdf"}
    plot = callbacks["Download PDF"].args[0]
    assert not plot.show_axis_ticks and plot.curve_width == 3.2 and plot.hr_position == "Bottom left"
    assert callbacks["Download PNG"]() == ssgsea_km.cluster_survival_png(plot)
    assert callbacks["Download PDF"]().startswith(b"%PDF")
    app.button(key="gene_km_reset").click().run()
    assert app.number_input(key="gene_km_curve_width").value == 1.8
    assert app.toggle(key="gene_km_ticks").value
    assert fit.call_count == 2


def _cox_app():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.cohort import CohortData
    from survsig_remastered.ssgsea_cox import render_cox

    rng = np.random.default_rng(647)
    rows = pd.DataFrame({
        "Time": rng.integers(1, 21, 90), "Status": rng.binomial(1, 0.7, 90),
        "Cluster": np.tile(["Low", "High", "Intermediate"], 30),
    }, index=[f"s{i}" for i in range(90)])
    annotations = pd.DataFrame({"UICC": rng.choice(["Ia", "Ib"], 90)}, index=rows.index)
    annotations.loc[["s1", "s5", "s6"], "UICC"] = None
    data = CohortData("George-SCLC", pd.DataFrame(columns=rows.index), annotations,
                      rows[["Time", "Status"]], "OS", ())
    exports = {}
    cases = render_cox(data, rows[rows.Cluster.ne("Intermediate")], "rev", exports, scope="gene")
    st.session_state.cases = cases
    render_cox(data, rows, "rev", exports)
    st.session_state.tables = {name: csv.table for name, csv in exports.items()}


def test_gene_cox_complete_cases_style_expiration_and_independent_applied_models(monkeypatch):
    fit = Mock(wraps=ssgsea_cox.fit_cox)
    downloads = {}
    monkeypatch.setattr(ssgsea_cox, "fit_cox", fit)
    monkeypatch.setattr(ssgsea_cox, "render_plot_downloads",
                        lambda files, *, key, render_on_download: downloads.update({key: (files, render_on_download)}))
    app = AppTest.from_function(_cox_app, default_timeout=20).run()
    assert not app.exception
    assert not app.session_state.tables and app.session_state.cases is None and not fit.called
    assert "Expression group" in app.multiselect[0].options
    assert "ssGSEA group" in app.multiselect[1].options
    assert all("Intermediate" not in o for o in app.selectbox[1].options)
    app.button(key="gene_cox:George-SCLC:OS:rev:fit").click().run()
    assert not app.exception
    expected = [f"s{i}" for i in range(90) if i % 3 != 2 and i not in (1, 6)]
    assert app.session_state.cases.tolist() == expected
    result = app.session_state.tables["gene_cox.csv"]
    assert result.Samples.tolist() == [58, 58] and result.Excluded.tolist() == [2, 2]
    assert result.Variable.tolist() == ["UICC_stage", "Expression group"]
    app.button(key="ssgsea_cox:George-SCLC:OS:rev:fit").click().run()
    app.number_input(key="gene_marker_size:forest").set_value(12.).run()
    assert not app.exception
    assert app.number_input(key="ssgsea_marker_size:forest").value == 0.
    assert set(app.session_state.tables) == {"gene_cox.csv", "ssgsea_cox.csv"}
    assert "ssGSEA group" in app.session_state.tables["ssgsea_cox.csv"].Variable.tolist()
    files, callbacks = downloads["gene_cox"]
    assert files["Download PNG"] == "gene_forest.png" and files["Download PDF"] == "gene_forest.pdf"
    assert callbacks["Download PDF"].args[-1].marker_size == 12.
    assert callbacks["Download PNG"]() == ssgsea_cox.forest_bytes(result, "png", ssgsea_cox.ForestStyle(marker_size=12.))
    app.selectbox[1].select("Low").run()
    assert set(app.session_state.tables) == {"ssgsea_cox.csv"} and app.session_state.cases is None
    assert fit.call_count == 2
    monkeypatch.setattr(ssgsea_cox, "ML_CACHE_TTL_SECONDS", 0)
    app.run()
    assert not app.session_state.tables and fit.call_count == 2


def test_gene_cox_reports_missing_reference_with_expression_label():
    frame = pd.DataFrame({
        "Time": [1, 2, 3, 4], "Status": [1, 1, 1, 0],
        "Cluster": ["High", "High", "Low", "Low"], "Age": [np.nan, np.nan, 40, 50],
    })
    with pytest.raises(ValueError, match="reference 'High' for Expression group is absent"):
        fit_cox(frame, ("Cluster", "Age"), {"Cluster": "High"}, group_label="Expression group")
