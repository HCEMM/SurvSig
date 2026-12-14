from io import BytesIO

import numpy as np
import pandas as pd
import pytest
from lifelines import KaplanMeierFitter
from PIL import Image
from scipy.stats import norm
from streamlit.testing.v1 import AppTest

from survsig_remastered import cluster_survival, ssgsea_km
from survsig_remastered.cluster_survival_summary import survival_tables
from survsig_remastered.numerical_cache import _content_key
from survsig_remastered.ssgsea_groups import group_scores


def _tied_rows(n):
    rows = pd.DataFrame({
        "Time": [1, 2, 2, 3, 5, 6, 6, 1, 1, 2, 4, 4, 6, 7] * 3,
        "Status": [1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 0, 1, 1, 0] * 3,
        "Cluster": (["High"] * 7 + ["Low"] * 7) * 2 + ["Intermediate"] * 14,
    }, index=[f"s{i}" for i in range(42)])
    return rows.iloc[:n]


@pytest.mark.parametrize(("n", "expected_beta", "expected_se", "expected_p"), [
    # survival::coxph with exact partial likelihood at 24 and Efron at 25.
    (24, 0.480339336927511, 0.543165302760331, 0.376516146124652),
    (25, 0.303791776065923, 0.477383675859425, 0.524536482339006),
])
def test_km_two_group_wald_matches_r_at_the_switch(n, expected_beta, expected_se, expected_p):
    rows = _tied_rows(n)
    beta, se = cluster_survival._cox_wald(rows.rename(columns=str.lower))
    np.testing.assert_allclose([beta, se, 2 * norm.sf(abs(beta) / se)],
                               [expected_beta, expected_se, expected_p], atol=1e-8)
    plot, summary, pairwise = ssgsea_km._km_analysis(_content_key(rows), "OS", rows)
    assert plot.groups == ("Low", "High")
    assert "HR (Low vs High)" in plot.annotation
    assert f"Cox Wald p = {expected_p:.2f}" in plot.annotation
    assert "Log-rank" not in plot.annotation
    assert summary.Events.sum() == rows.Status.sum()
    assert pairwise.Comparison.tolist() == ["Low vs High"]
    assert pairwise.HR.iloc[0] > 1


@pytest.mark.parametrize("exclude", [True, False])
def test_one_km_fit_per_included_group_drives_curve_risk_medians_and_exports(monkeypatch, exclude):
    rows = _tied_rows(42)
    scores = rows.Cluster.map({"Low": 0.0, "Intermediate": 1.0, "High": 2.0})
    result = group_scores(scores, rows, "Two percentiles", limits=(40, 60), exclude=exclude)
    rows = result.rows
    expected_summary, expected_pairwise = survival_tables(rows.loc[scores.loc[rows.index].sort_values().index])
    original_fit = KaplanMeierFitter.fit
    fits = []

    def count_fits(self, *args, **kwargs):
        fits.append(len(args[0]))
        return original_fit(self, *args, **kwargs)

    monkeypatch.setattr(KaplanMeierFitter, "fit", count_fits)
    plot, summary, pairwise = ssgsea_km._km_analysis(_content_key(rows), "DFI", rows)
    assert plot.groups == (("Low", "High") if exclude else ("Low", "Intermediate", "High"))
    assert ("Log-rank p" in plot.annotation) == (not exclude)
    assert plot.endpoint == "DFI"
    assert plot.time_unit == "Months"
    pd.testing.assert_frame_equal(
        summary.drop(columns="Events").set_index("Cluster_ID").sort_index(),
        expected_summary.set_index("Cluster_ID").sort_index(),
    )
    pd.testing.assert_frame_equal(pairwise, expected_pairwise)
    for label, curve in zip(plot.groups, plot.curves, strict=True):
        subset = rows[rows.Cluster == label]
        times, survival, censor, censor_y, risk = curve
        expected = subset.loc[subset.Status == 0, "Time"].unique()
        np.testing.assert_array_equal(censor, np.sort(expected))
        np.testing.assert_array_equal(censor_y, survival[np.searchsorted(times, censor)])
        np.testing.assert_array_equal(risk, [(subset.Time >= t).sum() for t in plot.ticks])
    assert fits == [14] * len(plot.groups)
    png = ssgsea_km._preview(plot)
    with Image.open(BytesIO(png)) as image:
        assert image.size == (1800, 1800)
    pdf = ssgsea_km.cluster_survival_pdf(plot)
    assert pdf.startswith(b"%PDF") and b"/Subtype /Image" not in pdf
    assert fits == [14] * len(plot.groups)


def test_km_all_censored_keeps_risk_and_reports_unestimable_hr():
    rows = _tied_rows(24).assign(Status=0)
    plot, summary, pairwise = ssgsea_km._km_analysis(_content_key(rows), "OS", rows)
    assert "Cox Wald p = NA" in plot.annotation
    assert np.isinf(summary.Median_Survival_Time).all()
    assert summary.Events.sum() == 0
    assert pairwise.HR.isna().all()
    assert all((probability == 1).all() for _, probability, *_ in plot.curves)


def test_km_inverted_plot_hr_names_the_numerator_and_keeps_pairwise_direction():
    rows = _tied_rows(25)
    rows["Cluster"] = rows.Cluster.map({"High": "Low", "Low": "High"})
    plot, _, pairwise = ssgsea_km._km_analysis(_content_key(rows), "DSS", rows)
    assert plot.annotation == "HR (High vs Low) = 1.4 (0.53-3.45)\nCox Wald p = 0.52"
    assert pairwise.Comparison.tolist() == ["Low vs High"]
    assert pairwise.HR.iloc[0] < 1


@pytest.mark.parametrize("n", [24, 42])
def test_km_risk_axis_and_annotations_fit_even_for_censored_curves(n):
    rows = _tied_rows(n).assign(Status=0)
    plot, _, _ = ssgsea_km._km_analysis(_content_key(rows), "PFI", rows)
    figure = cluster_survival._figure(
        12, plot.groups, dict(zip(plot.groups, plot.colors, strict=True)), plot.ticks,
        plot.curves, plot.annotation, plot.time_unit, plot.endpoint,
    )
    figure.canvas.draw()
    main, risk = figure.axes
    assert risk.yaxis.label.get_window_extent().x0 > 0
    assert main.texts[0].get_window_extent().y0 > main.transData.transform((0, 1))[1]
    assert main.get_ylabel() == "PFI probability"
    assert risk.get_xlabel() == "Time in Months"


def _km_app():
    from unittest.mock import patch

    import pandas as pd
    import streamlit as st

    from survsig_remastered import ssgsea_km

    rows = pd.DataFrame({
        "Time": [1, 2, 2, 4, 5, 2, 2, 4, 7, 9],
        "Status": [1, 0, 1, 1, 0, 0, 1, 1, 0, 1],
        "Cluster": ["Low"] * 5 + ["High"] * 5,
    })
    colors = {"Low": "green" if st.toggle("Recolor") else "blue", "High": "red"}
    if st.toggle("Change endpoint data"):
        rows.loc[0, "Status"] = 0
    if st.toggle("No Low events"):
        rows.loc[rows.Cluster.eq("Low"), "Status"] = 0
    if st.toggle("Include Intermediate", key="three_groups"):
        rows.loc[3:5, "Cluster"] = "Intermediate"
        colors["Intermediate"] = "green"
    exports = {}
    with (
        patch.object(ssgsea_km, "prepare_cluster_survival_plot",
                     wraps=ssgsea_km.prepare_cluster_survival_plot) as fit,
        patch.object(ssgsea_km, "cluster_survival_png", wraps=ssgsea_km.cluster_survival_png) as png,
        patch.object(ssgsea_km, "cluster_survival_pdf", side_effect=AssertionError("Eager PDF")),
    ):
        ssgsea_km.render_km(rows, colors, st.session_state.get("endpoint", "OS"), exports)
        st.session_state.calls = fit.call_count, png.call_count
        st.session_state.events = exports["ssgsea_survival_summary.csv"].table.Events.sum()
        assert not exports["ssgsea_pairwise.csv"].index


def test_km_render_reuses_fits_and_exports_current_data():
    app = AppTest.from_function(_km_app).run(timeout=30)
    assert not app.exception
    assert app.session_state.calls == (1, 1)
    assert app.session_state.events == 6
    app.run()
    assert not app.exception
    assert app.session_state.calls == (0, 0)
    app.toggle[0].set_value(True).run()
    assert not app.exception
    assert app.session_state.calls == (0, 1)
    app.toggle[1].set_value(True).run()
    assert not app.exception
    assert app.session_state.calls == (1, 1)
    assert app.session_state.events == 5
    app.toggle[2].set_value(True).run()
    assert not app.exception
    assert app.session_state.events == 3
    assert "No events occurred in Low" in app.warning[0].value


def test_km_style_is_independent_of_fits_and_reset_restores_the_preview(monkeypatch):
    from unittest.mock import Mock

    # Keep counters active across fragment-only reruns as well as full script runs.
    fit = Mock(wraps=ssgsea_km.prepare_cluster_survival_plot)
    render = Mock(wraps=ssgsea_km.cluster_survival_png)
    monkeypatch.setattr(ssgsea_km, "prepare_cluster_survival_plot", fit)
    monkeypatch.setattr(ssgsea_km, "cluster_survival_png", render)
    app = AppTest.from_function(_km_app)
    app.session_state.endpoint = "DSS"
    app.run(timeout=30)
    assert not app.exception
    initial = app.get("image")[0].proto.imgs[0].url
    assert app.number_input(key="ssgsea_km_curve_width").value == 1.8
    assert app.number_input(key="ssgsea_km_censor_size").value == 8.0
    app.number_input(key="ssgsea_km_curve_width").set_value(3.0)
    app.number_input(key="ssgsea_km_censor_size").set_value(0.0).run()
    assert not app.exception
    assert app.get("image")[0].proto.imgs[0].url != initial
    assert (fit.call_count, render.call_count) == (1, 2)
    assert app.session_state.events == 6
    app.button(key="ssgsea_km_reset").click().run()
    assert not app.exception
    assert app.number_input(key="ssgsea_km_curve_width").value == 1.8
    assert app.number_input(key="ssgsea_km_censor_size").value == 8.0
    assert app.get("image")[0].proto.imgs[0].url == initial
    assert (fit.call_count, render.call_count) == (1, 2)


def test_km_ticks_and_statistics_update_downloads_without_refitting(monkeypatch):
    from unittest.mock import Mock

    downloads = {}

    def capture(files, *, key, render_on_download):
        downloads.update(render_on_download)

    fit = Mock(wraps=ssgsea_km.prepare_cluster_survival_plot)
    monkeypatch.setattr(ssgsea_km, "prepare_cluster_survival_plot", fit)
    monkeypatch.setattr(ssgsea_km, "render_plot_downloads", capture)
    app = AppTest.from_function(_km_app)
    app.session_state.endpoint = "PFI"
    app.run(timeout=30)
    assert not app.exception
    original = downloads["Download PNG"]()

    def check_defaults():
        assert app.toggle(key="ssgsea_km_ticks").value and app.toggle(key="ssgsea_km_censors").value
        for key in ("ssgsea_km_p_position", "ssgsea_km_hr_position"):
            assert app.selectbox(key=key).value == "Top right"
            assert set(app.selectbox(key=key).options) == {"Top right", "Top left", "Bottom right", "Bottom left"}

    check_defaults()
    app.number_input(key="ssgsea_km_censor_size").set_value(11.).run()
    app.toggle(key="ssgsea_km_ticks").set_value(False)
    app.toggle(key="ssgsea_km_censors").set_value(False)
    app.selectbox(key="ssgsea_km_p_position").select("Top left")
    app.selectbox(key="ssgsea_km_hr_position").select("Bottom right").run()
    assert not app.exception
    styled = downloads["Download PDF"].args[0]
    assert not styled.show_axis_ticks and styled.censor_size == 0
    assert (styled.p_position, styled.hr_position) == ("Top left", "Bottom right")
    assert downloads["Download PNG"]() == cluster_survival.cluster_survival_png(styled) != original
    app.toggle(key="ssgsea_km_censors").set_value(True).run()
    assert downloads["Download PDF"].args[0].censor_size == 11.
    app.button(key="ssgsea_km_reset").click().run()
    check_defaults()
    assert downloads["Download PNG"]() == original and fit.call_count == 1

    app.toggle(key="three_groups").set_value(True).run()
    assert not app.exception
    assert [s.label for s in app.selectbox] == ["p-value position"]
    app.selectbox(key="ssgsea_km_p_position").select("Bottom left").run()
    plot = downloads["Download PDF"].args[0]
    assert plot.p_position == "Bottom left" and plot.annotation.startswith("Log-rank p")
    assert fit.call_count == 2


def test_km_menus_keep_separate_state_and_can_restore_marks_after_zero_size():
    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.cluster_survival import ClusterSurvivalPlot
from survsig_remastered.survival_settings import survival_plot_settings

for scope in ("cluster", "ssgsea"):
    plot = ClusterSurvivalPlot(("Low", "High"), ("blue", "red"), (), (), "", "Months")
    st.session_state[scope] = survival_plot_settings(plot, scope=scope)
""").run()
    app.selectbox(key="cluster_km_p_position").select("Top left")
    app.toggle(key="cluster_km_ticks").set_value(False)
    app.number_input(key="cluster_km_censor_size").set_value(12.5)
    app.number_input(key="ssgsea_km_censor_size").set_value(0.).run()
    assert not app.exception
    assert not app.toggle(key="ssgsea_km_censors").value
    assert app.session_state.ssgsea.censor_size == 0.
    assert app.session_state.ssgsea.show_axis_ticks and app.session_state.ssgsea.p_position == "Top right"
    app.toggle(key="ssgsea_km_censors").set_value(True).run()
    assert not app.exception and app.session_state.ssgsea.censor_size == 8.
    app.button(key="ssgsea_km_reset").click().run()
    assert not app.exception
    assert app.toggle(key="cluster_km_censors").value
    assert app.session_state.cluster.censor_size == 12.5
    assert not app.session_state.cluster.show_axis_ticks and app.session_state.cluster.p_position == "Top left"


@pytest.mark.parametrize("size", [0., 12.])
def test_km_curve_and_censor_settings_reach_both_download_formats(monkeypatch, size):
    from dataclasses import replace

    from matplotlib.lines import Line2D

    rows = _tied_rows(24)
    plot, _, _ = ssgsea_km._km_analysis(_content_key(rows), "OS", rows)
    styled = replace(plot, curve_width=3., censor_size=size)
    original = cluster_survival._figure
    figures = []

    def record(*args):
        figure = original(*args)
        figures.append(figure)
        return figure

    monkeypatch.setattr(cluster_survival, "_figure", record)
    assert ssgsea_km._preview(styled).startswith(b"\x89PNG")
    assert ssgsea_km.cluster_survival_pdf(styled).startswith(b"%PDF")
    assert len(figures) == 2
    for figure in figures:
        main, risk = figure.axes
        assert [line.get_linewidth() for line in main.lines if line.get_drawstyle() == "steps-post"] == [3., 3.]
        assert [line.get_markersize() for line in main.lines if line.get_marker() == "+"] == ([size] * 2 if size else [])
        assert any(line.get_marker() == "+" for line in figure.artists[0].findobj(Line2D)) == bool(size)
        assert [t.get_text() for t in risk.texts] == [str(count) for curve in plot.curves for count in curve[-1]]
