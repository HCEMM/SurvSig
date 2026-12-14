"""Reproduce the legacy binary Cox fit and verify adaptive percentile grids."""

import numpy as np
import pandas as pd
import pytest
from lifelines import CoxPHFitter
from lifelines.fitters.coxph_fitter import SemiParametricPHFitter
from lifelines.statistics import logrank_test
from statsmodels.stats.multitest import multipletests
from streamlit.testing.v1 import AppTest

from survsig_remastered import ssgsea_groups as groups
from survsig_remastered.scan_cox import CutoffCox


def _controls():
    import pandas as pd
    import streamlit as st
    from survsig_remastered.ssgsea_survival import separation_controls

    for unit in ("NES", "Expression"):
        size = st.session_state.get(unit, 1000)
        separation_controls(st, st, scope=unit, values=lambda: pd.Series(range(size)), unit=unit)


def test_adaptive_defaults_preserve_manual_choice_until_crossing_size_limit():
    app = AppTest.from_function(_controls).run(timeout=20)
    assert not app.exception
    assert app.selectbox(key="gene_surv_step").value == 1
    assert app.selectbox(key="ssgsea_surv_step").value == 1
    assert "81 candidate percentiles" in app.caption[0].value
    app.session_state.NES = 1001
    app.run()
    assert app.selectbox(key="ssgsea_surv_step").value == 5
    assert "17 candidate percentiles" in app.caption[0].value
    assert app.selectbox(key="gene_surv_step").value == 1
    app.selectbox(key="ssgsea_surv_step").select(1).run()
    app.session_state.NES = 5000
    app.session_state.Expression = 5000
    app.run()
    assert app.selectbox(key="ssgsea_surv_step").value == 1
    assert app.selectbox(key="gene_surv_step").value == 5
    app.session_state.Expression = 999
    app.run()
    assert app.selectbox(key="gene_surv_step").value == 1
    assert not app.warning and not app.exception


def _partition_app():
    import pandas as pd
    import streamlit as st
    from survsig_remastered import ssgsea_groups as groups

    x = pd.Series(range(1001), name="expression")
    sf = pd.DataFrame({"Time": x, "Status": 1})
    st.session_state.scan_result = groups.group_expression(
        x, sf, "Automatic", endpoint="OS", step=st.session_state["size"]
    ).scan


def test_reuse_overlap_across_grids_and_recalculate_bh(monkeypatch):
    seen = []

    def evaluate(frame, low):
        seen.append(int(low.sum()))
        return (low.mean() ** 2, 1.0)

    monkeypatch.setattr(groups, "_partition_statistics", evaluate)
    app = AppTest.from_function(_partition_app)
    for step, calls, size in [(5, 17, 17), (1, 64, 81), (10, 0, 9), (1, 0, 81)]:
        seen.clear()
        app.session_state.size = step
        app.run(timeout=20)
        assert not app.exception
        assert len(seen) == calls
        scan = app.session_state.scan_result
        assert len(scan) == size
        np.testing.assert_array_equal(scan.P_Value_FDR, multipletests(scan.P_Value, method="fdr_bh")[1])


@pytest.mark.parametrize("unit", ["Expression", "NES"])
@pytest.mark.parametrize("duration_count", [7, 1200])
def test_large_scan_keeps_original_cox_estimators_and_raw_p_values(unit, duration_count):
    rng = np.random.default_rng(duration_count)
    x = pd.Series(rng.normal(size=1050), name="X")
    sf = pd.DataFrame({"Time": rng.integers(0, duration_count, 1050), "Status": rng.integers(2, size=1050)})
    sf.loc[0, "Time"] = np.nan
    if unit == "NES":
        result = groups.group_scores(x, sf, "Automatic", interval=(33, 35))
        ordered = result.profile.sort_values("NES")
        penalty, options = 0.0001, None
    else:
        result = groups.group_expression(x, sf, "Automatic", endpoint="OS", interval=(33, 35))
        ordered = result.profile.iloc[1:]
        penalty, options = 0., {"step_size": 0.1}
    # Direct callers retain the published 1-point default, even above 1000.
    assert result.scan.Threshold_Percentage.tolist() == [33, 34, 35]
    for row in result.scan.itertuples():
        low = ordered[unit].lt(row.Threshold_Value)
        a, b = ordered.loc[low], ordered.loc[~low]
        assert row.P_Value == logrank_test(a.Time, b.Time, a.Status, b.Status).p_value
        df = ordered[["Time", "Status"]].assign(High_Group=(~low).astype(int))
        fit = CoxPHFitter(penalizer=penalty).fit(df, "Time", "Status", fit_options=options)
        assert row.HR == fit.hazard_ratios_.iat[0]


@pytest.mark.parametrize("times", [1, 3, 73, 1019])
def test_efron_single_variable_sums_match_lifelines_with_ties_and_censoring(times):
    rng = np.random.default_rng(times)
    n = 1200
    x = pd.DataFrame({"High_Group": rng.integers(2, size=n)})
    x = (x - x.mean()) / x.std()
    durations = pd.Series(np.sort(rng.integers(times, size=n))).astype(float)
    events = pd.Series(rng.integers(0, 2, n), dtype=bool)
    weights = pd.Series(np.ones(n))
    for beta in (-1.5, 0.0, 1.2):
        args = x, durations, events, weights, None, np.array([beta])
        expected = SemiParametricPHFitter()._get_efron_values_single(*args)
        actual = CutoffCox()._get_efron_values_single(*args)
        for value, reference in zip(actual, expected, strict=True):
            np.testing.assert_array_equal(value, reference)


def test_large_scan_keeps_median_fallback_and_unknown_versions_use_public_api(monkeypatch):
    x = pd.Series(range(1001))
    sf = pd.DataFrame({"Time": x, "Status": 0})
    result = groups.group_expression(x, sf, "Automatic", endpoint="OS", step=5)
    assert result.scan is None and "50th percentile" in result.fallback
    assert result.thresholds == (500.,)
    assert result.profile.Cluster.eq("Low").sum() == 501
    monkeypatch.setattr(groups, "_LIFELINES_VERSION", "other")
    monkeypatch.setattr(CutoffCox, "fit", lambda *a, **k: pytest.fail("unverified fitter"))
    sf["Status"] = (x % 3 == 0).astype(int)
    sf["Time"] = x.sample(frac=1, random_state=27).to_numpy()
    result = groups.group_expression(x, sf, "Automatic", endpoint="OS", interval=(50, 50))
    assert result.scan.Threshold_Percentage.tolist() == [50]
