"""Gene thresholds use the selected expression distribution, fits use valid endpoints."""

import numpy as np
import pandas as pd
import pytest
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from statsmodels.stats.multitest import multipletests
from streamlit.testing.v1 import AppTest

from survsig_remastered import ssgsea_groups as groups


def _data(values):
    ids = pd.Index([f"sample-{i}" for i in range(len(values))], name="sample")
    rng = np.random.default_rng(42)
    return pd.Series(values, index=ids, name="TP53"), pd.DataFrame({
        "Time": rng.integers(1, 21, len(ids)), "Status": rng.integers(0, 2, len(ids)),
    }, index=ids)


def test_gene_threshold_uses_the_ninth_sample_without_an_endpoint():
    gene, survival = _data(range(1, 10))
    survival = survival.iloc[:-1].iloc[::-1]
    survival.iloc[0] = [0, 0]
    result = groups.group_expression(gene, survival, "Median", endpoint="OS")
    assert result.thresholds == (5.0,)
    pd.testing.assert_series_equal(result.profile.Expression, gene.astype(float).rename("Expression"))
    assert result.rows.index.equals(gene.index[:-1])
    assert result.rows.Cluster.tolist() == ["Low"] * 5 + ["High"] * 3
    assert result.rows.iloc[-1].Status == 0
    assert groups.group_scores(gene, survival, "Median").thresholds == (4.5,)


@pytest.mark.parametrize(("method", "expected"), [
    ("Median", ["Low", "Low", "Low", "High"]),
    ("Single percentile", ["Low", "High", "High", "High"]),
    ("Expression cutoff", ["Low", "High", "High", "High"]),
    ("Two percentiles", ["Low", "Intermediate", "Intermediate", "High"]),
])
def test_gene_threshold_boundaries(method, expected):
    gene, survival = _data([1, 2, 2, 4, np.nan, np.inf, -np.inf])
    result = groups.group_expression(gene, survival, method, endpoint="OS", limits=(40, 60))
    assert result.profile.Cluster.tolist() == expected
    assert result.rows.index.equals(gene.index[:4])


def test_invalid_endpoints_and_intermediate_are_excluded_only_from_analysis():
    gene, survival = _data(range(1, 12))
    survival = survival.astype(float)
    survival.iloc[1, 0] = -1
    survival.iloc[3, 0] = np.inf
    survival.iloc[4, 1] = 2
    survival.iloc[9, 0] = np.nan
    result = groups.group_expression(gene, survival, "Two percentiles", endpoint="OS",
                                     limits=(30, 70), exclude=True)
    assert result.thresholds == (4., 8.)
    assert result.rows.index.equals(gene.index[[0, 2, 8, 10]])
    assert result.profile.Cluster.tolist() == ["Low"] * 3 + ["Intermediate"] * 5 + ["High"] * 3


def test_gene_scan_keeps_all_quantiles_for_bh_but_fits_only_distinct_endpoint_partitions(monkeypatch):
    gene, survival = _data(range(1, 31))
    survival = survival.drop(gene.index[[5, 6, 8, 12, 16, 23]])
    survival["Time"] = [7, 3, 14, 9, 13, 6, 2, 8, 7, 5, 12, 10] * 2
    survival["Status"] = [1, 0, 1] * 8
    original = groups._partition_statistics
    calls = []

    def count(profile, low):
        calls.append(tuple(low))
        return original(profile, low)

    monkeypatch.setattr(groups, "_partition_statistics", count)
    scan = groups.group_expression(gene, survival, "Automatic", endpoint="OS").scan
    assert len(scan) == 81
    assert len(calls) == len(set(calls)) == scan.N_Low.nunique() < len(scan)
    assert (scan.N_Low + scan.N_High).eq(len(survival)).all()
    np.testing.assert_allclose(scan.Threshold_Value, gene.quantile(np.arange(10, 91) / 100))
    for row in scan.drop_duplicates("N_Low").itertuples():
        low = gene.loc[survival.index] < row.Threshold_Value
        left, right = survival[low], survival[~low]
        assert row.N_Low == len(left)
        p = logrank_test(left.Time, right.Time, left.Status, right.Status).p_value
        fitted = CoxPHFitter().fit(survival.assign(High_Group=(~low).astype(int)), "Time", "Status",
                                   fit_options={"step_size": 0.1})
        assert row.P_Value == pytest.approx(p)
        assert row.HR == pytest.approx(fitted.hazard_ratios_["High_Group"], rel=1e-12)
        assert row.HR_reciprocal == pytest.approx(1 / row.HR)
    np.testing.assert_allclose(scan.P_Value_FDR, multipletests(scan.P_Value, method="fdr_bh")[1])


def test_gene_fallback_requires_endpoint_samples_in_both_groups_and_includes_ties_in_low():
    gene, survival = _data(range(1, 10))
    result = groups.group_expression(gene, survival.iloc[:5], "Automatic", endpoint="OS", interval=(90, 90))
    assert result.scan is None
    assert result.thresholds == (3.,)
    assert "25th" in result.fallback
    assert result.rows.Cluster.tolist() == ["Low"] * 3 + ["High"] * 2
    with pytest.raises(ValueError, match="two groups"):
        groups.group_expression(gene, survival.iloc[:2], "Automatic", endpoint="OS", interval=(90, 90))


def test_cohort_without_any_endpoint_defaults_to_compare_even_with_untyped_empty_frame():
    from survsig_remastered.cohort import CohortData
    from survsig_remastered.gene_survival import survival_available

    gene, _ = _data(range(10))
    data = CohortData("TCGA", gene.to_frame().T, pd.DataFrame(index=gene.index),
                      pd.DataFrame(columns=["Time", "Status"]), "OS", ())
    assert not survival_available(data)


def _scan_app():
    import pandas as pd
    import streamlit as st
    from streamlit.runtime.scriptrunner import get_script_run_ctx

    from survsig_remastered.ssgsea_groups import group_expression, group_scores

    # AppTest normally gives every instance the same literal "test session id".
    get_script_run_ctx().session_id = st.session_state.get("session_id", "gene-scan-a")
    gene = pd.Series(range(1, 21), name="TP53")
    gene.iloc[-1] = st.session_state.get("last", 20)
    survival = pd.DataFrame({"Time": range(19), "Status": [1, 0, 0] * 6 + [1]})
    if st.session_state.get("scores"):
        result = group_scores(gene, survival, "Automatic", interval=(50, 50))
    else:
        result = group_expression(gene, survival, "Automatic", interval=(50, 50),
                                  endpoint=st.session_state.get("endpoint", "OS"))
    st.session_state.cutoff = result.thresholds[0]


def test_scan_cache_tracks_expression_without_endpoint_and_keeps_model_and_session_separate(monkeypatch):
    seen = []

    def count(profile, low):
        seen.append((profile.columns[0], int(low.sum())))
        return (0.25, 1.0)

    monkeypatch.setattr(groups, "_partition_statistics", count)
    app = AppTest.from_function(_scan_app).run()
    app.run()
    assert app.session_state.cutoff == 10.5
    assert seen == [("Expression", 10)]
    app.session_state.last = 0
    app.run()
    assert app.session_state.cutoff == 9.5
    assert seen[-1] == ("Expression", 9)
    app.session_state.endpoint = "DSS"
    app.run()
    assert len(seen) == 3
    app.session_state.scores = True
    app.run()
    assert seen[-1] == ("NES", 9)
    other = AppTest.from_function(_scan_app)
    other.session_state.session_id = "gene-scan-b"
    other.run()
    assert not app.exception and not other.exception
    assert len(seen) == 5


def _app():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.cohort import CohortData
    from survsig_remastered.gene_expression import expression_revision
    from survsig_remastered.gene_survival import render_gene_survival

    state = st.session_state
    n = state.get("n", 42)
    ids = pd.Index([f"sample-{i}" for i in range(n)])
    values = np.arange(1, n + 1, dtype=float)
    if state.get("bends"):
        values = np.r_[np.arange(-80, 0, 10), np.linspace(0, 1, n - 16), np.arange(11, 91, 10)]
    if state.get("partial", False):
        values[0] = np.nan
    if state.get("small"):
        values = values / 1e5
    if state.get("constant"):
        values[:] = 1
    expr = pd.DataFrame([values, values[::-1]], index=["TP53", "Y"], columns=ids)
    rng = np.random.default_rng(42)
    survival = pd.DataFrame({
        "Time": rng.random(n) * 90, "Status": np.resize([1, 0, 1, 1, 0], n),
    }, index=ids).drop(ids[state.get("drop", [-1])])
    annotations = pd.DataFrame({"Sex": np.resize(["M", "F"], n)}, index=ids)
    if state.get("covariate"):
        annotations.loc[ids[2], "Sex"] = None
    data = CohortData(state.get("cohort", "George-SCLC"), expr, annotations, survival,
                      state.get("endpoint", "OS"), ("Sex",), state.get("token", "source"))
    gene = state.get("gene", "TP53")
    tables = {}
    render_gene_survival(data, gene, expression_revision(data, gene), tables, active=state.get("opened", True))
    state.tables = {k: v.table for k, v in tables.items()}


def _run(app):
    app.run(timeout=45)
    assert not app.exception
    assert not app.error, [item.value for item in app.error]
    return app.session_state.tables


def _apply(app, method):
    app.selectbox(key="gene_surv_method").select(method)
    _run(app)
    app.button(key="gene_surv_apply").click()
    return _run(app)


def test_applied_manual_groups_follow_endpoint_masks_without_moving_the_cutoff():
    app = AppTest.from_function(_app)
    app.session_state.n = 9
    assert not _run(app)
    tables = _apply(app, "Median")
    membership = tables["gene_groups.csv"]
    assert membership["Cutoff 1"].eq(5).all()
    assert membership.Grouped.sum() == 9
    assert membership.Included.sum() == tables["gene_survival_summary.csv"].Cluster_Size.sum() == 8
    assert any("Expression groups include 9 samples. The OS plot includes 8." in item.value for item in app.info)
    assert tables["gene_pairwise.csv"].Comparison.tolist() == ["High vs Low"]
    app.session_state.endpoint = "DSS"
    app.session_state["drop"] = [0]
    changed = _run(app)["gene_groups.csv"]
    pd.testing.assert_series_equal(changed.Cluster, membership.Cluster)
    assert changed.Endpoint.eq("DSS").all()
    assert changed.Included.iloc[-1] and not changed.Included.iloc[0]
    app.session_state.gene = "Y"
    assert not _run(app)


def test_unresolved_elbow_keeps_last_applied_gene_results():
    app = AppTest.from_function(_app)
    _run(app)
    previous = _apply(app, "Median")["gene_groups.csv"]
    app.selectbox(key="gene_surv_method").select("Elbow (Distribution)")
    tables = _run(app)
    assert app.button(key="gene_surv_apply").disabled
    assert any("No clear elbow" in warning.value for warning in app.warning)
    pd.testing.assert_frame_equal(tables["gene_groups.csv"], previous)


def test_gene_elbow_draft_mask_and_one_tail_contrasts():
    app = AppTest.from_function(_app)
    app.session_state.bends = True
    _run(app)
    app.selectbox(key="gene_surv_method").select("Elbow (Distribution)")
    assert not _run(app)
    assert app.selectbox(key="gene_surv_elbow_mode").value == "Both elbows"
    assert any("Low 8" in x.value and "High 8" in x.value for x in app.caption)
    app.toggle(key="gene_surv_exclude").set_value(True)
    app.button(key="gene_surv_apply").click()
    tables = _run(app)
    assert "gene_threshold_scan.csv" not in tables
    membership = tables["gene_groups.csv"]
    assert membership["Cutoff mode"].eq("Both elbows").all()
    assert membership["Cutoff 1"].eq(0.).all() and membership["Cutoff 2"].eq(11.).all()
    assert membership.Included.sum() == tables["gene_survival_summary.csv"].Cluster_Size.sum() == 15
    assert membership.Exclusion.eq("Intermediate excluded").sum() == 26
    app.selectbox(key="gene_surv_elbow_mode").select("Upper elbow")
    assert _run(app)["gene_groups.csv"].equals(membership)
    app.button(key="gene_surv_apply").click()
    tables = _run(app)
    assert tables["gene_pairwise.csv"].Comparison.tolist() == ["High vs Rest"]
    assert "Cutoff 2" not in tables["gene_groups.csv"]
    assert tables["gene_groups.csv"].Included.sum() == 41


def test_active_scan_is_explicit_and_never_reruns_on_hidden_or_expired_views(monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import gene_survival as view

    count = Mock(wraps=groups._partition_statistics)
    monkeypatch.setattr(groups, "_partition_statistics", count)
    app = AppTest.from_function(_app)
    assert not _run(app)
    app.selectbox(key="gene_surv_step").select(10)
    assert not _run(app)
    assert count.call_count == 0
    app.button(key="gene_surv_apply").click()
    tables = _run(app)
    assert len(tables["gene_threshold_scan.csv"]) == count.call_count == 9
    membership = tables["gene_groups.csv"]
    assert membership["Cutoff first percentile"].eq(10).all()
    assert membership["Cutoff last percentile"].eq(90).all()
    assert membership["Cutoff step"].eq(10).all()
    assert membership["Cutoff tests"].eq(9).all()
    app.selectbox(key="gene_surv_method").select("Median")
    assert "gene_threshold_scan.csv" in _run(app)
    assert any("last applied" in item.value for item in app.info)
    app.session_state.opened = False
    assert set(_run(app)) == set(tables)
    assert not app.button
    app.session_state.endpoint = "DSS"
    assert not _run(app)
    app.session_state.opened = True
    assert not _run(app)
    assert count.call_count == 9
    tables = _apply(app, "Median")
    assert "gene_threshold_scan.csv" not in tables
    assert "Cutoff step" not in tables["gene_groups.csv"]
    monkeypatch.setattr(view, "ML_CACHE_TTL_SECONDS", 0)
    assert not _run(app)
    assert count.call_count == 9


def test_partial_expression_and_intermediate_are_counted_once_and_filter_cox(monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import gene_survival as view

    group = Mock(wraps=view.group_expression)
    monkeypatch.setattr(view, "group_expression", group)
    app = AppTest.from_function(_app)
    app.session_state.partial = True
    app.session_state["drop"] = [0, 2, 20]
    _run(app)
    tables = _apply(app, "Two percentiles")
    assert tables["gene_groups.csv"].Included.sum() == 39
    app.toggle(key="gene_surv_exclude").set_value(True)
    _run(app)
    app.button(key="gene_surv_apply").click()
    tables = _run(app)
    assert group.call_count == 1
    membership = tables["gene_groups.csv"]
    assert membership.Grouped.sum() == 41
    assert membership.Exclusion.str.contains("invalid OS").sum() == 2
    assert membership.Exclusion.eq("Intermediate excluded").sum() == 12
    assert membership.Included.sum() == tables["gene_survival_summary.csv"].Cluster_Size.sum() == 27
    assert not membership.loc[membership.Cluster == "Intermediate", "Included"].any()
    assert "Cox included" not in membership
    assert any("12 of the 39" in item.value for item in app.info)
    next(b for b in app.button if b.label == "Fit Cox model").click()
    tables = _run(app)
    assert tables["gene_cox.csv"].Samples.iloc[0] == 27
    assert tables["gene_groups.csv"]["Cox included"].sum() == 27
    app.session_state.opened = False
    assert "gene_cox.csv" in _run(app)
    app.session_state.covariate = True
    tables = _run(app)
    assert "gene_cox.csv" not in tables
    assert "Cox included" not in tables["gene_groups.csv"]


def test_no_difference_hides_sample_bar_and_narrow_cutoff_works():
    app = AppTest.from_function(_app)
    app.session_state.small = True
    app.session_state["drop"] = []
    _run(app)
    tables = _apply(app, "Expression cutoff")
    assert tables["gene_groups.csv"]["Cutoff 1"].iloc[0] == pytest.approx(0.000215)
    assert not any("Expression groups include" in item.value for item in app.info)


def test_legacy_sample_gate_and_missing_groups():
    app = AppTest.from_function(_app)
    app.session_state.n = 10
    app.session_state["drop"] = [0, 1, 2, 3, 4]
    assert not _run(app)
    assert any("clinical records" in item.value for item in app.warning)
    app.session_state.cohort = "TCGA"
    _run(app)
    tables = _apply(app, "Median")
    assert set(tables) == {"gene_groups.csv"}
    assert any("at least two groups" in item.value for item in app.warning)
