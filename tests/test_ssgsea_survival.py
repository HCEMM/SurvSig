"""Check the real Streamlit action boundaries and downloadable result scopes."""

from streamlit.testing.v1 import AppTest


def _app():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.analysis_clustering import ClusterResults
    from survsig_remastered.analysis_tabs import legacy_views
    from survsig_remastered.cohort import CohortData
    from survsig_remastered.ssgsea import render_ssgsea
    from survsig_remastered.results_export import CsvResult

    ids = pd.Index([f"{i:03d}" for i in range(32)])
    genes = pd.Index([f"G{i}" for i in range(30)])
    rng = np.random.default_rng(42)
    expr = pd.DataFrame(rng.random((30, 32)), index=genes, columns=ids)
    surv = pd.DataFrame({"Time": rng.random(30) * 90, "Status": [1, 0, 1] * 10}, index=ids[:30])
    meta = pd.DataFrame({"Sex": ["M", "F"] * 16}, index=ids)
    if st.session_state.get("special_groups"):
        meta = pd.DataFrame({"Sex": ["A", "B", "A", "NA_Smoker"] * 8}, index=ids)
    if st.session_state.get("missing_covariate"):
        meta.loc[ids[0], "Sex"] = None
    data = CohortData("George-SCLC", expr, meta, surv, st.session_state.get("endpoint", "OS"), ("Sex",), "source")
    if st.session_state.get("no_endpoint"):
        data = CohortData("George-SCLC", expr, meta, surv.iloc[:0], "OS", ("Sex",), "source")
    labels = pd.DataFrame({"Cluster": [st.session_state.get("first", "A")] * 5 + ["B"] * 5}, index=genes[:10])
    active = ids[:st.session_state.get("size", 32)]
    results = ClusterResults(expr.loc[labels.index, active].T, None, labels, True)
    exports = {}
    if outcome := st.session_state.get("outcome"):
        exports["finder_settings.csv"] = CsvResult(pd.DataFrame([{
            "Reference": "George-SCLC", "Ranking samples": 27, "Clinical detail": outcome,
            "Restored list": st.session_state.get("restored", False),
        }]), index=False)
    if st.session_state.get("empty", False):
        results = ClusterResults()
    render_ssgsea(data, results, legacy_views(data), exports, active=st.session_state.get("opened", True))
    st.session_state.tables = {k: v.table for k, v in exports.items()}


def _run(at):
    at.run(timeout=60)
    assert not at.exception
    assert not at.error, [item.value for item in at.error]
    return at.session_state.tables


def test_applied_controls_and_endpoint_invalidations():
    at = AppTest.from_function(_app)
    scored = _run(at)["ssgsea_scores.csv"]
    assert set(scored) == {"A", "B", "All Genes"}
    assert len(scored) == 32
    at.selectbox(key="ssgsea_surv_method").select("Two percentiles")
    assert "ssgsea_groups.csv" not in _run(at)
    at.toggle(key="ssgsea_surv_exclude").set_value(True)
    at.button(key="ssgsea_surv_apply").click()
    tables = _run(at)
    membership = tables["ssgsea_groups.csv"]
    assert len(membership) == 30
    assert membership.Included.equals(membership.Cluster.ne("Intermediate"))
    assert "ssgsea_survival_summary.csv" in tables
    at.multiselect(key="ssgsea_surv_shown").set_value(["B"])
    tables = _run(at)
    assert tables["ssgsea_scores.csv"].equals(scored)
    assert tables["ssgsea_groups.csv"].equals(membership)
    at.session_state.endpoint = "DSS"
    tables = _run(at)
    assert tables["ssgsea_scores.csv"].equals(scored)
    assert "ssgsea_groups.csv" not in tables
    at.session_state.size = 29
    assert len(_run(at)["ssgsea_scores.csv"]) == 29
    at.session_state.empty = True
    assert not _run(at)
    assert not at.button


def test_empty_selection_scores_only_all_genes_automatically():
    at = AppTest.from_function(_app)
    _run(at)
    original = _run(at)["ssgsea_scores.csv"]
    at.multiselect(key="ssgsea_surv_sets").set_value([])
    assert set(original) == {"A", "B", "All Genes"}
    assert list(_run(at)["ssgsea_scores.csv"]) == ["All Genes"]


def test_ssgsea_elbows_only_use_endpoint_samples_and_mask_the_same_rows_for_all_fits(monkeypatch):
    from unittest.mock import Mock

    import numpy as np
    import pandas as pd

    from survsig_remastered import ssgsea_heatmap, ssgsea_scoring

    def scored(expression, samples, members, *args):
        values = np.r_[np.arange(-60, 0, 10), np.linspace(0, 1, 18), np.arange(11, 71, 10), 1000., 2000.]
        return (pd.DataFrame({name: values for name in members}, index=samples),
                {name: len(members[name]) for name in members})

    monkeypatch.setattr(ssgsea_scoring, "_run", scored)
    heatmap = Mock()
    monkeypatch.setattr(ssgsea_heatmap, "render_survival_heatmap", heatmap)
    app = AppTest.from_function(_app)
    app.session_state.first = "A elbows"
    _run(app)
    method = app.selectbox(key="ssgsea_surv_method")
    assert method.value == "Automatic" and method.options[:2] == ["Automatic (Log-rank)", "Elbow (Distribution)"]
    app.selectbox(key="ssgsea_surv_method").select("Elbow (Distribution)")
    _run(app)
    assert any("Low 6" in x.value and "High 6" in x.value for x in app.caption)
    app.toggle(key="ssgsea_surv_exclude").set_value(True)
    app.button(key="ssgsea_surv_apply").click()
    tables = _run(app)
    assert "ssgsea_threshold_scan.csv" not in tables
    membership = tables["ssgsea_groups.csv"]
    assert len(membership) == 30
    assert membership["Cutoff mode"].eq("Both elbows").all()
    assert membership.Included.sum() == tables["ssgsea_survival_summary.csv"].Cluster_Size.sum() == 12
    assert heatmap.call_args.args[3].equals(membership.loc[membership.Included, "Cluster"])
    next(b for b in app.button if b.label == "Fit Cox model").click()
    tables = _run(app)
    assert tables["ssgsea_cox.csv"].Samples.iloc[0] == 12
    app.selectbox(key="ssgsea_surv_elbow_mode").select("Lower elbow")
    _run(app)
    app.button(key="ssgsea_surv_apply").click()
    tables = _run(app)
    assert "ssgsea_cox.csv" not in tables
    assert tables["ssgsea_pairwise.csv"].Comparison.tolist() == ["Low vs Rest"]
    assert tables["ssgsea_groups.csv"].Included.sum() == 30


def test_ssgsea_export_uses_tested_grid_even_with_unapplied_edits():
    at = AppTest.from_function(_app)
    _run(at)
    at.slider(key="ssgsea_surv_range").set_range(15, 58)
    at.selectbox(key="ssgsea_surv_step").select(5)
    at.button(key="ssgsea_surv_apply").click()
    tables = _run(at)
    assert tables["ssgsea_threshold_scan.csv"].Threshold_Percentage.tolist() == list(range(15, 56, 5))
    at.selectbox(key="ssgsea_surv_step").select(1)
    membership = _run(at)["ssgsea_groups.csv"]
    assert membership["Cutoff first percentile"].eq(15).all()
    assert membership["Cutoff last percentile"].eq(55).all()
    assert membership["Cutoff step"].eq(5).all()
    assert membership["Cutoff tests"].eq(9).all()


def test_invalidation_on_changed_clustering_labels():
    at = AppTest.from_function(_app)
    _run(at)
    at.session_state.first = "C"
    assert set(_run(at)["ssgsea_scores.csv"]) == {"B", "C", "All Genes"}


def test_collapsed_distribution_skips_plot_without_losing_scoring_or_hidden_exports(monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import ssgsea, ssgsea_scoring

    scoring = Mock(wraps=ssgsea_scoring._run)
    distribution = Mock(wraps=ssgsea.render_distribution)
    monkeypatch.setattr(ssgsea_scoring, "_run", scoring)
    monkeypatch.setattr(ssgsea, "render_distribution", distribution)
    app = AppTest.from_function(_app)
    scores = _run(app)["ssgsea_scores.csv"]
    app.session_state.ssgsea_distributions = False
    assert _change_view(app, "Compare")["ssgsea_scores.csv"].equals(scores)
    assert distribution.call_count == scoring.call_count == 1
    app.session_state.ssgsea_distributions = True
    assert _run(app)["ssgsea_scores.csv"].equals(scores)
    assert distribution.call_count == 2 and scoring.call_count == 1


def test_cox_exclusion_and_current_archive(monkeypatch):
    from io import BytesIO
    from unittest.mock import Mock
    from zipfile import ZipFile

    import pandas as pd

    from survsig_remastered import ssgsea_heatmap, ssgsea_scoring, ssgsea_survival
    from survsig_remastered.results_export import CsvResult, build_result_zip

    fit = Mock(wraps=ssgsea_scoring._run)
    order = Mock(wraps=ssgsea_heatmap.expression_order)
    groups = Mock(wraps=ssgsea_survival.group_scores)
    monkeypatch.setattr(ssgsea_scoring, "_run", fit)
    monkeypatch.setattr(ssgsea_heatmap, "expression_order", order)
    monkeypatch.setattr(ssgsea_survival, "group_scores", groups)
    at = AppTest.from_function(_app)
    # AppTest runs share a synthetic session ID. Use a distinct input for call counts.
    at.session_state.size = 31
    _run(at)
    at.selectbox(key="ssgsea_surv_method").select("Two percentiles")
    _run(at)
    at.button(key="ssgsea_surv_apply").click()
    _run(at)
    next(b for b in at.button if b.label == "Fit Cox model").click()
    tables = _run(at)
    assert tables["ssgsea_cox.csv"].Samples.iloc[0] == 30
    at.toggle(key="ssgsea_surv_exclude").set_value(True)
    _run(at)
    at.button(key="ssgsea_surv_apply").click()
    assert "ssgsea_cox.csv" not in _run(at)
    next(b for b in at.button if b.label == "Fit Cox model").click()
    tables = _run(at)
    included = tables["ssgsea_groups.csv"].query("Included")
    assert tables["ssgsea_cox.csv"].Samples.iloc[0] == len(included) < 30
    assert tables["ssgsea_cox.csv"].Events.iloc[0] == included.Status.sum()
    assert tables["ssgsea_survival_summary.csv"].Cluster_Size.sum() == len(included)
    assert order.call_args.args[0].columns.equals(included.index)
    at.toggle(key="ssgsea_surv_genes_True").set_value(False)
    assert _run(at)["ssgsea_cox.csv"].equals(tables["ssgsea_cox.csv"])
    assert order.call_count == 2
    assert groups.call_count == 1
    assert fit.call_count == 1
    archive = build_result_zip(None, tables={name: CsvResult(table) for name, table in tables.items()})
    with ZipFile(BytesIO(archive)) as files:
        assert set(files.namelist()) == {
            "ssgsea_scores.csv", "ssgsea_groups.csv", "ssgsea_cox.csv",
            "ssgsea_survival_summary.csv", "ssgsea_pairwise.csv",
        }
        assert pd.read_csv(files.open("ssgsea_cox.csv")).Samples.iloc[0] == len(included)
    at.session_state.endpoint = "DSS"
    assert set(_run(at)) == {"ssgsea_scores.csv"}
    assert fit.call_count == 1
    assert "_ssgsea_cox_applied" not in at.session_state


def _change_view(at, name):
    at.segmented_control(key="ssgsea_view").set_value(name)
    return _run(at)


def test_shared_distribution_precedes_scoring_and_view_controls():
    at = AppTest.from_function(_app)

    def check_order(name):
        distribution, = [panel for panel in at.expander if panel.label == "NES distributions"]
        scoring = at.multiselect(key="ssgsea_surv_sets")
        view = at.segmented_control(key="ssgsea_view")
        assert view.value == name
        page = list(at.main)
        assert page.index(distribution) < page.index(scoring) < page.index(view)

    _run(at)
    check_order("Survival")
    at.multiselect(key="ssgsea_surv_shown").set_value(["B"])
    _change_view(at, "Compare")
    check_order("Compare")
    assert at.multiselect(key="ssgsea_surv_shown").value == ["B"]


def test_one_run_retains_survival_drafts_and_only_current_exports(monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import ssgsea_km, ssgsea_scoring

    scoring = Mock(wraps=ssgsea_scoring._run)
    preview = Mock(wraps=ssgsea_km.render_km)
    monkeypatch.setattr(ssgsea_scoring, "_run", scoring)
    monkeypatch.setattr(ssgsea_km, "render_km", preview)
    at = AppTest.from_function(_app)
    _run(at)
    assert at.segmented_control(key="ssgsea_view").value == "Survival"
    at.selectbox(key="ssgsea_surv_method").select("Two percentiles")
    _run(at)
    at.toggle(key="ssgsea_surv_exclude").set_value(True)
    at.button(key="ssgsea_surv_apply").click()
    _run(at)
    next(b for b in at.button if b.label == "Fit Cox model").click()
    survival = _run(at)
    at.slider(key="ssgsea_surv_limits").set_value((21, 79))
    _run(at)
    before = preview.call_count
    both = _change_view(at, "Compare")
    assert preview.call_count == before
    for name in survival:
        assert both[name].equals(survival[name])
    assert both["ssgsea_compare_pair.csv"].N.iloc[0] == 32
    assert len(both["ssgsea_compare_samples.csv"]) == 32
    assert "ssgsea_compare_scan.csv" not in both
    at.selectbox(key="ssgsea_compare_gene").select("G18")
    both = _run(at)
    back = _change_view(at, "Survival")
    assert at.slider(key="ssgsea_surv_limits").value == (21, 79)
    assert at.toggle(key="ssgsea_surv_exclude").value
    assert back["ssgsea_compare_pair.csv"].equals(both["ssgsea_compare_pair.csv"])
    assert back["ssgsea_cox.csv"].equals(survival["ssgsea_cox.csv"])
    _change_view(at, "Compare")
    assert at.selectbox(key="ssgsea_compare_gene").value == "G18"
    at.session_state.endpoint = "DSS"
    after = _run(at)
    assert "ssgsea_cox.csv" not in after and "ssgsea_groups.csv" not in after
    assert after["ssgsea_compare_pair.csv"].equals(both["ssgsea_compare_pair.csv"])
    assert scoring.call_count == 1
    at.slider(key="ssgsea_surv_weight").set_value(.7)
    assert not _run(at)["ssgsea_scores.csv"].equals(survival["ssgsea_scores.csv"])
    assert "ssgsea_groups.csv" not in _change_view(at, "Survival")
    assert scoring.call_count == 2


def test_compare_scan_family_method_and_expiry(monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import correlation, numerical_cache

    spy = Mock(wraps=correlation.scan_correlations)
    monkeypatch.setattr(correlation, "scan_correlations", spy)
    at = AppTest.from_function(_app)
    at.session_state.first = "G0"
    at.session_state.no_endpoint = True
    _run(at)
    tables = _run(at)
    assert at.segmented_control(key="ssgsea_view").value == "Compare"
    at.selectbox(key="ssgsea_compare_y").select("G0")
    tables = _run(at)
    pair = tables["ssgsea_compare_pair.csv"].iloc[0]
    assert pair.X == pair.Y == "G0" and pair.N == 32
    assert "**32 paired samples**" in [m.value for m in at.markdown]
    assert not any("Spearman ρ =" in m.value for m in at.markdown)
    assert spy.call_count == 0
    at.button(key="ssgsea_compare_scan").click()
    tables = _run(at)
    scan = tables["ssgsea_compare_scan.csv"]
    assert len(scan) == 30
    assert scan.P_Value.is_monotonic_increasing
    assert scan.set_index("X").loc["G0"].P_Value_FDR == tables["ssgsea_compare_pair.csv"].P_Value_FDR.iloc[0]
    at.selectbox(key="ssgsea_compare_gene").select("G12")
    at.selectbox(key="ssgsea_compare_field").select("Monochrome")
    tables = _run(at)
    assert not any(name.startswith("ssgsea_compare_groups") for name in tables)
    assert tables["ssgsea_compare_scan.csv"].equals(scan)
    assert _change_view(at, "Survival")["ssgsea_compare_scan.csv"].equals(scan)
    assert spy.call_count == 1
    _change_view(at, "Compare")
    at.selectbox(key="ssgsea_compare_method").select("Pearson")
    tables = _run(at)
    assert "ssgsea_compare_scan.csv" not in tables
    assert "P_Value_FDR" not in tables["ssgsea_compare_pair.csv"]
    at.selectbox(key="ssgsea_compare_scan_method").select("Spearman")
    at.button(key="ssgsea_compare_scan").click()
    tables = _run(at)
    assert tables["ssgsea_compare_scan.csv"].equals(scan)
    assert "P_Value_FDR" not in tables["ssgsea_compare_pair.csv"]
    assert spy.call_count == 1
    at.multiselect(key="ssgsea_surv_shown").set_value(["G0"])
    at.selectbox(key="ssgsea_compare_type").select("Scored gene set")
    assert "ssgsea_compare_scan.csv" not in _run(at)
    at.button(key="ssgsea_compare_scan").click()
    tables = _run(at)
    assert set(tables["ssgsea_compare_scan.csv"].X) == {"All Genes", "B"}
    assert spy.call_count == 2
    now = numerical_cache.monotonic()
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: now + numerical_cache.ML_CACHE_TTL_SECONDS + 1)
    assert "ssgsea_compare_scan.csv" not in _run(at)
    assert spy.call_count == 2


def test_only_all_genes_compare_and_hidden_group_tests():
    at = AppTest.from_function(_app)
    _run(at)
    at.multiselect(key="ssgsea_surv_sets").set_value([])
    _run(at)
    tables = _change_view(at, "Compare")
    assert tables["ssgsea_compare_pair.csv"].Y.iloc[0] == "All Genes"
    assert tables["ssgsea_compare_groups_x.csv"].N_1.iloc[0] == 16
    assert tables["ssgsea_compare_groups_y.csv"].N_2.iloc[0] == 16
    assert not any(s.key == "ssgsea_compare_type" for s in at.selectbox)
    at.session_state.size = 28
    assert _run(at)["ssgsea_compare_pair.csv"].N.iloc[0] == 28


def test_scoring_starts_on_tab_entry_and_reuses_all_clusters(monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import ssgsea_scoring

    scoring = Mock(wraps=ssgsea_scoring._run)
    monkeypatch.setattr(ssgsea_scoring, "_run", scoring)
    at = AppTest.from_function(_app)
    at.session_state.opened = False
    assert not _run(at) and not scoring.called
    at.session_state.opened = True
    scores = _run(at)["ssgsea_scores.csv"]
    assert at.multiselect(key="ssgsea_surv_sets").value == ["A", "B"]
    assert all(b.label != "Run ssGSEA" for b in at.button)
    assert scoring.call_count == 1
    at.session_state.opened = False
    assert _run(at)["ssgsea_scores.csv"].equals(scores)
    at.session_state.opened = True
    assert _run(at)["ssgsea_scores.csv"].equals(scores)
    assert scoring.call_count == 1
    at.multiselect(key="ssgsea_surv_sets").set_value(["B"])
    assert list(_run(at)["ssgsea_scores.csv"]) == ["B", "All Genes"]
    assert scoring.call_count == 2
    at.session_state.opened = False
    at.session_state.size = 23
    assert not _run(at) and scoring.call_count == 2
    at.session_state.opened = True
    assert len(_run(at)["ssgsea_scores.csv"]) == 23 and scoring.call_count == 3


def test_unselected_cluster_rename_keeps_all_genes_only_and_current_groups():
    at = AppTest.from_function(_app)
    _run(at)
    at.multiselect(key="ssgsea_surv_sets").set_value([])
    at.selectbox(key="ssgsea_surv_method").select("Median")
    _run(at)
    at.button(key="ssgsea_surv_apply").click()
    before = _run(at)
    assert "ssgsea_groups.csv" in before
    at.session_state.opened = False
    at.session_state.first = "C"
    assert _run(at)["ssgsea_groups.csv"].equals(before["ssgsea_groups.csv"])
    at.session_state.opened = True
    assert _run(at)["ssgsea_scores.csv"].equals(before["ssgsea_scores.csv"])
    assert at.multiselect(key="ssgsea_surv_sets").value == []


def test_hidden_sample_change_keeps_display_and_order_choices():
    at = AppTest.from_function(_app)
    _run(at)
    at.multiselect(key="ssgsea_surv_shown").set_value(["A", "B"])
    at.radio(key="ssgsea_surv_order").set_value("Custom")
    _run(at)
    at.multiselect(key="ssgsea_surv_custom_order").set_value(["B", "A"])
    _run(at)
    at.session_state.opened = False
    at.session_state.size = 23
    assert not _run(at)
    at.session_state.opened = True
    _run(at)
    assert at.multiselect(key="ssgsea_surv_shown").value == ["A", "B"]
    assert at.multiselect(key="ssgsea_surv_custom_order").value == ["B", "A"]


def test_group_sentinels_are_not_extra_hypotheses_or_dropped_pairs():
    at = AppTest.from_function(_app)
    at.session_state.special_groups = True
    _run(at)
    tables = _change_view(at, "Compare")
    assert tables["ssgsea_compare_pair.csv"].N.iat[0] == 32
    assert (tables["ssgsea_compare_samples.csv"].Group == "Missing").sum() == 8
    for axis in "xy":
        groups = tables[f"ssgsea_compare_groups_{axis}.csv"]
        assert len(groups) == 1
        assert groups.N_1.iat[0] + groups.N_2.iat[0] == 24
        assert groups.P_Value.iat[0] == groups.P_Value_FDR.iat[0]


def test_uncached_ranking_sets_x_before_the_ranking_disappears(monkeypatch):
    from survsig_remastered import ssgsea_compare

    state = {"rank": {"selection": {"rows": [1]}}}
    monkeypatch.setattr(ssgsea_compare.st, "session_state", state)
    ssgsea_compare._use_uncached("rank", "x", ("A", "B"))
    assert state["x"] == "B"
    for rows in ([], [2]):
        state["rank"]["selection"]["rows"] = rows
        ssgsea_compare._use_uncached("rank", "x", ("A", "B"))
        assert state["x"] == "B"


def test_each_scatter_keeps_its_own_settings_without_recomputing_results(monkeypatch):
    import json
    from unittest.mock import Mock

    from survsig_remastered import correlation, ssgsea_scoring, ssgsea_survival

    def markers(key):
        chart, = [c for c in at.get("plotly_chart") if c.proto.id.endswith(f"-ssgsea_plot_{key}")]
        return [t["marker"] for t in json.loads(chart.proto.spec)["data"] if "markers" in t.get("mode", "")]

    def customize(key):
        at.number_input(key=f"ssgsea_marker_size:{key}").set_value(13.5)
        at.number_input(key=f"ssgsea_border_width:{key}").set_value(1.7)
        at.color_picker(key=f"ssgsea_border_color:{key}").set_value("#654123")

    def check(key):
        points = markers(key)
        assert points
        for marker in points:
            assert marker["size"] == (19.5 if marker.get("color") == "yellow" else 13.5)
            assert marker["line"] == {"color": "#654123", "width": 1.7}

    scoring = Mock(wraps=ssgsea_scoring._run)
    grouping = Mock(wraps=ssgsea_survival.group_scores)
    scan = Mock(wraps=correlation.scan_correlations)
    monkeypatch.setattr(ssgsea_scoring, "_run", scoring)
    monkeypatch.setattr(ssgsea_survival, "group_scores", grouping)
    monkeypatch.setattr(correlation, "scan_correlations", scan)
    at = AppTest.from_function(_app)
    _run(at)
    at.button(key="ssgsea_surv_apply").click()
    before = _run(at)
    jitter_default = markers("profile_jitter")
    assert jitter_default[0]["size"] == 15
    for key in ("profile", "distributions", "threshold_scan"):
        customize(key)
    after = _run(at)
    for key in ("profile", "distributions", "threshold_scan"):
        check(key)
    assert markers("profile_jitter") == jitter_default
    assert all(after[k].equals(v) for k, v in before.items())
    customize("profile_jitter")
    _run(at)
    check("profile_jitter")

    _change_view(at, "Compare")
    at.button(key="ssgsea_compare_scan").click()
    before = _run(at)
    default_y = markers("compare_groups_y")
    for key in ("compare_scatter", "compare_groups_x"):
        customize(key)
    after = _run(at)
    assert all(after[k].equals(v) for k, v in before.items())
    assert markers("compare_groups_y") == default_y
    check("compare_scatter")
    check("compare_groups_x")
    customize("compare_groups_y")
    _run(at)
    check("compare_groups_y")

    _change_view(at, "Survival")
    check("profile_jitter")
    at.button(key="ssgsea_marker_reset:profile_jitter").click()
    _run(at)
    assert markers("profile_jitter") == jitter_default
    check("profile")
    check("distributions")
    _change_view(at, "Compare")
    check("compare_scatter")
    assert scoring.call_count == grouping.call_count == scan.call_count == 1


def test_group_color_popovers_keep_related_plots_in_sync_and_leave_tables_unchanged():
    import json

    def trace_colors(key):
        chart, = [c for c in at.get("plotly_chart") if c.proto.id.endswith(f"-ssgsea_plot_{key}")]
        return {t["name"]: t["marker"]["color"] for t in json.loads(chart.proto.spec)["data"]
                if "markers" in t.get("mode", "")}

    at = AppTest.from_function(_app)
    _run(at)
    at.button(key="ssgsea_surv_apply").click()
    before = _run(at)
    at.color_picker(key="ssgsea_surv_color_Low").set_value("#158058")
    after = _run(at)
    for profile in ("profile", "profile_jitter"):
        assert trace_colors(profile)["Low"] == "#158058"
    assert all(after[k].equals(v) for k, v in before.items())
    at.selectbox(key="ssgsea_surv_color_by").select("Sex")
    before = _change_view(at, "Compare")
    titles = [e.proto.popover.label for e in at.get("popover")]
    assert {"Group colors", "Group order", "Set order", "Scan and plot settings"} <= set(titles)
    assert titles.count("Plot advanced settings") == 4
    keys = ("compare_scatter", "compare_groups_x", "compare_groups_y", "distributions")
    originals = [trace_colors(k) for k in keys]
    next(c for c in at.color_picker if c.label == "M").set_value("#304455")
    after = _run(at)
    assert all(trace_colors(k)["M"] == "#304455" for k in keys)
    assert all(after[k].equals(v) for k, v in before.items())
    at.button(key="ssgsea_color_reset:Sex").click()
    _run(at)
    assert [trace_colors(k) for k in keys] == originals
    _change_view(at, "Survival")
    assert trace_colors("profile")["Low"] == "#158058"


def test_hidden_pair_exports_skip_pair_and_rank_computation_and_drop_stale_groups(monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import ssgsea_compare as compare

    app = AppTest.from_function(_app)
    app.session_state.outcome = "Sex"
    _run(app)
    _change_view(app, "Compare")
    app.button(key="ssgsea_compare_scan").click()
    visible = _run(app)
    note = visible["ssgsea_compare_groups_x.csv"].Interpretation.iat[0]
    assert "overlapping samples" in note
    assert "Interpretation" not in visible["ssgsea_compare_pair.csv"]
    for entry in ("_sample_table", "_scan", "comparison_statistics", "_tracks", "export_comparison"):
        monkeypatch.setattr(compare, entry, Mock(side_effect=AssertionError("hidden calculation")))
    app.session_state.opened = False
    hidden = _run(app)
    assert all(hidden[name].equals(table) for name, table in visible.items())
    app.session_state.special_groups = True
    hidden = _run(app)
    assert not any("compare_groups" in name for name in hidden)
    assert "Group" not in hidden["ssgsea_compare_samples.csv"]
    assert visible["ssgsea_compare_scan.csv"].equals(hidden["ssgsea_compare_scan.csv"])
    assert "P_Value_FDR" in hidden["ssgsea_compare_pair.csv"]
    monkeypatch.setattr(compare, "ML_CACHE_TTL_SECONDS", 0)
    expired = _run(app)
    assert not any(name.startswith("ssgsea_compare") for name in expired)


def test_cox_inputs_and_sample_summary_preserve_the_exact_endpoint_and_model_populations(monkeypatch):
    from unittest.mock import Mock

    from survsig_remastered import ssgsea_cox as cox

    calls = Mock(wraps=cox.prepare_cox_data)
    monkeypatch.setattr(cox, "prepare_cox_data", calls)
    app = AppTest.from_function(_app)
    app.session_state.outcome = "OS Status (event)"
    app.session_state.missing_covariate = True
    app.session_state.size = 31
    _run(app)
    app.selectbox(key="ssgsea_surv_method").select("Median")
    _run(app)
    app.button(key="ssgsea_surv_apply").click()
    _run(app)
    assert calls.call_count == 1
    assert any("overlapping samples" in warning.value for warning in app.warning)
    covariates = next(widget for widget in app.multiselect if widget.label == "Covariates")
    covariates.set_value(["Cluster", "Sex"])
    _run(app)
    next(b for b in app.button if b.label == "Fit Cox model").click()
    tables = _run(app)
    assert calls.call_count == 1
    assert tables["ssgsea_cox.csv"].Samples.iat[0] == 29
    membership = tables["ssgsea_groups.csv"]
    assert membership.Included.sum() == 30
    assert membership["Cox included"].sum() == 29
    assert membership.loc["000", "Cox exclusion"] == "Missing or filtered covariates"
    assert not any(button.label == "Download sample table" for button in app.get("download_button"))
    app.session_state.ssgsea_sample_processing = True
    app.session_state.restored = True
    tables = _run(app)
    assert any("may overlap" in warning.value for warning in app.warning)
    assert "may overlap" in tables["ssgsea_cox.csv"].Interpretation.iat[0]
    details = next(item.value for item in app.dataframe if "Cox included" in item.value)
    assert len(details) == 32
    assert details.loc["031", "Exclusion"] == "Not scored"
    assert details.loc["030", "Exclusion"] == "Missing or invalid OS time or status"
    assert details["Cox included"].sum() == 29
    assert any(button.label == "Download sample table" for button in app.get("download_button"))
    app.session_state.opened = False
    app.session_state.outcome = "Sex"
    monkeypatch.setattr(cox, "ML_CACHE_TTL_SECONDS", 0)
    tables = _run(app)
    assert "ssgsea_cox.csv" not in tables
    assert "Cox included" not in tables["ssgsea_groups.csv"]
    assert "Interpretation" not in tables["ssgsea_groups.csv"]
    app.session_state.opened = True
    app.session_state.missing_covariate = False
    _run(app)
    assert calls.call_count == 2
