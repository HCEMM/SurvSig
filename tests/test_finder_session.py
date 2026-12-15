"""Session boundaries and the real Finder renderer (without downstream clustering)."""
import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered import finder_core as core
from survsig_remastered.cohort import CohortData


def cohort():
    x = pd.DataFrame(np.arange(48.).reshape(4, 12) ** 2, index=list("ABCD"))
    return CohortData("George-SCLC", x, pd.DataFrame({"NE": ["A"] * 6 + ["B"] * 6}),
                      pd.DataFrame(columns=["Time", "Status"]), "OS", ("NE",), "v1")


def test_exact_scope_keys_and_unversioned_values():
    data = cohort()
    a = data.for_samples(data.expression.columns[:10])
    b = data.for_samples(data.expression.columns[-10:])
    assert core.cohort_key(a) != core.cohort_key(b)
    assert core.cohort_key(a) != core.cohort_key(a.for_samples(a.expression.columns[::-1]))
    from dataclasses import replace
    assert core.cohort_key(a) != core.cohort_key(replace(a, cache_token="v2"))
    assert core.cohort_key(a) == core.cohort_key(replace(a, endpoint="DFI"))
    unversioned = replace(data, cache_token=None)
    identity = core.cohort_key(unversioned)
    unversioned.expression.iloc[-1, -1] += 1
    assert core.cohort_key(unversioned) != identity


def test_cache_exact_expiry_bounds_and_isolation(monkeypatch):
    now = [0.]
    monkeypatch.setattr(core, "monotonic", lambda: now[0])
    memo = core.FinderCache(max_bytes=4096, max_entries=2)
    assert memo.get_or_compute("a", lambda: 5) == 5
    assert memo.get_or_compute("a", lambda: 6) == 5
    assert core.FinderCache().get("a") is None
    memo.get_or_compute("b", lambda: 2)
    memo.get_or_compute("c", lambda: 3)
    assert memo.get("a") is None
    memo.get_or_compute("big", lambda: bytes(5000))
    assert memo.get("big") is None and memo.get("b") == 2
    now[0] += core.ML_CACHE_TTL_SECONDS
    assert memo.get("b") is None
    assert memo.get_or_compute(None, lambda: 99) == 99 and memo.get(None) is None


def panel(tmp_path):
    app = AppTest.from_string("""
import streamlit as st
from pathlib import Path
from survsig_remastered.gene_set_finder import render_gene_set_finder
data = st.session_state.source
paths = {k: str(Path(st.session_state.folder) / (k + ".csv")) for k in [
    "uploaded_gene_clusters", "not_dictionary_genes", "not_dataset_genes", "corrected_genes"]}
exports = {}
opened = st.toggle("Open", value=True, key="opened")
selection = render_gene_set_finder(data, Path(st.session_state.folder), paths, exports, visible=opened)
st.session_state.returned = None if selection is None else selection.selected
st.session_state.exported = exports
""", default_timeout=20)
    app.session_state.source = cohort()
    app.session_state.folder = str(tmp_path)
    return app.run()


def test_suggested_k_is_a_draft_until_applied_and_no_elbow_never_reuses_it(tmp_path, monkeypatch):
    from dataclasses import replace
    from survsig_remastered import elbow

    app = panel(tmp_path)
    scores = np.r_[120, 96, 72, 48, np.arange(16, 0, -1)]
    x = pd.DataFrame(np.outer(scores, [-1., 1.] * 6), index=[f"G{i}" for i in range(len(scores))])
    app.session_state.source = replace(cohort(), expression=x)
    app.selectbox(key="gf:expr:method").select(core.SD).run()
    assert app.selectbox(key="gf:expr:selection").value == "Manual"
    app.number_input(key="gf:expr:count").set_value(10).run()
    app.button(key="gf_apply").click().run()
    assert len(app.session_state.returned) == 10
    with monkeypatch.context() as patch:
        patch.setattr(elbow, "_bend", lambda *args: 1 / 0)
        app.button(key="gf_suggest").click().run()
        assert app.number_input(key="gf:expr:count").value == 5
        assert len(app.session_state.returned) == 10
        app.button(key="gf_apply").click().run()
        assert len(app.session_state.returned) == 5
        app.selectbox(key="gf:expr:selection").select(core.ELBOW).run()
        app.button(key="gf_apply").click().run()
        settings = app.session_state.exported["finder_settings.csv"].table.iloc[0]
        assert settings["Gene number selection"] == core.ELBOW and settings["Applied K"] == 5
    app.session_state.source = replace(cohort(), expression=x * 0, cache_token="flat")
    app.button(key="gf_apply").click().run()
    assert not app.exception and any("No clear elbow detected" in msg.value for msg in app.warning)
    assert app.session_state.returned is None and not app.session_state.exported
    app.toggle(key="opened").set_value(False).run()
    assert app.session_state.returned is None


def test_explicit_run_and_hidden_reuse(tmp_path, monkeypatch):
    app = panel(tmp_path)
    assert not app.exception and app.session_state.returned is None
    app.selectbox(key="gf:expr:method").select(core.SD).run()
    app.button(key="gf_apply").click().run()
    assert not app.exception
    chosen = app.session_state.returned
    assert list(chosen.index) == ["C", "D"]
    assert app.session_state.exported["gene_list.csv"].table.tolist() == ["C", "D"]
    from survsig_remastered import finder_expression
    monkeypatch.setattr(finder_expression, "expression_result", lambda *args: 1 / 0)
    app.toggle(key="opened").set_value(False).run()
    assert not app.exception
    pd.testing.assert_frame_equal(app.session_state.returned, chosen)
    assert "finder_ranking.csv" in app.session_state.exported
    assert not app.selectbox and not app.get("plotly_chart")
    app.session_state.source = cohort().for_samples(pd.Index(range(1, 12)))
    app.run()
    assert app.session_state.returned is None and not app.session_state.exported


def test_finder_limits_follow_active_samples_across_reference_and_mode_changes(tmp_path, monkeypatch, symbol_dictionary):
    from dataclasses import replace
    from survsig_remastered import finder_reference

    reference = replace(cohort(), expression=pd.DataFrame(
        np.arange(3000 * 12.).reshape(3000, 12), index=[f"G{i}" for i in range(3000)],
    ))
    monkeypatch.setattr(finder_reference, "cached_cohort", lambda *args: reference)
    app = panel(tmp_path)
    x = pd.DataFrame(np.ones((4, 10000)), index=reference.expression.index[:4])
    active = replace(cohort(), cohort="TCGA", expression=x, annotations=pd.DataFrame(index=x.columns),
                     subtype_fields=())
    app.session_state.source = active.for_samples(x.columns[:5000])
    app.session_state["finder_reference:TCGA"] = "George-SCLC"
    app.run()
    assert app.number_input(key="gf:expr:count").max == 1500
    app.number_input(key="gf:expr:count").set_value(1499).run()
    app.session_state.source = active
    app.run()
    count = app.number_input(key="gf:expr:count")
    assert count.max == 750 and count.value <= 750
    app.session_state["gf_mode"] = "Clinical groups"
    app.run()
    assert app.number_input(key="gf:clin:count").max == 750
    app.selectbox(key="gf:clin:method").select(core.MANN).run()
    app.selectbox(key="gf:clin:transfer").select("Choose K").run()
    assert app.number_input(key="gf:clin:k").max == 750
    app.selectbox(key="gf_candidates").select("Custom list").run()
    app.text_area(key="finder_pasted").set_value(" ".join(reference.expression.index[:751])).run()
    assert not app.exception and not app.error
    assert len(app.session_state.exported["finder_candidates_mapping.csv"].table) == 751
    assert app.number_input(key="gf:clin:k").max == 750
    assert app.session_state.returned is None


def test_cached_finder_cannot_hand_off_over_limit_genes(tmp_path, monkeypatch):
    from survsig_remastered import gene_set_finder

    app = panel(tmp_path)
    app.selectbox(key="gf:expr:method").select(core.SD).run()
    app.button(key="gf_apply").click().run()
    assert len(app.session_state.returned) == 2
    monkeypatch.setattr(gene_set_finder, "gene_limit", lambda samples: 1)
    app.toggle(key="opened").set_value(False).run()
    assert not app.exception and any("current limit" in item.value for item in app.warning)
    assert app.session_state.returned is None and not app.session_state.exported


def test_oversize_report_retains_only_current_list_and_settings(tmp_path, monkeypatch):
    app = panel(tmp_path)
    app.button(key="gf_apply").click().run()
    before = app.session_state.exported["finder_settings.csv"].table.Run.iloc[0]
    store = core.FinderCache.store

    def limited(cache, key, value):
        if key == "finder-report" and not value.result.table.empty:
            cache.discard(key)
            return False
        return store(cache, key, value)

    monkeypatch.setattr(core.FinderCache, "store", limited)
    app.selectbox(key="gf:expr:method").select(core.SD).run()
    app.button(key="gf_apply").click().run()
    chosen = app.session_state.returned
    assert len(chosen) == 2 and "finder_ranking.csv" in app.session_state.exported
    app.toggle(key="opened").set_value(False).run()
    pd.testing.assert_frame_equal(app.session_state.returned, chosen)
    assert set(app.session_state.exported) == {"gene_list.csv", "finder_settings.csv"}
    assert app.session_state.exported["finder_settings.csv"].table.Run.iloc[0] != before
    app.toggle(key="opened").set_value(True).run()
    assert app.warning and not app.get("plotly_chart") and not app.exception


def test_hidden_ranking_and_exclusions_are_materialized_on_download_only(tmp_path, monkeypatch):
    from io import BytesIO
    from unittest.mock import Mock
    from zipfile import ZipFile

    from survsig_remastered import finder_session, finder_view
    from survsig_remastered.results_export import build_result_zip

    app = panel(tmp_path)
    app.selectbox(key="gf:expr:method").select(core.SD).run()
    excluded = Mock(wraps=finder_session._excluded)
    monkeypatch.setattr(finder_session, "_excluded", excluded)
    app.button(key="gf_apply").click().run()
    assert not app.exception and not app.error
    ranking = app.session_state.exported["finder_ranking.csv"].table
    expected = ranking.loc[~ranking.Selected].to_csv(index=False)
    assert excluded.call_count == 0

    unpacked = []
    original = core.loads

    def unpack(blob):
        value = original(blob)
        if isinstance(value, pd.DataFrame) or (isinstance(value, finder_session.AppliedFinder)
                                               and not value.result.table.empty):
            unpacked.append(value)
        return value

    monkeypatch.setattr(core, "loads", unpack)
    monkeypatch.setattr(finder_session, "loads", unpack)
    app.toggle(key="opened").set_value(False).run()
    app.run()
    assert not app.exception and not unpacked and not excluded.call_count
    exports = app.session_state.exported
    with ZipFile(BytesIO(build_result_zip(None, tables=exports, standard=True))) as z:
        assert z.read("finder/finder_ranking.csv").decode() == ranking.to_csv(index=False)
        assert "finder/finder_exclusions.csv" not in z.namelist()
    assert len(unpacked) == 1 and not excluded.call_count
    with ZipFile(BytesIO(build_result_zip(None, tables=exports))) as z:
        assert z.read("finder_exclusions.csv").decode() == expected
    assert excluded.call_count == 1
    assert finder_view._download_csv(exports["finder_exclusions.csv"]) == expected
    assert excluded.call_count == 2
    app.toggle(key="opened").set_value(True).run()
    assert not app.exception
    pd.testing.assert_frame_equal(app.session_state.exported["finder_ranking.csv"].table, ranking)
    state = app.session_state["_finder_cache"]
    monkeypatch.setattr(core, "ML_CACHE_TTL_SECONDS", 0)
    app.toggle(key="opened").set_value(False).run()
    assert not app.session_state.exported and state.size == 0


def test_optional_model_failure_does_not_detach_genes(tmp_path, monkeypatch):
    from survsig_remastered import finder_stats

    def fail(*args):
        raise RuntimeError("model unavailable")

    monkeypatch.setattr(finder_stats, "evaluate_model", fail)
    app = panel(tmp_path)
    app.session_state["gf_mode"] = "Clinical groups"
    app.run()
    app.selectbox(key="gf:clin:method").select(core.CONTINUOUS).run()
    app.button(key="gf_apply").click().run()
    chosen = app.session_state.returned
    app.button(key="gf_evaluate").click().run()
    assert not app.exception and any("model unavailable" in item.value for item in app.error)
    assert "finder_ranking.csv" in app.session_state.exported
    assert "finder_model_metrics.csv" not in app.session_state.exported
    pd.testing.assert_frame_equal(app.session_state.returned, chosen)


def test_variance_filter_defaults_off_and_preserves_explicit_choice_until_reset(tmp_path):
    app = panel(tmp_path)
    assert app.toggle(key="gf:expr:filter").value is False
    assert all(field.key != "gf:expr:percentile" for field in app.number_input)
    app.button(key="gf_apply").click().run()
    settings = app.session_state.exported["finder_settings.csv"].table.iloc[0]
    assert settings["Variance percentile"] == settings["Variance source"] == "Off"
    assert len(app.session_state.returned) == settings["Applied K"] == 2
    app.toggle(key="gf:expr:filter").set_value(True).run()
    assert app.session_state.returned is None and not app.session_state.exported
    assert app.number_input(key="gf:expr:percentile").value == 95.0
    app.button(key="gf_apply").click().run()
    app.toggle(key="opened").set_value(False).run()
    app.toggle(key="opened").set_value(True).run()
    assert app.toggle(key="gf:expr:filter").value is True
    assert len(app.session_state.returned) == 1
    app.button(key="gf_reset").click().run()
    assert app.toggle(key="gf:expr:filter").value is False
    assert app.toggle(key="gf:expr:filter").proto.set_value
    assert all(field.key != "gf:expr:percentile" for field in app.number_input)
    assert app.session_state.returned is None and not app.session_state.exported


def test_pending_edits_reset_filter_and_expiry(tmp_path, monkeypatch):
    app = panel(tmp_path)
    app.selectbox(key="gf:expr:method").select(core.SD).run()
    app.button(key="gf_apply").click().run()
    app.number_input(key="gf:expr:count").set_value(3).run()
    assert any("Unapplied" in x.value for x in app.info)
    assert app.session_state.returned.index.tolist() == ["C", "D"]
    app.button(key="gf_restore").click().run()
    assert app.number_input(key="gf:expr:count").value == 2
    app.button(key="gf_reset").click().run()
    assert app.session_state.returned is None
    assert app.selectbox(key="gf:expr:method").value == "SVD"
    app.toggle(key="gf:expr:filter").set_value(True).run()
    app.button(key="gf_apply").click().run()
    assert len(app.session_state.returned) == 1
    app.text_input(key="finder_search").set_value("not-a-gene").run()
    assert len(app.session_state.exported["finder_ranking.csv"].table) == 4
    app.toggle(key="gf:expr:filter").set_value(False).run()
    assert app.session_state.returned is None and not app.session_state.exported
    app.button(key="gf_apply").click().run()
    assert len(app.session_state.returned) == 2
    future = core.monotonic() + core.ML_CACHE_TTL_SECONDS + 1
    monkeypatch.setattr(core, "monotonic", lambda: future)
    app.toggle(key="opened").set_value(False).run()
    assert app.session_state.returned is None and not app.session_state.exported


def test_published_classifiers_run_on_apply_and_keep_their_own_exports(tmp_path):
    app = panel(tmp_path)
    app.session_state["gf_mode"] = "Clinical groups"
    app.run()
    choice = app.selectbox(key="gf:clin:method")
    assert choice.value == "Artificial Neural Network"
    assert "ANN" in " ".join(choice.options)
    assert {core.CONTINUOUS, core.BINNED, core.KRUSKAL, core.MANN}.issubset(choice.options)
    for method, model, ranking in (
        ("Artificial Neural Network", "ANN", core.CONTINUOUS),
        ("Nearest Centroid", "Nearest Centroid", core.CONTINUOUS),
        ("Naive Bayes", "Categorical Naive Bayes", core.BINNED),
    ):
        if method != choice.value:
            app.selectbox(key="gf:clin:method").select(method).run()
        assert not app.session_state.exported
        app.button(key="gf_apply").click().run()
        assert not app.exception and not app.error
        files = app.session_state.exported
        settings = files["finder_settings.csv"].table.iloc[0]
        assert (settings["Method"], settings["Classifier"], settings["Gene ranking"]) == (method, model, ranking)
        assert files["finder_model_metrics.csv"].table.Model.unique().tolist() == [model]
        # Balanced accuracy describes the whole split, not each individual group.
        metrics = files["finder_model_metrics.csv"].table
        assert any(f"{metrics['Balanced accuracy'].iloc[0]:.1%}" in m.value for m in app.markdown)
        assert app.dataframe[0].value.columns.tolist() == ["Group", "Training", "Held out", "Usable test"]
        assert files["finder_confusion_matrix.csv"].table.to_numpy().sum() == 3
        assert files["gene_list.csv"].table.tolist() == list("ABCD")
        app.toggle(key="opened").set_value(False).run()
        assert set(files) == set(app.session_state.exported)
        app.toggle(key="opened").set_value(True).run()
    app.button(key="gf_reset").click().run()
    assert app.selectbox(key="gf:clin:method").value == "Artificial Neural Network"
    assert not app.session_state.exported


def test_clinical_models_and_zero_hits(tmp_path):
    app = panel(tmp_path)
    app.session_state["gf_mode"] = "Clinical groups"
    app.run()
    app.selectbox(key="gf:clin:method").select(core.CONTINUOUS).run()
    app.button(key="gf_apply").click().run()
    assert not app.exception and not app.error
    assert "finder_model_metrics.csv" not in app.session_state.exported
    initial = app.session_state.returned
    app.button(key="gf_evaluate").click().run()
    assert "finder_confusion_matrix.csv" in app.session_state.exported
    pd.testing.assert_frame_equal(app.session_state.returned, initial)
    app.toggle(key="opened").set_value(False).run()
    assert "finder_model_metrics.csv" in app.session_state.exported
    app.toggle(key="opened").set_value(True).run()
    app.toggle(key="gf:clin:balance").set_value(True).run()
    assert not app.session_state.exported
    app.toggle(key="gf:clin:balance").set_value(False).run()
    app.selectbox(key="gf:clin:method").select(core.MANN).run()
    app.button(key="gf_apply").click().run()
    assert not app.error and not app.exception and app.session_state.returned is not None
    app.selectbox(key="gf:clin:direction").select("Higher in A").run()
    app.button(key="gf_apply").click().run()
    assert app.session_state.returned is None
    assert "gene_list.csv" not in app.session_state.exported
    assert "finder_model_metrics.csv" not in app.session_state.exported
    assert len(app.session_state.exported["finder_ranking.csv"].table) == 4


def test_clinical_groups_revalidate_changed_labels(tmp_path):
    app = panel(tmp_path)
    app.session_state["gf_mode"] = "Clinical groups"
    app.run()
    app.button(key="gf_apply").click().run()
    assert app.session_state.returned is not None
    changed = cohort()
    changed.annotations.iloc[0, 0] = "B"
    app.session_state.source = changed
    app.toggle(key="opened").set_value(False).run()
    assert app.session_state.returned is None and not app.session_state.exported


def test_pasted_candidates_do_not_use_the_main_list(tmp_path, symbol_dictionary):
    app = panel(tmp_path)
    app.session_state["gl_maker_feature"] = "INSM1"
    src = cohort()
    src.expression.index = pd.Index(["ASCL1", "MYC", "INSM1", "RB1"])
    app.session_state.source = src
    app.selectbox(key="gf_candidates").select("Custom list").run()
    app.text_area(key="finder_pasted").set_value("ASCL1 MYC RB1 UNKNOWNXYZ").run()
    app.selectbox(key="gf:expr:method").select(core.SD).run()
    app.number_input(key="gf:expr:count").set_value(1).run()
    app.button(key="gf_apply").click().run()
    assert not app.exception
    expected = app.session_state.exported["finder_candidates_mapping.csv"].table
    assert set(expected.Symbol.dropna()) - {""} == {"ASCL1", "MYC", "RB1"}
    files = set(app.session_state.exported)
    assert not any(name.endswith("not_dictionary_genes.csv") for name in files)
    app.toggle(key="opened").set_value(False).run()
    assert set(app.session_state.exported) == files
    assert app.session_state.returned.index.tolist() == ["RB1"]
    app.toggle(key="opened").set_value(True).run()
    app.text_area(key="finder_pasted").set_value("ASCL1").run()
    assert app.session_state.returned is None and "gene_list.csv" not in app.session_state.exported
    assert app.session_state["gl_maker_feature"] == "INSM1"


def test_candidate_holdout_keeps_unmeasured_columns_until_split(tmp_path, symbol_dictionary):
    from dataclasses import replace

    from sklearn.model_selection import train_test_split

    app = panel(tmp_path)
    src = cohort()
    src.expression.index = pd.Index(["ASCL1", "MYC", "INSM1", "RB1"])
    app.session_state.source = src
    app.session_state["gf_mode"] = "Clinical groups"
    app.selectbox(key="gf_candidates").select("Custom list").run()
    app.text_area(key="finder_pasted").set_value("ASCL1 MYC RB1").run()
    app.button(key="gf_apply").click().run()
    before = app.session_state.exported["finder_ranking.csv"].table
    _, held = train_test_split(src.expression.columns, test_size=3, random_state=42, stratify=src.annotations.NE)
    changed = src.expression.copy()
    changed.loc[["ASCL1", "MYC", "RB1"], held[0]] = np.nan
    app.session_state.source = replace(src, expression=changed, cache_token="v2")
    app.button(key="gf_apply").click().run()
    after = app.session_state.exported["finder_ranking.csv"].table
    pd.testing.assert_frame_equal(before[["Gene", "Score", "N"]], after[["Gene", "Score", "N"]])
    assert app.session_state.exported["finder_settings.csv"].table["Reference samples"][0] == 12


def test_current_handoff_reports_only_measured_genes_and_real_clinical_overlap(tmp_path):
    from dataclasses import replace
    from survsig_remastered.finder_session import apply_finder
    from survsig_remastered.statistics_session import finder_outcome

    data = cohort()
    run = apply_finder(
        data, data, core.FinderOptions(method=core.CONTINUOUS, field="NE", groups=("A", "B"), count=3),
        core.FinderCache(), core.cohort_key(data), core.cohort_key(data),
    )
    paths = {"uploaded_gene_clusters": str(tmp_path / "groups.csv")}
    held = data.for_samples(data.expression.columns.difference(run.result.samples))
    reduced = held.expression.copy()
    reduced.loc[run.result.genes[0]] = np.nan
    active = replace(held, expression=reduced)
    for record in (run, run.handoff_only()):
        result = record.handoff(active, paths)
        exports = record.exports(active, result)
        assert list(exports["gene_list.csv"].table) == list(run.result.genes[1:])
        assert exports["finder_settings.csv"].table["Current transferred"].iat[0] == 2
        assert finder_outcome(exports, active) == ""
        all_files = record.exports(data, record.handoff(data, paths))
        assert list(all_files["gene_list.csv"].table) == list(run.result.genes)
        assert finder_outcome(all_files, data) == "NE"


def test_changed_variance_scope_cannot_reach_export_on_tab_switch(tmp_path):
    app = panel(tmp_path)
    app.button(key="gf_apply").click().run()
    assert "gene_list.csv" in app.session_state.exported
    app.toggle(key="gf:expr:filter").set_value(True)
    app.toggle(key="opened").set_value(False).run()
    assert not app.exception and not app.session_state.exported
    assert app.session_state.returned is None
    app.toggle(key="opened").set_value(True).run()
    assert app.toggle(key="gf:expr:filter").value and app.session_state.returned is None


def test_changed_clinical_groups_cannot_reach_export_on_tab_switch(tmp_path):
    app = panel(tmp_path)
    app.session_state["gf_mode"] = "Clinical groups"
    app.run()
    app.selectbox(key="gf:clin:method").select(core.CONTINUOUS).run()
    app.button(key="gf_apply").click().run()
    assert "gene_list.csv" in app.session_state.exported
    app.multiselect(key="gf:clin:groups:NE").set_value(["A"])
    app.toggle(key="opened").set_value(False).run()
    assert not app.exception and not app.session_state.exported
    assert app.session_state.returned is None


def test_replaced_candidates_on_tab_switch_do_not_export_old_list(tmp_path, symbol_dictionary):
    app = panel(tmp_path)
    data = cohort()
    data.expression.index = pd.Index(["TP53", "RB1", "ASCL1", "NEUROD1"])
    app.session_state.source = data
    app.selectbox(key="gf_candidates").select("Custom list").run()
    app.file_uploader(key="maker_uploader").upload("one.csv", b"Gene\nASCL1\nNEUROD1\n", "text/csv").run()
    app.selectbox(key="gf:expr:method").select(core.SD).run()
    app.button(key="gf_apply").click().run()
    assert "gene_list.csv" in app.session_state.exported
    app.file_uploader(key="maker_uploader").set_value(("two.csv", b"Gene\nTP53\nRB1\n", "text/csv"))
    app.toggle(key="opened").set_value(False).run()
    assert not app.exception and not app.session_state.exported
    assert app.session_state.returned is None
    app.toggle(key="opened").set_value(True).run()
    assert app.session_state.returned is None
    assert app.session_state.exported["finder_candidates_mapping.csv"].table.Symbol.tolist() == ["TP53", "RB1"]
