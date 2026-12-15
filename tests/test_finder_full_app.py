"""Full Streamlit reruns with a synthetic cohort at the shared cache boundary."""

from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from survsig_remastered import analysis_tabs, finder_expression, finder_session, gene_set_finder, selection
from survsig_remastered.cohort import CohortData
from survsig_remastered.finder_core import ELBOW, SD
from survsig_remastered.finder_view import _download_csv

FINDER = "Gene Set Finder"
CLUSTER = "Clustering"
HANDLING = "Genes Handling"


def _cohort(revision):
    samples = pd.Index([f"S{i}" for i in range(81)])
    # Distinct SD scores with an elbow. Matrix order differs from rank order.
    scores = np.r_[np.linspace(24, 4, 12), np.linspace(3.9, 3, 28)][::-1]
    x = np.random.default_rng(42).normal(size=(len(scores), len(samples)))
    x *= (scores / x.std(axis=1))[:, None]
    return CohortData(
        "George-SCLC", pd.DataFrame(x, index=[f"G{i}" for i in range(len(x))], columns=samples),
        pd.DataFrame({"NE": ["NE"] * 62 + ["non-NE"] * 19, "Group": ["A"] * 62 + ["B"] * 19},
                     index=samples),
        pd.DataFrame({"Time": np.arange(1, 82), "Status": np.arange(81) % 2}, index=samples),
        "OS", ("NE", "Group"), revision,
    )


@pytest.fixture
def finder_app(tmp_path, monkeypatch):
    root = tmp_path / "assets"
    (root / "style_items").mkdir(parents=True)
    for name in ("favicon.svg", "surv_sig_logo.svg"):
        (root / "style_items" / name).write_text('<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1"/>')
    (root / "source_data").mkdir()
    (root / "source_data/approved_symbols_sep.txt").write_text("approved_symbol\nG0\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("SURVSIG_LEGACY_ROOT", str(root))
    monkeypatch.setenv("SURVSIG_WORK_DIR", str(tmp_path / "work"))
    monkeypatch.setenv("SURVSIG_COHORT_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(tmp_path / "numba"))
    monkeypatch.setenv("MPLCONFIGDIR", str(tmp_path / "mpl"))
    monkeypatch.delenv("SURVSIG_MAX_SAMPLES", raising=False)
    data = _cohort(selection.cohort_revision(root, "George-SCLC"))
    monkeypatch.setattr(selection, "_cached_cohort", lambda *args: data)
    rank = Mock(wraps=finder_expression.expression_result)
    monkeypatch.setattr(finder_expression, "expression_result", rank)

    exports = {}
    download = analysis_tabs.render_result_download

    def capture(user, tables, **kwargs):
        exports.clear()
        exports.update(tables)
        return download(user, tables, **kwargs)

    monkeypatch.setattr(analysis_tabs, "render_result_download", capture)
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=60)
    app.session_state["_landing_animation_shown"] = True

    def visit(tab=None):
        exports.clear()
        if tab:
            app.session_state["main_analysis_tabs"] = tab
        app.run()
        assert not app.exception and not app.error, [item.value for item in (*app.exception, *app.error)]
        if tab:
            assert app.session_state["main_analysis_tabs"] == tab

    visit()
    app.segmented_control(key="gene_source").select("Finder")
    visit()
    app.selectbox(key="gf:expr:method").select(SD)
    visit()
    return app, visit, exports, rank


def _apply(app, visit):
    # Avoid compiling UMAP in CI while exercising real clustering and exports.
    app.session_state["opt_dm"] = "PCA"
    app.session_state["pot_clust"] = "K-means"
    app.button(key="gf_apply").click()
    visit()


def _interrupt_once(monkeypatch, obj, name, visit, tab):
    """Request a single Streamlit rerun inside the handoff or the visible editor."""
    original = getattr(obj, name)
    fired = False

    def interrupt(*args, **kwargs):
        nonlocal fired
        if not fired:
            fired = True
            st.rerun()
        return original(*args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(obj, name, interrupt)
        visit(tab)
    assert fired


@pytest.mark.parametrize("mode", ["Manual", ELBOW])
def test_finder_survives_reruns_and_sidebar_changes(finder_app, monkeypatch, mode):
    app, visit, exports, rank = finder_app
    state = app.session_state
    if mode == ELBOW:
        app.selectbox(key="gf:expr:selection").select(ELBOW)
        visit()
    _apply(app, visit)
    run = state["_finder_applied"]
    genes = tuple(exports["gene_list.csv"].table)
    csv = _download_csv(exports["gene_list.csv"])
    assert len(genes) >= 8

    def unchanged(n=81):
        assert rank.call_count == 1
        assert state.get("_finder_applied") == run
        settings = exports["finder_settings.csv"].table.iloc[0]
        assert settings["Run"] == run and settings["Ranking samples"] == 81
        assert len(state["_export_samples"]) == n
        assert state["_clustering_input"][0][3] == state["_export_samples"]
        assert state["_clustering_input"][0][2] == tuple(state["_genes_overview"][2].genes.Gene) == genes
        assert _download_csv(exports["gene_list.csv"]) == csv
        assert "finder_ranking.csv" in exports

    unchanged()
    visit(CLUSTER)
    app.toggle(key="3d_chb").set_value(False)
    _interrupt_once(monkeypatch, finder_session.AppliedFinder, "handoff", visit, CLUSTER)
    assert state["3d_chb"] is False
    unchanged()
    app.selectbox(key="pot_clust").select("Agglomerative Clustering")
    visit()
    assert state["pot_clust"] == "Agglomerative Clustering"
    unchanged()
    _interrupt_once(monkeypatch, gene_set_finder, "_edit", visit, FINDER)
    unchanged()
    visit(CLUSTER)
    app.session_state["opt_dm_genes"] = "PCA"
    app.session_state["pot_clust_genes"] = "K-means"
    for enabled in (True, False):
        app.toggle(key="gene_clust_chb").set_value(enabled)
        visit()
        assert state["gene_clust_chb"] is enabled
        unchanged()
    next(w for w in app.sidebar.multiselect if w.label == "NE").select("NE")
    visit()
    unchanged(62)
    for tab in (HANDLING, FINDER):
        visit(tab)
        unchanged(62)

    # A temporary empty intersection must not discard the independent Finder run.
    next(w for w in app.sidebar.radio if w.label == "Combine fields").set_value("AND")
    next(w for w in app.sidebar.multiselect if w.label == "Group").select("B")
    visit()
    assert any("No samples" in item.value for item in app.warning)
    next(w for w in app.sidebar.multiselect if w.label == "Group").unselect("B")
    app.session_state["opt_dm"] = "PCA"
    visit(FINDER)
    unchanged(62)


def test_sidebar_copy_is_a_snapshot_and_only_new_reference_requires_apply(finder_app):
    app, visit, exports, rank = finder_app
    next(w for w in app.sidebar.multiselect if w.label == "NE").select("NE")
    visit()
    _apply(app, visit)
    run = app.session_state["_finder_applied"]
    assert len(app.session_state["_export_samples"]) == 62
    assert rank.call_args.args[0].expression.shape[1] == 81
    assert exports["finder_settings.csv"].table["Reference samples"].iat[0] == 81
    app.radio(key="subtype_mode:('finder_reference', 'George-SCLC')").set_value("AND")
    visit()
    assert app.session_state["_finder_applied"] == run and rank.call_count == 1
    app.button(key="gf_copy_sidebar").click()
    visit()
    assert rank.call_count == 1 and app.session_state.get("_finder_applied") is None
    assert {"gene_list.csv", "finder_ranking.csv", "finder_settings.csv"}.isdisjoint(exports)
    _apply(app, visit)
    copied = app.session_state["_finder_applied"]
    assert copied != run
    assert rank.call_args.args[0].expression.shape[1] == 62
    assert exports["finder_settings.csv"].table["Reference samples"].iat[0] == 62
    app.button(key="gf_copy_sidebar").click()
    visit()
    next(w for w in app.sidebar.multiselect if w.label == "NE").unselect("NE")
    visit(HANDLING)
    visit(FINDER)
    assert app.session_state["_finder_applied"] == copied and rank.call_count == 2
    assert len(app.session_state["_export_samples"]) == 81
    assert exports["finder_settings.csv"].table["Reference samples"].iat[0] == 62


def test_local_subtype_change_and_candidate_edit_require_new_ranking(finder_app):
    from json import loads

    app, visit, exports, rank = finder_app
    app.selectbox(key="gf_candidates").select("Custom list")
    visit()
    app.text_area(key="finder_pasted").set_value(" ".join(f"G{i}" for i in range(25)))
    visit()
    _apply(app, visit)
    assert rank.call_args.args[0].expression.shape == (25, 81)
    run = app.session_state["_finder_applied"]
    csv = _download_csv(exports["gene_list.csv"])
    next(w for w in app.sidebar.multiselect if w.label == "NE").select("NE")
    visit(CLUSTER)
    visit(FINDER)
    assert app.session_state["_finder_applied"] == run and rank.call_count == 1
    assert _download_csv(exports["gene_list.csv"]) == csv
    assert exports["finder_settings.csv"].table["Current active samples"].iat[0] == 62
    app.multiselect(key="subtype:('finder_reference', 'George-SCLC'):NE").select("non-NE")
    visit()
    assert app.session_state.get("_finder_applied") is None
    assert "gene_list.csv" not in exports and app.session_state.get("_clustering_input") is None
    _apply(app, visit)
    assert rank.call_args.args[0].expression.shape == (25, 19)
    settings = exports["finder_settings.csv"].table.iloc[0]
    assert loads(settings["Reference filters"])["filter: NE"] == ["non-NE"]
    assert settings["Reference samples"] == 19 and settings["Active samples"] == 62
    app.text_area(key="finder_pasted").set_value("G1 G2 G3")
    visit()
    assert app.session_state.get("_finder_applied") is None
    assert "finder_ranking.csv" not in exports and rank.call_count == 2


def test_sidebar_budget_pauses_instead_of_truncating_the_applied_list(finder_app, monkeypatch):
    from survsig_remastered import large_data

    app, visit, exports, rank = finder_app
    next(w for w in app.sidebar.multiselect if w.label == "NE").select("NE")
    visit()
    app.number_input(key="gf:expr:count").set_value(20)
    _apply(app, visit)
    run = app.session_state["_finder_applied"]
    csv = _download_csv(exports["gene_list.csv"])
    monkeypatch.setattr(large_data, "MAX_MATRIX_VALUES", 20 * 62)
    next(w for w in app.sidebar.multiselect if w.label == "NE").unselect("NE")
    visit(CLUSTER)
    assert app.session_state["_finder_applied"] == run and "gene_list.csv" not in exports
    assert app.session_state.get("_clustering_input") is None
    assert any("current limit" in item.value for item in app.warning)
    visit(FINDER)
    assert app.number_input(key="gf:expr:count").max == 15
    assert not any(button.key == "gf_restore" for button in app.button)
    next(w for w in app.sidebar.multiselect if w.label == "NE").select("NE")
    visit()
    assert app.session_state["_finder_applied"] == run and rank.call_count == 1
    assert _download_csv(exports["gene_list.csv"]) == csv


def test_local_change_arriving_with_tab_switch_never_exports_stale_list(finder_app):
    app, visit, exports, rank = finder_app
    _apply(app, visit)
    assert "gene_list.csv" in exports
    # The tab switch can interrupt the rerun before the visible editor validates the new scope.
    app.multiselect(key="subtype:('finder_reference', 'George-SCLC'):NE").select("NE")
    visit(CLUSTER)
    assert app.session_state.get("_clustering_input") is None
    assert "gene_list.csv" not in exports and "finder_settings.csv" not in exports
    visit(FINDER)
    assert app.session_state.get("_finder_applied") is None and rank.call_count == 1


def test_annotation_reuses_finder_and_refreshes_plots_and_exports(finder_app, monkeypatch):
    from survsig_remastered import legacy_clustering
    from survsig_remastered.sample_grouping import ANNOTATION_KEY, GROUP_MODE_KEY

    app, visit, exports, rank = finder_app
    _apply(app, visit)
    visit(CLUSTER)
    state = app.session_state
    applied = state["_finder_applied"]

    def sample_file():
        # A filter change creates a fresh session output directory.
        user = state["session_id"]
        return f"result_data/result_data_{user}/cluster_{user}.csv"

    original = exports[sample_file()].table.copy()
    fit = Mock(wraps=legacy_clustering.fit_clustering)
    monkeypatch.setattr(legacy_clustering, "fit_clustering", fit)

    app.segmented_control(key=GROUP_MODE_KEY).set_value("Annotation")
    visit()
    assert app.selectbox(key=ANNOTATION_KEY).value == "NE"
    labels = exports[sample_file()].table.Cluster
    assert labels.value_counts().to_dict() == {"NE": 62, "non-NE": 19}
    for size in (2, 3):
        app.toggle(key="3d_chb").set_value(size == 3)
        visit()
        figure, _ = state[f"_cluster_scatter_{size}d:sample"][1]
        assert {trace.name for trace in figure.data if trace.name} == {"NE", "non-NE"}
        assert state["_clustering_survival_render"][1].sample_group_label == "NE"
        pd.testing.assert_series_equal(labels, exports[sample_file()].table.Cluster)
        assert any(header.value == "Samples by NE" for header in app.subheader)
    app.selectbox(key=ANNOTATION_KEY).select("Group")
    visit()
    assert exports[sample_file()].table.Cluster.value_counts().to_dict() == {"A": 62, "B": 19}
    assert state["_clustering_survival_render"][1].sample_group_label == "Group"
    figure, _ = state["_cluster_scatter_3d:sample"][1]
    assert {trace.name for trace in figure.data if trace.name} == {"A", "B"}
    assert not fit.called

    # Both available tracks become constant. Do not silently run a different analysis.
    app.session_state["opt_dm_genes"] = "PCA"
    app.session_state["pot_clust_genes"] = "K-means"
    app.toggle(key="gene_clust_chb").set_value(True)
    visit()
    app.toggle(key="plot_chb").set_value(False)
    visit()
    next(w for w in app.sidebar.multiselect if w.label == "NE").select("NE")
    visit()
    assert sample_file() not in exports and "clustering_settings.csv" not in exports
    assert "_clustering_survival_render" not in state
    assert any("No annotation" in message.value for message in app.info)
    next(w for w in app.sidebar.multiselect if w.label == "NE").unselect("NE")
    visit()
    assert app.selectbox(key=ANNOTATION_KEY).value == "Group"
    assert exports[sample_file()].table.Cluster.value_counts().to_dict() == {"A": 62, "B": 19}
    assert app.selectbox(key="opt_dm").value == "PCA"
    assert app.toggle(key="gene_clust_chb").value
    assert app.selectbox(key="opt_dm_genes").value == "PCA"
    assert not app.toggle(key="plot_chb").value
    app.segmented_control(key=GROUP_MODE_KEY).set_value("Clustering")
    visit()
    pd.testing.assert_frame_equal(exports[sample_file()].table, original)
    assert app.selectbox(key="pot_clust").value == "K-means"
    assert state["_finder_applied"] == applied and rank.call_count == 1
