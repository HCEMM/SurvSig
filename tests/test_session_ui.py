"""Exercise the actual session upload, confirmation callback and deferred save."""

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import selection, session_ui
from survsig_remastered.cohort import CohortData
from survsig_remastered.help_view import TABS_KEY


def _app():
    from pathlib import Path
    from types import SimpleNamespace

    import pandas as pd
    import streamlit as st

    from survsig_remastered import cluster_session, selection, session_ui
    from survsig_remastered.analysis_clustering import AxisSettings
    from survsig_remastered.clustering_controls import CONSENSUS_NMF
    from survsig_remastered.embedding_parameters import embedding_defaults
    from survsig_remastered.gene_input import GeneSelection
    from survsig_remastered.gene_mapping import exact_finder_result

    root = Path(".")
    session_ui.apply_pending(root)
    cohort = selection.cached_cohort(root, "George-SCLC", "OS", False, ())
    if st.session_state.get("save_fixture"):
        data = cohort.for_samples(cohort.annotations.query("Subtype == 'A'").index)
        samples = data.expression.columns
        genes = data.expression.index[:4]
        selected = GeneSelection(exact_finder_result(genes, genes), data.expression.loc[genes])
        finder = SimpleNamespace(table=pd.DataFrame([{
            "Reference": data.cohort, "Method": "ANOVA F", "Ranking samples": len(samples),
        }]))
        axis = AxisSettings(CONSENSUS_NMF, 2, None, 2,
                            embedding_defaults(CONSENSUS_NMF, (len(samples), len(genes)), 2), {})
        labels = pd.DataFrame({"Cluster": ["S1"] * 4 + ["S2"] * 4}, index=samples[::-1])
        cluster_session.record(seed=74, z_clustering=True, z_heatmap=False, uploaded=False,
                               cluster_genes=False, samples=(samples, axis, labels), genes=(genes, None, None))
        session_ui.render_session(root, data, selected, "finder", {"filter: Subtype": ["A"]}, finder)
    else:
        session_ui.render_session(root, data=cohort)
        if "_restored_genes" in st.session_state:
            payload = st.session_state["_restored_genes"][0]
            kept = cohort.annotations.query("Subtype == 'A'").index
            genes = payload["genes"]
            revision = ("user", tuple(genes), tuple(kept), True, False)
            cluster_session.begin(revision, kept, genes, None, st.session_state["clustering_seed"])
            axis = AxisSettings(CONSENSUS_NMF, 2, None, 2,
                                embedding_defaults(CONSENSUS_NMF, (len(kept), len(genes)), 2), {})
            labels = cluster_session.assignments("samples", axis)
            st.session_state["pinned"] = labels["Samples"].tolist() if labels is not None else []


@pytest.fixture
def workspace(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    samples = [f"Case{i}" for i in range(10)]
    genes = [f"GENE{i}" for i in range(5)]
    cohort = CohortData(
        "George-SCLC",
        pd.DataFrame(np.arange(50.).reshape(5, 10), index=genes, columns=samples),
        pd.DataFrame({"Subtype": ["A"] * 8 + ["B"] * 2}, index=samples),
        pd.DataFrame({"Time": np.arange(1, 11), "Status": [0, 1] * 5}, index=samples),
        "OS", ("Subtype",), cache_token="v1",
    )
    env = SimpleNamespace(data=cohort)
    monkeypatch.setattr(selection, "cached_cohort", lambda *args: env.data)
    monkeypatch.setattr(session_ui, "cohort_revision", lambda *args: env.data.cache_token)

    source = AppTest.from_function(_app)
    source.session_state["save_fixture"] = True
    source.run()
    assert not source.exception
    assert source.download_button(key="save_session").label == "Save session"
    # Same deferred callable used by the download button and the results ZIP.
    env.download = source.session_state["_session_download"]
    env.raw = env.download()

    target = AppTest.from_function(_app)
    target.session_state["active_dataset"] = "previous"
    target.session_state["_statistics_session"] = "stale"
    target.session_state["_landing_animation_shown"] = True
    target.run()
    assert not target.exception
    assert not target.download_button
    env.app = target
    return env


def _upload(env, raw=None):
    app = env.app
    app.file_uploader[0].upload("session.json", env.raw if raw is None else raw, "application/json").run()
    assert not app.exception
    return app


def _change_data(env):
    changed = env.data.expression.copy()
    changed.iloc[0, 1] += 1
    env.data = replace(env.data, expression=changed, cache_token="v2")


def test_preview_is_read_only_until_restore_and_reuses_cached_work(workspace, monkeypatch):
    assert workspace.download() is workspace.raw
    calls = []
    preview = session_ui.preview

    def counted(*args):
        calls.append(True)
        return preview(*args)

    monkeypatch.setattr(session_ui, "preview", counted)
    app = _upload(workspace)
    app.run()
    assert calls == [True]
    assert app.session_state["active_dataset"] == "previous"
    assert app.session_state["_statistics_session"] == "stale"
    assert "_restored_genes" not in app.session_state
    restore = app.button(key="restore_session")
    assert restore.label == "Restore session"
    restore.click().run()
    assert not app.exception
    assert app.session_state["active_dataset"] == "George-SCLC"
    assert app.session_state["subtype:('George-SCLC', (), False):Subtype"] == ["A"]
    assert app.session_state["gene_source"] == "My list"
    assert app.session_state[TABS_KEY] == "Clustering"
    assert app.session_state["clustering_seed"] == 74
    assert app.session_state["z_score_toggle_heatmap_heatmap"] is False
    assert app.session_state["_restored_genes"][0]["genes"] == [f"GENE{i}" for i in range(4)]
    assert app.session_state["pinned"] == [f"Case{i}" for i in reversed(range(8))]
    assert "_statistics_session" not in app.session_state
    assert app.session_state["_landing_animation_shown"] is True
    assert not app.button
    assert app.file_uploader[0].value is None
    assert app.success


def test_replacing_preview_with_corrupt_file_leaves_work_untouched(workspace):
    app = _upload(workspace)
    assert app.button(key="restore_session")
    _upload(workspace, b'{"bad":')
    assert not app.button
    assert any("Could not load" in w.value for w in app.warning)
    assert "_session_preview" not in app.session_state
    assert app.session_state["active_dataset"] == "previous"
    assert app.session_state["_statistics_session"] == "stale"


def test_matrix_limit_applies_to_cached_confirmation_and_deferred_save(workspace, monkeypatch):
    from survsig_remastered import large_data

    app = _upload(workspace)
    # 8 selected samples and 4 genes. Simulate a tighter limit after preview.
    monkeypatch.setattr(large_data, "MAX_MATRIX_VALUES", 31)
    app.button(key="restore_session").click().run()
    assert not app.exception and not app.button and "_restored_genes" not in app.session_state
    assert app.session_state["_statistics_session"] == "stale"
    assert any("Could not restore" in message.value for message in app.warning)
    source = AppTest.from_function(_app)
    source.session_state["save_fixture"] = True
    source.run()
    assert not source.exception and not source.download_button
    assert "_session_download" not in source.session_state
    assert source.warning


def test_changed_data_needs_confirmation_and_never_reuses_assignments(workspace):
    _change_data(workspace)
    app = _upload(workspace)
    assert app.session_state["active_dataset"] == "previous"
    confirm = app.button(key="restore_session")
    assert confirm.label == "Recalculate with current data"
    confirm.click().run()
    assert not app.exception
    assert app.session_state["pinned"] == []
    assert app.session_state["clustering_seed"] == 74
    assert app.session_state["opt_dm"] == "NMF Clustering"
    assert any("discarded" in msg.value for msg in app.success)


def test_cohort_revision_changes_between_preview_and_confirmation(workspace):
    app = _upload(workspace)
    _change_data(workspace)
    app.button(key="restore_session").click().run()
    assert not app.exception
    assert app.session_state["active_dataset"] == "previous"
    assert app.session_state["_statistics_session"] == "stale"
    assert any("changed after preview" in w.value for w in app.warning)
    assert app.button(key="restore_session").label == "Recalculate with current data"


def test_expired_preview_rechecks_data_and_clearing_upload_cancels_restore(workspace, monkeypatch):
    app = _upload(workspace)
    assert app.button(key="restore_session").label == "Restore session"
    _change_data(workspace)
    expired = session_ui.monotonic() + session_ui.ML_CACHE_TTL_SECONDS + 1
    monkeypatch.setattr(session_ui, "monotonic", lambda: expired)
    app.run()
    assert not app.exception
    assert app.button(key="restore_session").label == "Recalculate with current data"
    app.file_uploader[0].clear().run()
    assert not app.exception
    assert "_session_preview" not in app.session_state
    assert not app.button
    assert app.session_state["_statistics_session"] == "stale"
