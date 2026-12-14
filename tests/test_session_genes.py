"""Resolved gene lists can be resumed without a raw upload or a Finder fit."""

import json

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.gene_input import GeneSelection
from survsig_remastered.gene_mapping import exact_finder_result, map_input
from survsig_remastered.session_genes import capture, restore, save_issue, validate


@pytest.fixture
def genes(tmp_path, monkeypatch):
    source = tmp_path / "source_data"
    source.mkdir()
    (source / "approved_symbols_sep.txt").write_text(
        "approved_symbol,previous_symbol_1\nASCL1,\nCCN1,CYR61\nRB1,\n"
    )
    monkeypatch.chdir(tmp_path)
    return pd.DataFrame({"S1": [0.2, 0.4], "S2": [float("nan"), 1.0]}, index=["CCN1", "ASCL1"])


def _saved(genes, source="upload"):
    settings = groups = None
    if source == "finder":
        mapping = exact_finder_result(genes.index, genes.index)
        settings = pd.DataFrame([{
            "Method": "ANOVA F · continuous", "Clinical detail": "NAPY", "Ranking samples": 81,
            "Reference": "George-SCLC", "Run": "private",
        }])
    elif source == "manual":
        mapping = map_input(None, "ascl1 cyr61 CCN1 RB1 UNKNOWN", genes.index)
    else:
        rows = pd.DataFrame({"Gene": ["ascl1", "cyr61", "CCN1", "RB1", "UNKNOWN"],
                             "Cluster": ["01", "Non-NE genes", "NON-NE GENES", "02", "03"]})
        mapping = map_input(rows, "", genes.index, cluster_field="Cluster",
                            slot="demo" if source == "demo" else "active")
        groups = pd.Series(mapping.clusters)
    selection = GeneSelection(mapping, genes, groups)
    assert save_issue(selection, settings) is None
    payload = capture(selection, "manual" if source == "upload" else source, settings)
    return json.loads(json.dumps(payload))


def _app():
    from types import SimpleNamespace

    import streamlit as st

    from survsig_remastered.gene_input import select_input
    from survsig_remastered.session_genes import capture, restore, restored_selection
    from survsig_remastered.statistics_session import finder_outcome

    state = st.session_state
    data = SimpleNamespace(cache_token="test", expression=state.expression, cohort="George-SCLC")
    paths = {k: k for k in ("uploaded_gene_clusters", "not_dataset_genes", "corrected_genes", "not_dictionary_genes")}
    exports = {}
    if "payload" in state:
        restore(state.pop("payload"))
    if state.get("_restored_genes"):
        selected = restored_selection(data, paths, exports, visible=True)
        if selected is None:
            state.active = None
            return
    else:
        selected = select_input(data, paths, exports, slot="active", visible=True)
    settings = exports.get("finder_settings.csv")
    state.outcome = finder_outcome(exports, data)
    state.report = selected.measured_report()
    state.active = selected.selected
    state.saved = capture(selected, "manual", None if settings is None else settings.table)


def _load(genes, payload):
    app = AppTest.from_function(_app, default_timeout=15)
    app.session_state.expression = genes
    app.session_state.payload = payload
    app.session_state.gl_maker_feature = app.session_state.sidebar_gene_text = "RB1"
    app.run()
    assert not app.exception
    return app


@pytest.mark.parametrize("source", ["upload", "manual", "finder", "demo"])
def test_load_and_resave_preserves_only_active_genes_and_provenance(genes, source):
    payload = _saved(genes, source)
    assert payload["source"] == source
    assert payload["genes"] == ["CCN1", "ASCL1"]
    assert not any(word in json.dumps(payload) for word in ("RB1", "UNKNOWN", "private", "S2"))
    app = _load(genes, payload)
    state = app.session_state
    assert state.saved == payload
    pd.testing.assert_frame_equal(state.active, genes)
    assert state.outcome == ("NAPY" if source == "finder" else "")
    if source != "finder":
        assert state.report.Input.tolist() == ["ascl1", "cyr61", "CCN1"]
        assert state.report.Mapping.tolist() == ["Exact", "Corrected", "Exact"]
        assert state.report.Status.tolist() == ["Selected", "Selected", "Duplicate"]
    if source in ("upload", "demo"):
        assert payload["groups"] == {"ASCL1": "01", "CCN1": "NON-NE GENES"}
        assert state.report["Original cluster"].tolist() == ["01", "Non-NE genes", "NON-NE GENES"]


def test_changed_cohort_warns_and_exports_only_measured_genes(genes):
    app = _load(genes.loc[["ASCL1"]], _saved(genes))
    assert "unavailable" in app.warning[0].value
    assert app.session_state.saved["groups"] == {"ASCL1": "01"}
    assert app.session_state.saved["genes"] == ["ASCL1"]
    assert "No measured expression" in app.session_state.report.Status.tolist()


def test_restored_list_pauses_and_recovers_intact_after_filter_change(genes):
    small = pd.DataFrame(1.0, index=[f"G{i}" for i in range(751)], columns=genes.columns)
    payload = _saved(small, "finder")
    app = _load(small, payload)
    app.session_state.expression = pd.DataFrame(columns=range(10000))
    app.run()
    assert not app.exception and app.session_state.active is None
    assert any("750" in w.value for w in app.sidebar.warning)
    assert app.button(key="session_genes_edit") and app.button(key="session_genes_clear")
    assert app.session_state["_restored_genes"][0] == payload
    app.session_state.expression = small
    app.run()
    assert not app.exception and not app.warning
    pd.testing.assert_frame_equal(app.session_state.active, small)


@pytest.mark.parametrize("edit", [True, False])
def test_release_frozen_list_drops_labels_and_stale_input(genes, edit):
    app = _load(genes, _saved(genes))
    app.button(key="session_genes_edit" if edit else "session_genes_clear").click().run()
    assert not app.exception
    assert "_restored_genes" not in app.session_state
    if edit:
        assert app.text_area(key="sidebar_gene_text").value == "CCN1\nASCL1"
        assert app.text_area(key="gl_maker_feature").value == "CCN1\nASCL1"
        assert app.session_state.saved["source"] == "manual"
        assert app.session_state.saved["groups"] == {}
    else:
        assert app.session_state.saved is None


@pytest.mark.parametrize("field,value", [
    ("source", "active"), ("genes", ["CCN1", "CCN1"]), ("genes", ["CCN1", "=2+3"]),
    ("mapping", []), ("groups", {"ASCL1": "01"}), ("groups", {"ASCL1": "[link](x)", "CCN1": "01"}),
    ("groups", {"ASCL1": "=2+3", "CCN1": "01"}), ("extra", True),
])
def test_bad_input_rejected_before_restore(genes, field, value):
    payload = _saved(genes)
    with pytest.raises(ValueError):
        restore({**payload, field: value})


def test_missing_finder_provenance_and_invalid_mapping(genes):
    payload = _saved(genes, "finder")
    payload["finder"]["Ranking samples"] = True
    with pytest.raises(ValueError):
        validate(payload)
    payload = _saved(genes)
    payload["mapping"][1][0] = -1
    with pytest.raises(ValueError):
        validate(payload)


def test_preflight_names_and_finder_provenance(genes):
    rows = pd.DataFrame({"Gene": genes.index, "Cluster": ["01", "=1+2"]})
    mapping = map_input(rows, "", genes.index, cluster_field="Cluster")
    assert "cluster labels" in save_issue(GeneSelection(mapping, genes, pd.Series(mapping.clusters)))
    finder = exact_finder_result(genes.index, genes.index)
    assert "Finder settings" in save_issue(GeneSelection(finder, genes))
