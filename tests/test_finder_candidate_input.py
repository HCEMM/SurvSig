"""Finder candidate input is independent of the final analysis gene budget."""

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import gene_import, gene_mapping, large_data


@pytest.fixture
def catalogue(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    path = tmp_path / "source_data" / "approved_symbols_sep.txt"
    path.parent.mkdir()
    path.write_text("approved_symbol,alias_symbol_1\nG1,FIRST\n")
    return pd.Index([f"G{i}" for i in range(10_000)])


def _candidate_app():
    from types import SimpleNamespace

    import streamlit as st

    from survsig_remastered.gene_input import select_input

    if not st.toggle("Open Finder", value=True, key="opened"):
        return
    data = SimpleNamespace(cache_token="test", expression=st.session_state.matrix)
    with st.expander("Candidate genes", expanded=True):
        result = select_input(data, {"uploaded_gene_clusters": "upload.csv"}, {},
                              slot="finder-candidates", visible=True)
    st.session_state.selected = result.selected
    st.session_state.mapping = result.measured_report()


def _app(index):
    app = AppTest.from_function(_candidate_app, default_timeout=20)
    app.session_state.matrix = pd.DataFrame(np.arange(len(index) * 9).reshape(-1, 9), index=index)
    return app.run()


@pytest.mark.parametrize("source", ["upload", "paste"])
def test_finder_accepts_ten_thousand_candidates_and_keeps_cohort_order(catalogue, source):
    app = _app(catalogue)
    names = "\n".join(reversed(catalogue))
    if source == "upload":
        app.file_uploader(key="maker_uploader").upload(
            "candidates.csv", ("Gene\n" + names).encode(), "text/csv",
        ).run()
    else:
        app.text_area(key="finder_pasted").set_value(names).run()
    assert not app.exception and not app.error
    pd.testing.assert_frame_equal(app.session_state.selected, app.session_state.matrix)
    assert app.session_state.mapping.Status.eq("Selected").all()
    assert not app.sidebar.file_uploader
    with pytest.raises(ValueError, match="3,000"):
        gene_mapping.map_input(None, names, catalogue, slot="active")


def test_candidates_are_local_retained_and_clearable(catalogue, monkeypatch):
    monkeypatch.setattr(large_data, "MAX_MATRIX_VALUES", 9)
    app = _app(catalogue[:4])
    assert len(app.main.file_uploader) == 1 and not app.sidebar.file_uploader
    app.session_state["gl_maker_feature"] = "G3"
    app.file_uploader(key="maker_uploader").upload(
        "candidates.csv", b"Gene,Other\nFIRST,G3\nG2,G3\n", "text/csv",
    ).run()
    app.text_area(key="finder_pasted").set_value("G0 G1").run()
    assert not app.exception and not app.error
    assert app.session_state.mapping.Status.tolist() == ["Selected", "Selected", "Selected", "Duplicate"]
    assert app.session_state.selected.index.tolist() == ["G0", "G1", "G2"]
    saved = app.session_state["_choices:finder-candidates"]
    app.toggle(key="opened").set_value(False).run()
    assert not app.file_uploader
    app.toggle(key="opened").set_value(True).run()
    assert not app.exception and not app.error
    assert app.session_state["_choices:finder-candidates"] == saved
    assert app.session_state.selected.index.tolist() == ["G0", "G1", "G2"]
    assert _app(catalogue[:4]).session_state.selected is None
    next(b for b in app.button if b.label == "Clear candidates").click().run()
    assert not app.exception and not app.error and app.session_state.selected is None
    assert app.session_state["gl_maker_feature"] == "G3"
    assert "gene-import:finder-candidates:source" not in app.session_state


def test_candidate_input_keeps_the_shared_entry_safety_limit(catalogue, monkeypatch):
    monkeypatch.setattr(gene_import, "MAX_GENE_ENTRIES", 4)
    upload = pd.DataFrame({"Gene": ["G0", "G1"]})
    with pytest.raises(ValueError, match="4 gene entries"):
        gene_mapping.map_input(upload, "G0 G1 G2", catalogue, slot="finder-candidates")
