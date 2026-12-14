"""Shared result headings, compact summaries and deferred CSV/score rendering."""

from streamlit.testing.v1 import AppTest


def _handling():
    import pandas as pd
    import streamlit as st

    from survsig_remastered.analysis_clustering import ClusterResults
    from survsig_remastered.gene_input import GeneSelection
    from survsig_remastered.gene_mapping import exact_finder_result
    from survsig_remastered.gene_overview import render_overview

    matrix = pd.DataFrame({"S": [1.0, 2.0]}, index=["TP53", "ASCL1"])
    selection = None
    if st.session_state.loaded:
        selection = GeneSelection(exact_finder_result(matrix.index, matrix.index), matrix)
    render_overview(selection, ClusterResults(), matrix.columns, {}, header=st.container(), context="**Example**")


def test_handling_shows_current_context_without_genes_and_marks_unprepared_count():
    app = AppTest.from_function(_handling, default_timeout=10)
    app.session_state.loaded = False
    app.run()
    assert not app.exception and app.title[0].value == "Genes Handling" and app.caption[0].value == "**Example**"
    assert not app.metric and not app.get("popover")
    app.session_state.loaded = True
    app.run()
    assert not app.exception
    assert [metric.value for metric in app.metric] == ["2", "2", "2", "–", "0"]
    assert "Download tables" in [p.proto.popover.label for p in app.get("popover")]
    assert not app.download_button
    app.session_state.handling_tables = True
    app.run()
    assert [button.label for button in app.download_button] == [
        "Selected gene list", "Full mapping report", "Processing summary",
    ]


def _score_table():
    import pandas as pd

    from survsig_remastered.ssgsea import _score_table

    frame = pd.DataFrame({"A": [1., 2.]})
    frame.attrs["matched_genes"] = {"A": 5}
    _score_table(frame)


def test_score_table_is_created_only_on_demand():
    app = AppTest.from_function(_score_table, default_timeout=10).run()
    assert not app.exception
    assert not app.dataframe and not app.get("download_button")
    app.session_state.ssgsea_score_table = True
    app.run()
    assert not app.exception and len(app.dataframe) == 1
    assert len(app.get("download_button")) == 1
