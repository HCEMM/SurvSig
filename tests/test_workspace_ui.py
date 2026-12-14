"""Navigation, static assets and tab-local rendering for the SurvSig shell."""
from pathlib import Path

import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest


def test_compact_picker_follows_desktop_tabs_and_guide_shortcuts():
    app = AppTest.from_string("""
import streamlit as st
from app import _navigation
from survsig_remastered.help_view import request_topic

tabs = _navigation()
st.text(next(name for name, tab in tabs.items() if tab.open))
st.button("Open guide", on_click=request_topic, args=("cluster",))
""").run()

    assert app.text[0].value == "Clustering"
    app.selectbox(key="compact_navigation").select("Single Gene").run()
    assert app.text[0].value == "Single Gene"
    app.session_state["main_analysis_tabs"] = "Genes Handling"
    app.run()
    assert app.selectbox(key="compact_navigation").value == "Genes Handling"
    app.button[0].click().run()
    assert app.selectbox(key="compact_navigation").value == app.text[0].value == "Help"
    assert not app.exception


def test_choosing_finder_opens_its_tab_once_and_syncs_the_compact_picker():
    app = AppTest.from_string("""
import streamlit as st
from app import _navigation
from survsig_remastered.selection import render_gene_source, start_demo

tabs = _navigation()
st.text(next(name for name, tab in tabs.items() if tab.open))
st.text(render_gene_source())
st.button("Start NE50 demo", on_click=start_demo)
""").run()

    def check(view, source):
        assert not app.exception
        assert app.text[0].value == app.selectbox(key="compact_navigation").value == view
        assert app.text[1].value == source

    check("Clustering", "manual")
    app.segmented_control(key="gene_source").set_value("Finder").run()
    check("Gene Set Finder", "finder")
    app.selectbox(key="compact_navigation").select("Single Gene").run()
    app.run()
    check("Single Gene", "finder")
    app.segmented_control(key="gene_source").set_value("My list").run()
    check("Single Gene", "manual")
    app.segmented_control(key="gene_source").set_value("Demo").run()
    check("Single Gene", "demo")
    app.segmented_control(key="gene_source").set_value("Finder").run()
    check("Gene Set Finder", "finder")
    app.selectbox(key="compact_navigation").select("Clustering").run()
    app.button[0].click().run()
    check("Clustering", "demo")


def test_only_unchanged_ui_sources_reuse_the_text_cache(tmp_path, monkeypatch):
    from survsig_remastered.ui import bundled_text

    path = tmp_path / "guide.css"
    path.write_text("first theme")
    calls = []
    read = Path.read_text

    def track(file, *args, **kwargs):
        calls.append(file)
        return read(file, *args, **kwargs)

    monkeypatch.setattr(Path, "read_text", track)
    assert bundled_text(path) == bundled_text(path) == "first theme"
    assert calls == [path]
    replacement = tmp_path / "replace.css"
    replacement.write_text("other theme")
    replacement.replace(path)
    assert bundled_text(path) == "other theme"
    assert calls == [path, path]


def test_hidden_clustering_retains_correlation_table_without_building_figures(monkeypatch):
    from survsig_remastered import analysis_clustering as cluster

    def unexpected(*args, **kwargs):
        raise AssertionError("an inactive tab constructed a figure")

    monkeypatch.setattr(cluster, "_plot_panel", unexpected)
    labels = pd.Series(["S1", "S2"], index=["a", "b"])
    palette = {"S1": "#009ee2", "S2": "#ff3131"}
    tables = {}
    for method in ("UMAP", "Correlation"):
        cluster._show_side_plot(
            np.ones((2, 2)), method, 2, labels, labels.index, gene=False, paired=False,
            panels=(), palette=palette, paths={"sample_correlation_colors": "colors.csv"},
            user_id="test", exports=tables, matrix_revision=(), grouping="K-means", active=False,
        )
        if method == "UMAP":
            assert not tables
    pd.testing.assert_frame_equal(tables["colors.csv"].table, cluster._correlation_colors(palette))
