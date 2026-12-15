import json
import sys
from base64 import b64decode
from types import SimpleNamespace

import pytest
from PIL import Image
from streamlit.components.v2.bidi_component.main import _make_trigger_id
from streamlit.testing.v1 import AppTest

from survsig_remastered import help_view
from survsig_remastered.results_export import SURVSIG_DOI


GUIDE_APP = """
import streamlit as st
from survsig_remastered.clustering_welcome import render_clustering_welcome
from survsig_remastered.help_view import HELP_LABEL, TABS_KEY, render_help

clustering, help_tab = st.tabs(["Clustering", HELP_LABEL], key=TABS_KEY, on_change="rerun")
if clustering.open:
    with clustering:
        render_clustering_welcome()
if help_tab.open:
    with help_tab:
        render_help()
"""


def _component(app, name):
    assert not app.exception
    component, = app.get("bidi_component")
    assert component.proto.component_name == "survsig_" + name
    assert not app.get("video")
    return component.proto


def _send_event(app, widget, event, value):
    state = app._tree.get_widget_states()
    state.widgets.add(
        id=_make_trigger_id(widget.id, "events"),
        json_trigger_value=json.dumps([{"event": event, "value": value}]),
    )
    app._run(widget_state=state)


def test_empty_view_has_only_public_shortcuts_no_screenshots_or_old_notices(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    app = AppTest.from_string(GUIDE_APP).run()
    welcome = _component(app, "welcome")
    assert "Explore SurvSig" in welcome.html_content
    assert not app.warning and not app.info and not app.image
    assert "Application Performance Optimization" not in welcome.html_content
    assert "main_fig" not in welcome.html_content
    assert 'Arial, "DejaVu Sans", sans-serif' in welcome.css_content
    assert "Times New Roman" not in welcome.css_content
    assert "Start NE50 demo" in welcome.html_content
    assert "Free to use" in welcome.html_content
    assert "No registration required" in welcome.html_content
    assert 'data-topic="demo"' not in welcome.html_content
    cards = json.loads(welcome.json)["cards"]
    assert set(cards) == {"single", "cluster", "statistics", "ssgsea", "handling", "finder", "ontology", "plots", "methods"}
    assert all(set(card) == {"title", "question", "color", "icon"} for card in cards.values())


def test_welcome_and_help_share_one_visible_publication_and_copy_action():
    app = AppTest.from_string(GUIDE_APP).run()
    welcome = _component(app, "welcome").html_content
    _send_event(app, _component(app, "welcome"), "topic", "methods")
    manual = _component(app, "manual").html_content
    citation = (help_view.GUIDE / "citation.html").read_text().format(doi=SURVSIG_DOI)
    for html in (welcome, manual):
        assert html.count(citation) == 1
        assert html.count("Copy citation") == 1
        assert f'href="https://doi.org/{SURVSIG_DOI}"' in html
        assert "Nemes K, et al." in html
        assert "2025;27:2574–2583" in html
    assert manual.index(citation) < manual.index('id="chapters"')
    assert welcome.index(citation) < welcome.index('id="resources"')


@pytest.mark.parametrize("finder", [False, True])
def test_welcome_starts_sidebar_demo_without_changing_tabs_or_filters(finder):
    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.clustering_welcome import render_clustering_welcome
from survsig_remastered.help_view import HELP_LABEL, TABS_KEY
from survsig_remastered.selection import render_gene_source
clustering, help_tab = st.tabs(["Clustering", HELP_LABEL], key=TABS_KEY, on_change="rerun")
cohort = st.sidebar.selectbox("Dataset", ["George-SCLC", "Jiang-LCNEC"])
subset = st.sidebar.multiselect("Subtype", ["A", "B"])
source = render_gene_source()
if clustering.open and source != "demo":
    render_clustering_welcome()
st.text(source)
""").run()
    app.selectbox[0].select("Jiang-LCNEC")
    app.multiselect[0].select("A")
    app.segmented_control(key="gene_source").set_value("Finder" if finder else "My list").run()
    _send_event(app, _component(app, "welcome"), "demo", True)
    assert not app.exception and not app.get("bidi_component")
    assert app.session_state[help_view.TABS_KEY] == "Clustering"
    assert app.text[0].value == "demo"
    assert app.segmented_control(key="gene_source").value == "Demo"
    assert app.selectbox[0].value == "Jiang-LCNEC"
    assert app.multiselect[0].value == ["A"]
    app.segmented_control(key="gene_source").set_value("My list").run()
    _component(app, "welcome")
    assert app.text[0].value == "manual"


def test_topic_request_is_one_shot_and_does_not_change_analysis(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    app = AppTest.from_string(GUIDE_APP)
    app.session_state["result_scope"] = ("George-SCLC", "OS")
    app.session_state["_finder_applied"] = ("TP53",)
    app.run()
    for name in ("finder", "single", "statistics"):
        _send_event(app, _component(app, "welcome"), "topic", name)
        manual = _component(app, "manual")
        assert app.session_state[help_view.TABS_KEY] == help_view.HELP_LABEL
        assert 'Arial, "DejaVu Sans", sans-serif' in manual.css_content
        assert "Times New Roman" not in manual.css_content
        payload = json.loads(manual.json)
        assert payload["topic"] == name
        assert payload["photo"]["name"] == name
        assert manual.json.count("data:image/") == 1
        assert app.session_state["result_scope"] == ("George-SCLC", "OS")
        assert app.session_state["_finder_applied"] == ("TP53",)
        app.session_state[help_view.TABS_KEY] = "Clustering"
        app.run()

    app.session_state[help_view.TABS_KEY] = help_view.HELP_LABEL
    app.run()
    manual = _component(app, "manual")
    assert json.loads(manual.json)["topic"] == "demo"
    _send_event(app, manual, "image", "sources")
    photo = json.loads(_component(app, "manual").json)["photo"]
    assert photo["name"] == "sources"
    assert b64decode(photo["url"].split(",")[1]) == (help_view.GUIDE / "images/sources.jpg").read_bytes()


def test_searchable_help_covers_elbow_controls_in_each_analysis():
    from survsig_remastered import elbow, finder_core

    chapters = help_view.topics()
    for topic in ("finder", "ssgsea", "single"):
        entries = [section for section in chapters[topic]["sections"]
                   if "elbow" in section["keywords"].lower()]
        steps = " ".join(step for section in entries for step in section["steps"])
        controls = ((finder_core.ELBOW, "Use suggested K", "Apply Finder settings") if topic == "finder"
                    else (elbow.ELBOW, elbow.LOWER, elbow.UPPER, elbow.BOTH, "Apply grouping"))
        for control in controls:
            assert f"**{control}**" in steps, (topic, control)


def test_every_guide_has_an_illustration_within_the_captured_screen():
    frames = json.loads((help_view.GUIDE / "frames.json").read_text())
    sections = [section for topic in help_view.topics().values() for section in topic["sections"]]
    assert len(sections) == len(frames)
    assert {section["image"] for section in sections} == set(frames)
    for section in sections:
        assert section["steps"] and section["caption"] and section["note"]
        name = section["image"]
        with Image.open(help_view.GUIDE / f"images/{name}.jpg") as image:
            assert image.size == (1280, 720)
            top, bottom, *horizontal = frames[name]
            left, width = horizontal or (388, 828)
            assert 0 <= top < bottom <= image.height
            assert 0 <= left < left + width <= image.width
            image.verify()
        if comparison := section.get("comparison"):
            assert comparison["image"] in frames
            top, bottom, left, width = comparison["crop"]
            assert 0 <= top < bottom <= 720 and 0 <= left < left + width <= 1280


@pytest.mark.parametrize("value", ["not-a-topic", "../topics", None, ["single"]])
def test_untrusted_event_cannot_navigate_or_load_an_arbitrary_file(value):
    app = AppTest.from_string(GUIDE_APP).run()
    _send_event(app, _component(app, "welcome"), "topic", value)
    _component(app, "welcome")
    assert help_view._photo(value, {"demo": [1, 2]}) is None


def test_missing_image_preserves_the_guide_text(tmp_path, monkeypatch):
    monkeypatch.setattr(help_view, "GUIDE", tmp_path)
    assert help_view._photo("demo", {"demo": [1, 2]}) == {"name": "demo", "url": None}


def test_illustration_reuses_encoded_data_only_for_unchanged_public_files(tmp_path, monkeypatch):
    monkeypatch.setattr(help_view, "GUIDE", tmp_path)
    frames = {"demo": [1, 2]}
    folder = tmp_path / "images"
    folder.mkdir()
    path = folder / "demo.jpg"
    path.write_bytes(b"first")
    one = help_view._photo("demo", frames)["url"]
    assert help_view._photo("demo", frames)["url"] is one
    assert help_view._photo("demo", {}) is None
    path.write_bytes(b"updated")
    assert b64decode(help_view._photo("demo", frames)["url"].split(",")[1]) == b"updated"


@pytest.mark.parametrize("source", ["manual", "finder", "demo"])
def test_welcome_depends_on_genes_not_sample_count(source, monkeypatch, tmp_path):
    import pandas as pd

    from survsig_remastered import analysis_tabs

    selection = SimpleNamespace(selected=None, groups=None)
    monkeypatch.setitem(sys.modules, "Scripts.user_interaction", SimpleNamespace(
        get_session_id=lambda: "test", naming=lambda _: [str(tmp_path / str(i)) for i in range(66)]
    ))
    monkeypatch.setattr(analysis_tabs, "legacy_views", lambda data: None)
    monkeypatch.setattr(analysis_tabs, "_gene_selection", lambda *args, **kwargs: selection)
    monkeypatch.setattr(analysis_tabs, "_discard_stale_clustering_outputs", lambda *args, **kwargs: None)
    monkeypatch.setattr(analysis_tabs, "render_overview", lambda *args, **kwargs: None)
    monkeypatch.setattr(analysis_tabs, "render_result_download", lambda *args, **kwargs: None)
    app = AppTest.from_string("""
from pathlib import Path
from types import SimpleNamespace
import pandas as pd
import streamlit as st
from survsig_remastered.analysis_tabs import render_analysis_tabs
names = ("Clustering", "Genes Handling")
tabs = dict(zip(names, st.tabs(names, key="test_tabs", on_change="rerun")))
data = SimpleNamespace(cohort="test", expression=pd.DataFrame(columns=["s1"]), cache_token="test")
render_analysis_tabs(tabs, data, Path.cwd(), st.session_state.source)
""")
    app.session_state["source"] = source
    app.run()
    assert json.loads(_component(app, "welcome").json)["demoActive"] == (source == "demo")
    assert any("Apply a nonempty selection" in message.value for message in app.info) == (source == "finder")

    selection.selected = pd.DataFrame([[2.0]], index=["TP53"], columns=["s1"])
    app.run()
    assert not app.exception
    assert not app.get("bidi_component")
    assert "at least 8 samples" in app.warning[0].value

    selection.selected = selection.selected.iloc[:0]
    app.run()
    _component(app, "welcome")
    app.session_state["test_tabs"] = "Genes Handling"
    app.run()
    assert not app.exception
    assert not app.get("bidi_component")
