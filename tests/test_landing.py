import json
import sys
from pathlib import Path
from types import SimpleNamespace

import streamlit as st
from streamlit.components.v2.bidi_component.main import _make_trigger_id
from streamlit.testing.v1 import AppTest

from survsig_remastered import help_view, selection


def test_app_loads_main_ui_after_landing_completion(tmp_path, monkeypatch):
    legacy = tmp_path / "legacy"
    for folder in ("source_data", "style_items"):
        (legacy / folder).mkdir(parents=True)
    for asset in ("favicon.svg", "surv_sig_logo.svg"):
        (legacy / "style_items" / asset).write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1"/>'
        )
    monkeypatch.syspath_prepend(str(legacy))
    monkeypatch.chdir(Path.cwd())
    monkeypatch.setenv("SURVSIG_WORK_DIR", str(tmp_path / "runtime"))
    monkeypatch.setenv("SURVSIG_LEGACY_ROOT", str(legacy))
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(tmp_path / "numba"))

    calls = []

    def select_cohort(_root):
        calls.append("cohort")
        return None, ()

    monkeypatch.setattr(selection, "render_cohort_selector", select_cohort)
    monkeypatch.setattr(selection, "render_gene_source", lambda: "manual")
    monkeypatch.setattr(help_view, "render_help", lambda: calls.append("help"))
    monkeypatch.setitem(sys.modules, "Scripts.style", SimpleNamespace(
        landing_animation=lambda: st.markdown('<div class="intro-overlay">Logo</div>', unsafe_allow_html=True),
        style=lambda: calls.append("style"),
    ))
    monkeypatch.setitem(sys.modules, "Scripts.cookies", SimpleNamespace(
        display_cookie_banner=lambda: calls.append("cookies"),
    ))

    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py")).run()
    assert not app.exception
    assert not calls
    assert not app.tabs
    overlay, = (item.value for item in app.markdown if 'class="intro-overlay"' in item.value)
    assert 'aria-label="SurvSig"' in overlay and 'viewBox="0 -4 777.13 181"' in overlay
    assert "<svg" in overlay and 'class="shine"' in overlay
    animation = app.get("bidi_component")[0].proto.js_content
    styles = "".join(element.proto.body for element in app.get("html"))
    assert "stamp" not in (overlay + styles + animation).lower()
    assert "REMASTERED" not in overlay + animation
    assert 'event.animationName === "shine"' in animation
    assert 'overlay.dataset.landingPhase = "fade"' in animation
    assert 'animation: fadeOut' in styles

    app.run()
    assert not calls
    assert not app.tabs

    intro, = app.get("bidi_component")
    states = app._tree.get_widget_states()
    states.widgets.add(
        id=_make_trigger_id(intro.proto.id, "events"),
        json_trigger_value=json.dumps([{"event": "finished", "value": True}]),
    )
    app._run(widget_state=states)
    assert not app.exception
    assert calls == ["cohort"]
    assert any("survsig-navy" in element.proto.body for element in app.get("html"))
    assert any("Privacy Policy" in element.proto.body for element in app.get("html"))
    expected_tabs = ["Clustering", "Statistics", "ssGSEA", "Single Gene", "Ontology", "Genes Handling", "Gene Set Finder", "Help"]
    assert [tab.label for tab in app.tabs] == expected_tabs
    assert not app.get("bidi_component")

    app.run()
    assert [tab.label for tab in app.tabs] == expected_tabs
    assert not any('class="intro-overlay"' in item.value for item in app.markdown)
    assert "help" not in calls

    # Even if the cohort is unavailable, the selected Help tab still works.
    app.session_state[help_view.TABS_KEY] = help_view.HELP_LABEL
    app.run()
    assert not app.exception
    assert calls.count("help") == 1
