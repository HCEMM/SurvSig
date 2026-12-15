"""The page footer belongs to the app shell, including empty selections."""

from datetime import date
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered import analysis_tabs, selection


def test_footer_after_content_and_empty_selection(tmp_path, monkeypatch):
    assets = tmp_path / "assets"
    (assets / "source_data").mkdir(parents=True)
    (assets / "style_items").mkdir()
    for name in ("favicon.svg", "surv_sig_logo.svg"):
        (assets / "style_items" / name).write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1"/>'
        )
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("SURVSIG_WORK_DIR", str(tmp_path / "work"))
    monkeypatch.setenv("SURVSIG_LEGACY_ROOT", str(assets))
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(tmp_path / "numba"))
    cohort = SimpleNamespace(expression=pd.DataFrame(columns=["sample"]), cache_token="test")
    monkeypatch.setattr(selection, "render_cohort_selector", lambda root: (cohort, ()))
    monkeypatch.setattr(selection, "render_global_subtypes", lambda data, *args, **kwargs: data)
    monkeypatch.setattr(analysis_tabs, "render_analysis_tabs", lambda *args, **kwargs: None)
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=15)
    app.session_state["_landing_animation_shown"] = True
    for columns in (["sample"], []):
        cohort.expression = pd.DataFrame(columns=columns)
        app.run()
        assert not app.exception and not app.error
        bodies = [el.proto.body for el in app.get("html")]
        footer, = [body for body in bodies if '<footer class="ss-footer">' in body]
        assert f"© {date.today().year} SurvSig" in footer
        assert "Designed by Kolos Nemes" in footer
        assert 'href="https://www.hcemm.eu/cookies-privacy-policy/"' in footer
        assert ">Privacy</a>" in footer
        assert any('class="cookie-bar"' in body for body in bodies)
