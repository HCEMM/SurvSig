from types import SimpleNamespace

import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered import cohort_references as refs, selection, tcga
from survsig_remastered.lung import LUNG_COHORTS


def _selector():
    from pathlib import Path
    from survsig_remastered.selection import render_cohort_selector

    render_cohort_selector(Path("."))


def test_each_dataset_has_the_same_reference_in_help_and_the_sidebar(monkeypatch):
    assert set(refs.STUDIES) == set(LUNG_COHORTS) | {"TCGA"}
    assert len({ref.doi for ref in refs.STUDIES.values()}) == len(refs.STUDIES)
    assert refs.STUDIES["Anish-SCLC"].doi == "10.1038/s41467-022-29517-9"
    assert refs.STUDIES["Liu-SCLC"].citation.endswith("(2024)")
    assert "Sci Transl Med" in refs.STUDIES["Rousseaux-Mixed(non-NE)"].citation
    pages = {row["name"]: row for row in refs.guide_references()}
    monkeypatch.setattr(selection, "cached_cohort", lambda *args: SimpleNamespace(expression=pd.DataFrame()))
    app = AppTest.from_function(_selector).run()
    assert "eight lung datasets" in app.selectbox(key="active_collection").help
    for name in LUNG_COHORTS:
        app.selectbox(key="active_dataset").select(name).run()
        assert not app.exception
        info = app.selectbox(key="active_dataset").help
        study = refs.STUDIES[name]
        assert study.summary in info and study.url in info
        assert any(study.url in caption.value for caption in app.sidebar.caption)
        assert pages[name]["url"] == study.url
        assert pages[name]["description"] == study.summary


def test_tcga_has_separate_project_data_and_endpoint_references(monkeypatch):
    monkeypatch.setattr(selection, "cached_cohort", lambda *args: SimpleNamespace(expression=pd.DataFrame()))
    monkeypatch.setattr(selection, "available_tcga_types", lambda _: ("LUAD", "LUSC"))
    monkeypatch.setattr(tcga, "tcga_available_endpoints", lambda _: ("OS", "PFI"))
    monkeypatch.setattr(tcga, "tcga_with_endpoint", lambda data, _: data)
    app = AppTest.from_function(_selector).run()
    app.selectbox(key="active_collection").select("TCGA").run()
    assert not app.exception
    assert refs.ABBREVIATIONS in app.selectbox(key="tcga_tumor_type").help
    assert app.multiselect(key="tcga_loaded_types:PanCancer").value == []
    assert not any(widget.key == "tcga_endpoint" for widget in app.selectbox)
    app.multiselect(key="tcga_loaded_types:PanCancer").select("LUAD").run()
    assert not app.exception
    assert refs.CDR.url in app.selectbox(key="tcga_endpoint").help
    assert all(url in app.sidebar.caption[0].value for url in (refs.STUDIES["TCGA"].url, refs.GDC, refs.CDR.url))
