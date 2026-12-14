"""Large selections get one advisory before analysis, without changing the selection."""

from pathlib import Path

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import large_data


@pytest.mark.parametrize("samples,genes", [
    (0, 3_000), (2_000, 1_000), (10_206, 1), (10_205, 735), (1, 3_001),
])
def test_no_advisory_for_small_empty_or_blocked_selections(samples, genes, monkeypatch):
    monkeypatch.delenv(large_data.LIMIT_ENV, raising=False)
    assert large_data.workload_notice(samples, genes) is None


@pytest.mark.parametrize("samples,genes,counts", [
    (2_001, 0, ("2,001 samples",)),
    (2_000, 1_001, ("1,001 genes",)),
    (5_000, 1_500, ("5,000 samples", "1,500 genes")),
    (10_205, 734, ("10,205 samples",)),
])
def test_advisory_identifies_large_dimensions(samples, genes, counts, monkeypatch):
    monkeypatch.delenv(large_data.LIMIT_ENV, raising=False)
    notice = large_data.workload_notice(samples, genes)
    assert "may take longer" in notice.lower()
    assert notice.count("**") == 2 * len(counts)
    for count in counts:
        assert f"**{count}**" in notice


def test_notice_follows_active_tab_filter_and_mapped_list(tmp_path, monkeypatch):
    from survsig_remastered import analysis_clustering, selection, ui
    from survsig_remastered.cohort import CohortData

    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv(large_data.LIMIT_ENV, raising=False)
    monkeypatch.setenv("SURVSIG_WORK_DIR", str(tmp_path))
    monkeypatch.setenv("SURVSIG_LEGACY_ROOT", str(tmp_path / "assets"))
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(tmp_path / "numba"))
    (tmp_path / "assets/style_items").mkdir(parents=True)
    source = tmp_path / "assets/source_data"
    source.mkdir()
    (source / "approved_symbols_sep.txt").write_text("approved_symbol\nTP53\nASCL1\nRB1\n")
    monkeypatch.setattr(ui, "render_shell", lambda: None)
    monkeypatch.setattr(large_data, "WARN_SAMPLES", 8)
    monkeypatch.setattr(large_data, "WARN_GENES", 2)
    samples = pd.Index([f"S{i}" for i in range(9)])
    cohort = CohortData(
        "George-SCLC", pd.DataFrame(1.0, index=["TP53", "ASCL1", "RB1"], columns=samples),
        pd.DataFrame({"Subtype": ["A"] * 8 + ["B"]}, index=samples),
        pd.DataFrame({"Time": [5], "Status": [1]}, index=samples[:1]), "OS", ("Subtype",),
    )
    monkeypatch.setattr(selection, "render_cohort_selector", lambda root: (cohort, (cohort.cohort, (), False)))
    monkeypatch.setattr(analysis_clustering, "render_clustering",
                        lambda *args, **kwargs: analysis_clustering.ClusterResults())
    app = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=15)
    app.session_state["_landing_animation_shown"] = True

    def check(view, n, genes):
        assert not app.exception and not app.error
        notice = large_data.workload_notice(n, genes)
        expected = [notice] if notice else []
        assert [w.value for w in app.warning] == expected
        tab = next(t for t in app.tabs if t.label == view)
        if notice:
            assert tab[0].type == "warning" and tab[0].value == notice

    app.run()
    check("Clustering", 9, 0)
    app.selectbox(key="compact_navigation").select("Genes Handling").run()
    app.text_area(key="gl_maker_feature").set_value("TP53 ASCL1 RB1").run()
    check("Genes Handling", 9, 3)
    with monkeypatch.context() as limits:
        limits.setattr(large_data, "MAX_MATRIX_VALUES", 26)
        app.run()
        assert not app.exception and not app.warning
        assert any("at most 2 genes" in e.value for e in app.error)
    app.run()
    check("Genes Handling", 9, 3)
    app.selectbox(key="compact_navigation").select("Help").run()
    assert not app.exception and not app.warning
    app.selectbox(key="compact_navigation").select("ssGSEA").run()
    check("ssGSEA", 9, 3)
    next(field for field in app.multiselect if field.label == "Subtype").select("A").run()
    check("ssGSEA", 8, 3)
    app.text_area(key="sidebar_gene_text").set_value("TP53 ASCL1 TP53").run()
    check("ssGSEA", 8, 2)
