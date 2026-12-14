"""Release invariants independent of browser, machine paths or real cohort data."""
from dataclasses import replace
from io import BytesIO
import os
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock
from zipfile import ZipFile

import numpy as np
import pandas as pd

from survsig_remastered import cluster_survival_summary, filtered_cohort, session_artifacts
from survsig_remastered.cohort import CohortData, select_subtypes
from survsig_remastered.results_export import DeferredCsvResult, build_result_zip


def test_raster_cache_keeps_only_small_display_copies(monkeypatch, tmp_path):
    from PIL import Image
    from survsig_remastered import plot_download

    state = {}
    monkeypatch.setattr(plot_download, "st", SimpleNamespace(session_state=state))
    clock = [1.]
    monkeypatch.setattr(plot_download, "monotonic", lambda: clock[0])
    target = tmp_path / "figure.png"
    for channel in range(6):
        source = Image.new("RGB" if channel % 2 else "RGBA", (1800, 900), (channel, 50, 210))
        source.save(target)
        full = target.read_bytes()
        preview = plot_download.display_preview(target)
        assert plot_download.display_preview(full) is preview
        assert target.read_bytes() == full
        with Image.open(BytesIO(preview)) as small:
            assert small.size == (1460, 730)
            assert small.format == ("JPEG" if channel % 2 else "PNG")
        # A display copy must be reused by the browser without a second lossy conversion.
        with Image.open(BytesIO(full)) as im:
            comparison = BytesIO()
            im.resize((1460, 730), Image.Resampling.BILINEAR).save(comparison, small.format, quality=90)
            assert preview == comparison.getvalue()
    assert len(state["_raster_previews"]) == 4
    clock[0] += plot_download.ML_CACHE_TTL_SECONDS
    assert plot_download.display_preview(full) == preview
    assert len(state["_raster_previews"]) == 1


def test_closed_survival_summary_does_not_fit():
    from streamlit.testing.v1 import AppTest

    def run():
        import pandas as pd
        import streamlit as st
        from survsig_remastered.cluster_survival_summary import render_survival_summary_rows

        def fit():
            st.session_state["fits"] = st.session_state.get("fits", 0) + 1
            return pd.DataFrame({"n": [5]}), pd.DataFrame({"HR": [2.]})

        render_survival_summary_rows(fit)

    app = AppTest.from_function(run).run()
    assert not app.exception and "fits" not in app.session_state
    app.session_state["cluster_summary_panel"] = True
    app.run()
    assert not app.exception and app.session_state["fits"] == 1
    assert len(app.dataframe) == 2


def test_standard_skips_full_only_matrices():
    full_only = Mock(side_effect=AssertionError("unexpected materialization"))
    single = Mock(return_value=pd.DataFrame({"ID": ["a"]}))
    tables = {"nmf_expression.csv": DeferredCsvResult(full_only),
              "finder_exclusions.csv": DeferredCsvResult(full_only),
              "finder_ranking.csv": DeferredCsvResult(single),
              "ontology_bp_terms.csv": DeferredCsvResult(single)}
    with ZipFile(BytesIO(build_result_zip(None, standard=True, tables=tables, paths={}))) as z:
        assert set(z.namelist()) == {"files.csv", "finder/finder_ranking.csv", "ontology/ontology_bp_terms.csv"}
    assert single.call_count == 2


def test_survival_tables_share_fit_without_drawing(monkeypatch):
    labels = {"survival_summary": "survival_summary.csv", "survival_pairwise": "survival_pairwise.csv"}
    tables = {}
    fitter = Mock(return_value=(pd.DataFrame({"a": [1]}), pd.DataFrame({"b": [2]})))
    monkeypatch.setattr(cluster_survival_summary, "survival_tables", fitter)
    show = cluster_survival_summary.register_survival_tables(labels, tables, pd.DataFrame(), "Exploratory")
    assert not fitter.called
    for standard in (True, False):
        with ZipFile(BytesIO(build_result_zip(None, tables=tables, paths=labels, standard=standard))) as z:
            for name in labels.values():
                content = z.read(("clustering/" if standard else "") + name).decode()
                assert "Exploratory" in content
    show()
    assert fitter.call_count == 1


def test_noncontiguous_mask_reused_with_current_outcomes(monkeypatch):
    monkeypatch.setattr(filtered_cohort, "st", SimpleNamespace(session_state={}))
    monkeypatch.setattr(filtered_cohort, "_MMAP_MIN", 0)
    monkeypatch.setattr(filtered_cohort, "_BLOCK", 16)
    for order in ["C", "F"]:
        filtered_cohort.st.session_state.clear()
        genes = pd.DataFrame(np.arange(40, dtype=float).reshape((8, 5), order=order), columns=list("abcde"))
        fields = pd.DataFrame({"Type": ["A", "B", "A", "A", "C"]}, index=genes.columns)
        survival = pd.DataFrame({"Status": [0, 1, 0, 1], "Time": [4., 7., 8., 10.]},
                                index=genes.columns[:4])[["Time", "Status"]]
        data = CohortData("TCGA", genes, fields, survival.iloc[::-1], "OS", ("Type",), "immutable")
        choose = {"Type": ["A"]}
        expected = select_subtypes(data, choose)
        result = filtered_cohort.filtered_cohort(data, choose, "OR")
        pd.testing.assert_frame_equal(result.expression, expected.expression)
        pd.testing.assert_frame_equal(result.survival, expected.survival)
        assert not result.expression.to_numpy().flags.writeable
        changed = replace(data, endpoint="PFI", survival=survival.iloc[:1])
        new = filtered_cohort.filtered_cohort(changed, choose, "OR")
        assert new.expression is result.expression and new.survival.index.tolist() == ["a"]
        other = filtered_cohort.filtered_cohort(replace(data, cache_token="new"), choose, "OR")
        assert other.expression is not result.expression


def test_output_lease_protects_active_and_never_touches_unmanaged(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    state = {}
    monkeypatch.setattr(session_artifacts, "st", SimpleNamespace(session_state=state))
    _, paths = session_artifacts.session_paths()
    image = Path(paths["heatmap_png"])
    assert not image.parent.exists()
    session_artifacts.ensure_directory(image.parent)
    image.write_bytes(b"test")
    marker = image.parent / session_artifacts._MARKER
    for path in (image, marker):
        os.utime(path, (1, 1))
    root = Path("result_data")
    old = root / "result_data_legacy"
    old.mkdir()
    assert session_artifacts.retired_outputs(root, apply=True)["removed"] == 0
    state.pop(session_artifacts._LEASE).close()
    dry = session_artifacts.retired_outputs(root)
    assert dry["eligible"] == 1 and dry["unmanaged"] == 1 and image.exists()
    link = image.parent / "other"
    link.symlink_to(old)
    assert session_artifacts.retired_outputs(root, apply=True)["removed"] == 0
    link.unlink()
    assert session_artifacts.retired_outputs(root, apply=True)["removed"] == 1
    assert old.exists() and not image.exists()
