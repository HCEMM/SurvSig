from contextlib import contextmanager
from io import BytesIO
from pathlib import Path
from unittest.mock import Mock
from zipfile import ZipFile

import pandas as pd
import pytest

from survsig_remastered import results_export
from survsig_remastered.results_export import _result_manifest, build_result_zip


def test_results_zip_contains_only_current_regular_csv_files(tmp_path):
    (tmp_path / "cluster_s.csv").write_bytes(b"Samples,Cluster\np01,S1\n")
    (tmp_path / "anno_s.CSV").write_bytes(b"sample,NE\np01,NE\n")
    (tmp_path / "heatmap_s.png").write_bytes(b"png")
    (tmp_path / "heatmap_s.pdf").write_bytes(b"pdf")
    (tmp_path / "corr_hm_samples_s.pdf").write_bytes(b"corr")
    (tmp_path / "user_guide.txt").write_text("Legacy guide")
    (tmp_path / "empty.csv").touch()
    (tmp_path / ".partial.csv").write_bytes(b"incomplete")
    staging = tmp_path / ".heatmap-tmp"
    staging.mkdir()
    (staging / "anno_s.csv").write_bytes(b"incomplete")
    (tmp_path / "unexpected.csv").symlink_to(tmp_path / "cluster_s.csv")

    with ZipFile(BytesIO(build_result_zip(tmp_path))) as archive:
        assert archive.testzip() is None
        assert set(archive.namelist()) == {"anno_s.CSV", "cluster_s.csv"}
        assert archive.read("cluster_s.csv") == b"Samples,Cluster\np01,S1\n"


@pytest.fixture
def fixed_metadata_csv(tmp_path, monkeypatch):
    """Simulate a filesystem where same-size writes share all observed timestamps."""
    path = tmp_path / "cluster_s.csv"
    path.write_bytes(b"Samples,Cluster\np01,S1\n")
    initial = path.lstat()
    lstat = Path.lstat
    monkeypatch.setattr(Path, "lstat", lambda p: initial if p == path else lstat(p))
    return path


def test_deferred_zip_refuses_to_mix_result_revisions(fixed_metadata_csv):
    path = fixed_metadata_csv
    manifest = _result_manifest(path.parent)
    path.write_bytes(b"Samples,Cluster\np01,S2\n")
    with pytest.raises(RuntimeError, match="result files changed"):
        build_result_zip(path.parent, manifest=manifest)
    assert _result_manifest(path.parent) != manifest


def test_unchanged_legacy_csv_can_be_downloaded_repeatedly(fixed_metadata_csv):
    path = fixed_metadata_csv
    manifest = _result_manifest(path.parent)
    for _ in range(2):
        with ZipFile(BytesIO(build_result_zip(path.parent, manifest=manifest))) as archive:
            assert archive.testzip() is None
            assert archive.read(path.name) == path.read_bytes()


def test_legacy_csv_changed_only_while_copying_is_rejected(fixed_metadata_csv, monkeypatch):
    path = fixed_metadata_csv
    manifest = _result_manifest(path.parent)
    original = path.read_bytes()
    open_member = ZipFile.open
    changed = []

    @contextmanager
    def during_copy(archive, name, mode="r", *args, **kwargs):
        with open_member(archive, name, mode, *args, **kwargs) as member:
            assert mode == "w"
            path.write_bytes(original.replace(b"S1", b"S2"))
            changed.append(True)
            try:
                yield member
            finally:
                path.write_bytes(original)

    monkeypatch.setattr(ZipFile, "open", during_copy)
    with pytest.raises(RuntimeError, match="result files changed"):
        build_result_zip(path.parent, manifest=manifest)
    assert changed == [True] and _result_manifest(path.parent) == manifest


def test_earlier_legacy_member_rechecked_after_later_table(fixed_metadata_csv):
    path = fixed_metadata_csv
    manifest = _result_manifest(path.parent)

    def later_table():
        path.write_bytes(b"Samples,Cluster\np01,S2\n")
        return pd.Series([1])

    tables = {"z.csv": results_export.DeferredCsvResult(later_table)}
    with pytest.raises(RuntimeError, match="result files changed"):
        build_result_zip(path.parent, manifest=manifest, tables=tables)


@pytest.mark.parametrize("standard", [True, False])
def test_live_exports_do_not_scan_legacy_files(standard, monkeypatch):
    def unexpected(*args):
        pytest.fail("A live export must not consult the file manifest.")

    monkeypatch.setattr(results_export, "_result_manifest", unexpected)
    calls = []

    def make_ranking():
        calls.append(True)
        return pd.DataFrame({"Gene": ["ASCL1", "RB1"], "Rank": [1, 2]})

    panel = Mock()
    panel.text_input.return_value = "Results"
    monkeypatch.setattr(results_export.st, "session_state", {})
    tables = {"finder_ranking.csv": results_export.DeferredCsvResult(make_ranking, index=False)}
    results_export._register_download(panel, "demo", tables, paths={}, standard=standard)
    assert not calls
    with ZipFile(BytesIO(panel.download_button.call_args.kwargs["data"]())) as archive:
        prefix = "finder/" if standard else ""
        assert archive.read(prefix + "finder_ranking.csv") == b"Gene,Rank\nASCL1,1\nRB1,2\n"
    assert calls == [True]


def test_current_tables_are_serialized_only_when_download_is_requested(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    downloads = []

    class Sidebar:
        def expander(self, label, *, icon):
            assert label == "Export results"
            return self

        def caption(self, text):
            assert "ZIP" in text

        def text_input(self, _label, *, value, max_chars):
            return value

        def download_button(self, _label, **options):
            downloads.append(options)

    monkeypatch.setattr(results_export.st, "sidebar", Sidebar())
    frame = pd.DataFrame({"Samples": ["001", "002"], "Cluster": ["01", "NA"]})
    calls = []
    write_csv = pd.DataFrame.to_csv

    def track_write(self, *args, **kwargs):
        calls.append(True)
        return write_csv(self, *args, **kwargs)

    monkeypatch.setattr(pd.DataFrame, "to_csv", track_write)
    results_export.render_result_download(
        "s", {"cluster_s.csv": results_export.CsvResult(frame, index=False)}
    )

    assert not calls
    assert not downloads[0]["disabled"]
    with ZipFile(BytesIO(downloads[0]["data"]())) as archive:
        assert archive.namelist() == ["cluster_s.csv"]
        assert archive.read("cluster_s.csv") == b"Samples,Cluster\n001,01\n002,NA\n"
    assert len(calls) == 1
    assert not list(tmp_path.rglob("*.csv"))
