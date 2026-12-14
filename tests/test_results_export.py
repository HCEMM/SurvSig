from io import BytesIO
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


def test_deferred_zip_refuses_to_mix_result_revisions(tmp_path):
    path = tmp_path / "cluster_s.csv"
    path.write_text("Samples,Cluster\np01,S1\n")
    manifest = _result_manifest(tmp_path)
    path.write_text("Samples,Cluster\np01,S2\n")

    with pytest.raises(RuntimeError, match="result files changed"):
        build_result_zip(tmp_path, manifest=manifest)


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
