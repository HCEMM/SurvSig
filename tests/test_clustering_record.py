"""End-to-end contracts for applied clustering settings and downloadable files."""

from io import BytesIO
from zipfile import ZipFile

import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered.analysis_clustering import AxisSettings
from survsig_remastered.embedding_parameters import NO_REDUCTION
from survsig_remastered.results_export import CsvResult, build_result_zip


def _record(sample, gene=None, *, uploaded=False, **status):
    from survsig_remastered.clustering_record import settings_table

    frame = settings_table(
        {"cohort": "Example", "endpoint": "PFI", "data_revision": "rev-2", "filter: Stage": ["I", None]},
        seed=917, z_clustering=True, z_heatmap=False,
        shape=(20, 12), sample=sample, gene=gene, uploaded=uploaded, **status,
    )
    assert not frame.duplicated(["Section", "Parameter"]).any()
    return frame.set_index(["Section", "Parameter"]).Value


def test_applied_settings_capture_the_effective_distance_and_both_axis_seeds():
    sample = AxisSettings("UMAP", 3, "DynamicTreeCut", None, {"n_neighbors": 4, "min_dist": 0.},
                          {"linkage": "ward", "metric": "cosine", "min_cluster_size": 2,
                           "deep_split": 1, "pam_stage": True})
    gene = AxisSettings(NO_REDUCTION, 2, "K-means", 3, {},
                        {"init": "random", "max_iter": 1000, "tol": 1e-4, "n_init": 0, "algorithm": "lloyd"})
    record = _record(sample, gene)
    assert record["Run", "profile"] == "Remastered"
    assert record["Run", "data_revision"] == "rev-2"
    assert record["Run", "filter: Stage"] == '["I", null]'
    assert record["Run", "z_score_heatmap"] == "False"
    assert record["Run", "z_score_clustering"] == "True"
    assert record["Run", "samples"] == "20"
    assert record["Run", "genes"] == "12"
    assert record["Sample embedding", "n_neighbors"] == "4"
    assert record["Sample embedding", "seed"] == "917"
    assert record["Sample clustering", "metric"] == "euclidean"
    assert record["Gene embedding", "method"] == "PCA"
    assert record["Gene embedding", "seed"] == "42"
    assert record["Gene clustering", "n_init"] == "auto"
    assert record["Gene clustering", "n_clusters"] == "3"
    assert record["Gene clustering", "seed"] == "917"
    assert sample.cluster_parameters["metric"] == "cosine"
    assert record["Software", "scikit-learn"]
    assert record["Run", "DOI"] == "10.1016/j.csbj.2025.06.010"


def test_consensus_and_uploaded_and_disabled_axes_have_no_invented_estimator():
    sample = AxisSettings("NMF Clustering", 2, None, 4, {"trials": 50}, {})
    gene = AxisSettings("Correlation", 2, None, None, {"method": "Spearman"}, {})
    record = _record(sample, gene, uploaded=True)
    assert record["Sample clustering", "trials"] == "50"
    assert record["Sample clustering", "seed"] == "Not controlled by the run seed"
    assert record["Sample clustering", "n_clusters"] == "4"
    assert record["Gene embedding", "method"] == "Correlation"
    assert record["Gene embedding", "correlation"] == "Spearman"
    assert record["Gene clustering", "method"] == "Uploaded labels"
    assert "seed" not in record["Gene clustering"].index
    assert _record(sample)["Gene clustering", "method"] == "Disabled"
    assert _record(sample, uploaded=True)["Gene clustering", "method"] == "Uploaded labels"


def test_partial_results_keep_the_successful_projection_without_replaying_invalid_settings():
    sample = AxisSettings("UMAP", 3, "HDBSCAN", None, {"n_neighbors": 4}, {"metric": "haversine"})
    gene = AxisSettings("PCA", 2, "K-means", 2, {}, {"n_init": 4})
    record = _record(sample, gene, sample_failure="clustering")
    assert record["Sample embedding", "n_neighbors"] == "4"
    assert record["Sample clustering", "status"] == "Failed"
    assert record["Gene clustering", "n_clusters"] == "2"
    invalid = AxisSettings("UMAP", 2, None, None, {"n_neighbors": 99}, {})
    record = _record(gene, invalid, uploaded=True, gene_failure="embedding")
    assert record["Gene embedding", "status"] == "Failed"
    assert record["Gene clustering", "method"] == "Uploaded labels"
    assert record["Sample clustering", "n_init"] == "4"


def test_file_index_describes_only_real_entries_including_legacy_filenames():
    df = pd.DataFrame({"Sample": ["001", "002"]})
    tables = {"result_data/run/selected_genes_run.csv": CsvResult(df, index=False),
              "corrected_genes_run.csv": CsvResult(df, index=False),
              "statistics_cox_ph_tests.csv": CsvResult(df, index=False),
              "gene_compare_groups_y.csv": CsvResult(df, index=False),
              "ssgsea_scores.csv": CsvResult(df, index=False)}
    paths = {"expression": "result_data/run/selected_genes_run.csv", "gene_embedding": "absent.csv",
             "corrected_genes": "corrected_genes_run.csv"}
    with ZipFile(BytesIO(build_result_zip(None, tables=tables, paths=paths))) as archive:
        manifest = pd.read_csv(archive.open("files.csv")).set_index("File")
        assert set(manifest.index) == set(archive.namelist())
        assert "expression" in manifest.loc["selected_genes_run.csv", "Description"].lower()
        assert "NES" in manifest.loc["ssgsea_scores.csv", "Description"]
        assert "symbol" in manifest.loc["corrected_genes_run.csv", "Description"]
        assert "proportional hazards" in manifest.loc["statistics_cox_ph_tests.csv", "Description"].lower()
        assert "Y axis" in manifest.loc["gene_compare_groups_y.csv", "Description"]
        assert manifest["DOI"].eq("10.1016/j.csbj.2025.06.010").all()
        assert archive.read("selected_genes_run.csv") == b"Sample\n001\n002\n"


def test_scope_tracks_only_current_applied_global_filters():
    app = AppTest.from_string("""
import pandas as pd
import streamlit as st
from survsig_remastered.cohort import CohortData
from survsig_remastered.selection import render_global_subtypes
samples = pd.Index(["a","b"])
data = CohortData("TCGA", pd.DataFrame([[2,1]], columns=samples),
                  pd.DataFrame({"Stage": ["I","II"]}, index=samples),
                  pd.DataFrame({"Time":[1,2],"Status":[0,1]},index=samples), "OS", ("Stage",))
filters = {}
render_global_subtypes(data, ("TCGA", ("LUAD", "BRCA"), False), filters=filters)
st.session_state["recorded"] = filters
""").run()
    assert not app.exception
    app.radio[0].set_value("AND")
    app.multiselect[0].select("I").run()
    assert app.session_state.recorded["filter: Stage"] == ["I"]
    assert app.session_state.recorded["combine_fields"] == "AND"
    assert app.session_state.recorded["tumor_types"] == ("LUAD", "BRCA")
    app.multiselect[0].unselect("I").run()
    assert "filter: Stage" not in app.session_state.recorded


def test_long_nes_download_preserves_legacy_columns_and_numeric_order():
    from survsig_remastered.ssgsea import long_score_csv

    scores = pd.DataFrame({"G2": [0.2, -0.5], "All Genes": [0.1, 0.3]}, index=["002", "001"])
    table = pd.read_csv(BytesIO(long_score_csv(scores)), dtype={"Sample ID": str})
    assert table.columns.tolist() == ["Sample ID", "Cluster", "ssGSEA"]
    assert table.values.tolist() == [["001","G2",-0.5],["002","All Genes",0.1],
                                     ["002","G2",0.2],["001","All Genes",0.3]]
    assert scores.index.name is None


def test_download_panel_links_to_the_paper_even_before_a_run():
    app = AppTest.from_string("""
from survsig_remastered.results_export import render_result_download
render_result_download("demo", {}, paths={})
""").run()
    assert not app.exception
    assert any("https://doi.org/10.1016/j.csbj.2025.06.010" in element.value for element in app.sidebar.caption)
