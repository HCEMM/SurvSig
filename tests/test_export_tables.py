"""Standard exports compact live tables at download time, without changing Full."""

from io import BytesIO
from zipfile import ZipFile

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.export_tables import BASE, section, standard_tables
from survsig_remastered.results_export import CsvResult, build_result_zip


def _read(archive, name):
    return pd.read_csv(archive.open(name), keep_default_na=False, dtype=str)


def _archive(tables, paths, **options):
    payload = build_result_zip(None, tables=tables, paths=paths, **options)
    with ZipFile(BytesIO(payload)) as archive:
        assert archive.testzip() is None
        index = _read(archive, "files.csv")
        assert sorted(index.File) == sorted(archive.namelist())
        assert len(set(index.File)) == len(index)
    return ZipFile(BytesIO(payload))


@pytest.fixture
def cluster_tables():
    paths = {
        "sample_clusters": "data/cluster_uuid.csv", "annotations": "data/anno_uuid.csv",
        "cluster_survival": "data/surv_uuid.csv", "expression": "data/selected_genes_uuid.csv",
        "nmf_expression": "data/selected_genes_nmf_uuid.csv", "gene_embedding": "data/dm_gene_uuid.csv",
        "uploaded_gene_clusters": "data/user_gene_cluster_uuid.csv",
        "final_gene_list": "data/final_gene_list_uuid.csv",
    }
    labels = pd.DataFrame({"Cluster": ["01", "NA"]}, index=["002", "001"])
    groups = pd.DataFrame({"Gene": ["G2", "G3"], "Cluster": ["01", "NA"]})
    tables = {
        paths["sample_clusters"]: CsvResult(labels),
        paths["annotations"]: CsvResult(pd.DataFrame({"Cluster": ["NA", "01"], "Age": [53, 87]},
                                                     index=["001", "002"])),
        paths["cluster_survival"]: CsvResult(pd.DataFrame({"Time": [10], "Status": [0], "Cluster": ["01"]},
                                                          index=["002"])),
        paths["expression"]: CsvResult(pd.DataFrame({"001": [2], "002": [-2]}, index=["G2"])),
        paths["nmf_expression"]: CsvResult(pd.DataFrame({"001": [4], "002": [0]}, index=["G2"])),
        paths["gene_embedding"]: CsvResult(pd.DataFrame({"Samples": ["G2"], "X": [2]}), index=False),
        paths["uploaded_gene_clusters"]: CsvResult(groups.rename(columns={"Gene": "Samples"}), index=False),
        paths["final_gene_list"]: CsvResult(pd.Series(["G3", "G2"]), index=False, header=False),
        "gene_list.csv": CsvResult(pd.Series(["G1", "G2", "G3"]), index=False, header=False),
        "gene_clusters_upload.csv": CsvResult(groups, index=False),
        "gene_mapping.csv": CsvResult(pd.DataFrame({
            "Symbol": ["G2", "G3", "G1", "G1"], "Status": ["Selected", "Selected", "Selected", "Duplicate"],
            "Clustering": ["Used", "Used", "Incomplete expression", ""],
        }), index=False),
        "gene_exclusions.csv": CsvResult(pd.DataFrame({
            "Stage": ["Sample"], "Entry": ["003"], "Reason": ["No measurements for selected genes"],
        }), index=False),
    }
    return tables, paths


def test_standard_cluster_zip_reindexes_samples_retains_gene_order_and_skips_matrices(cluster_tables):
    tables, paths = cluster_tables
    with _archive(tables, paths, standard=True, samples=("003", "002", "001")) as archive:
        assert set(archive.namelist()) == {"files.csv", "genes/gene_list.csv", "genes/gene_mapping.csv",
                                          "genes/gene_clusters.csv", "clustering/samples.csv"}
        sample = _read(archive, "clustering/samples.csv")
        assert sample.Sample.tolist() == ["003", "002", "001"]
        assert sample.Cluster.tolist() == ["", "01", "NA"]
        assert sample["Annotation Age"].tolist() == ["", "87.0", "53.0"]
        assert sample["Survival eligible"].tolist() == ["False", "True", "False"]
        assert sample.at[0, "Survival exclusion"] == "No measurements for selected genes"
        assert sample.at[2, "Survival exclusion"] == "Missing or invalid survival time or status"
        assert archive.read("genes/gene_list.csv") == b"G1\nG2\nG3\n"
        assert archive.read("genes/gene_clusters.csv") == b"Gene,Cluster\nG2,01\nG3,NA\n"
        mapping = _read(archive, "genes/gene_mapping.csv")
        assert mapping["Selected order"].tolist() == ["2", "3", "1", ""]
        assert mapping["Clustering order"].tolist() == ["2", "1", "", ""]
    with _archive(tables, paths, standard=True, expression=True) as archive:
        assert "clustering/expression.csv" in archive.namelist()
        assert not any("nmf" in name for name in archive.namelist())
    settings = pd.DataFrame({"Section": ["Run", "Run"], "Parameter": ["cohort", "endpoint"], "Value": ["TCGA", "DSS"]})
    tables["clustering_settings.csv"] = CsvResult(settings, index=False)
    with _archive(tables, paths, standard=True) as archive:
        sample = _read(archive, "clustering/samples.csv")
        assert sample.Cohort.unique().tolist() == ["TCGA"] and sample.Endpoint.unique().tolist() == ["DSS"]
    with _archive(tables, paths, modules=(BASE,)) as archive:
        assert "cluster_uuid.csv" in archive.namelist() and "selected_genes_nmf_uuid.csv" in archive.namelist()
        assert "gene_clusters_upload.csv" in archive.namelist() and "dm_gene_uuid.csv" in archive.namelist()
        assert "Selected order" not in archive.read("gene_mapping.csv").decode()
    assert "Selected order" not in tables["gene_mapping.csv"].table


def test_standard_rejects_mixed_sample_scopes_instead_of_truncating(cluster_tables):
    tables, paths = cluster_tables
    with pytest.raises(ValueError, match="samples changed"):
        build_result_zip(None, standard=True, tables=tables, paths=paths, samples=("001",))
    with pytest.raises(ValueError, match="unique"):
        build_result_zip(None, standard=True, tables=tables, paths=paths, samples=("001", "001"))


def test_statistics_preserves_category_alignment_and_global_test_by_model():
    counts = pd.DataFrame({"A": [1, 3], "B": [2, 4]}, index=["02", "01"])
    frames = {
        "statistics_counts": counts,
        "statistics_expected": (counts + 1.0).iloc[::-1, ::-1],
        "statistics_residuals": (counts * -1).iloc[::-1],
        "statistics_associations": pd.DataFrame([{"Variable": "Sex", "Pairwise BH tests": 2}]),
        "statistics_pairwise": pd.DataFrame([{"p": .03, "BH p": .04}]),
        "statistics_pairwise_p": pd.DataFrame(), "statistics_pairwise_bh": pd.DataFrame(),
        "statistics_cox_models": pd.DataFrame({"Model": ["Unadjusted", "Adjusted"], "Samples": [10, 10]}),
        "statistics_cox_global_test": pd.DataFrame([{"Model": "Adjusted", "Global cluster p": .01, "Samples": 10}]),
        "statistics_cox_scaled_schoenfeld": pd.DataFrame(),
    }
    output = standard_tables({key: CsvResult(frame) for key, frame in frames.items()}, (), False)
    assert set(output) == {"statistics/statistics_contingency.csv", "statistics/statistics_pairwise.csv",
                           "statistics/statistics_cox_models.csv", "analysis_settings.csv"}
    contingency = output["statistics/statistics_contingency.csv"].table
    assert tuple(contingency.iloc[1]) == ("Sex", "02", "B", 2, 3, -2)
    models = output["statistics/statistics_cox_models.csv"].table
    assert pd.isna(models.at[0, "Global cluster p"]) and models.at[1, "Global cluster p"] == .01
    assert "Global cluster p" not in frames["statistics_cox_models"]
    assert output["analysis_settings.csv"].table.Value.tolist() == ["Sex", 2]


@pytest.mark.parametrize(("prefix", "section_name", "filename"), [
    ("ssgsea", "ssGSEA", "ssgsea/ssgsea_scores.csv"), ("gene", "Single Gene", "single_gene/gene_samples.csv"),
])
def test_standard_scopes_keep_independent_sample_flags(prefix, section_name, filename):
    tables = {
        f"{prefix}_groups.csv": CsvResult(pd.DataFrame({
            "Included": [False], "Cluster": ["Low"], "Cutoff step": [5], "Cutoff tests": [17],
        }, index=["002"])),
        f"{prefix}_compare_samples.csv": CsvResult(pd.DataFrame({"Included": [True, False], "X": [7, 8]},
                                                               index=["002", "001"])),
        f"{prefix}_compare_scan.csv": CsvResult(pd.DataFrame({"P_Value_FDR": [.3]}), index=False),
        f"{prefix}_threshold_scan.csv": CsvResult(pd.DataFrame()),
        "gene_mapping.csv": CsvResult(pd.DataFrame()), "statistics_table1.csv": CsvResult(pd.DataFrame()),
    }
    for axis, n in (("X", 3), ("Y", 4)):
        tables[f"{prefix}_compare_groups_{axis.lower()}.csv"] = CsvResult(
            pd.DataFrame([{"Axis": axis, "BH_tests": n}]), index=False)
    if prefix == "ssgsea":
        tables["ssgsea_scores.csv"] = CsvResult(pd.DataFrame({"Included": [9, 10]}, index=["001", "002"]))
    with _archive(tables, {}, standard=True, samples=("001", "002"), modules=(section_name,)) as archive:
        assert len(archive.namelist()) == 4
        rows = _read(archive, filename)
        assert rows["In Survival table"].tolist() == ["False", "True"]
        assert rows["Survival Included"].tolist() == ["", "False"]
        assert float(rows["Survival Cutoff step"].iat[1]) == 5
        assert float(rows["Survival Cutoff tests"].iat[1]) == 17
        assert rows["Compare Included"].tolist() == ["False", "True"]
        if prefix == "ssgsea":
            assert rows["NES Included"].tolist() == ["9", "10"]
        groups = _read(archive, f"{filename.split('/')[0]}/{prefix}_compare_groups.csv")
        assert groups.to_dict("list") == {"Axis": ["X", "Y"], "BH_tests": ["3", "4"]}
    with _archive(tables, {}, modules=(section_name,)) as archive:
        assert f"{prefix}_threshold_scan.csv" in archive.namelist()
        assert not {"gene_mapping.csv", "statistics_table1.csv"}.intersection(archive.namelist())
    assert section("gene_clusters_upload") == section("gene_embedding") == BASE


def test_ontology_and_finder_provenance_and_optional_session():
    entries = {
        "ontology_custom_clusters_cohort_settings": pd.DataFrame({"Cluster": ["01", "NA"], "N": [12, 12]}),
        "ontology_custom_clusters_cohort_terms": pd.DataFrame({"ID": ["Test"]}),
        "ontology_custom_clusters_cohort_mapping": pd.DataFrame({"Symbol": ["ASCL1"]}),
        "finder_ranking": pd.DataFrame({"Selected": [True, False]}),
        "finder_exclusions": pd.DataFrame({"Selected": [False]}),
        "finder_samples": pd.DataFrame([{"Stage": "Training", "Group": "01", "Count": 13}]),
        "finder_settings": pd.DataFrame([{"Reference": "George-SCLC"}]),
    }
    tables = {name + ".csv": CsvResult(frame, index=False) for name, frame in entries.items()}
    with _archive(tables, {}, standard=True, session_file=lambda: b'{"ok":true}') as archive:
        assert archive.read("SurvSig_session.json") == b'{"ok":true}'
        assert "finder/finder_exclusions.csv" not in archive.namelist()
        assert "finder/finder_ranking.csv" in archive.namelist()
        assert "ontology/ontology_custom_clusters_cohort_mapping.csv" in archive.namelist()
        data = _read(archive, "analysis_settings.csv")
        assert data.loc[data.Parameter == "Training", "Group"].tolist() == ["01"]
        assert data.loc[data.Parameter == "N", "Group"].tolist() == ["01", "NA"]
    with _archive(tables, {}, standard=True, modules=("Ontology",)) as archive:
        assert "SurvSig_session.json" not in archive.namelist()
        assert not _read(archive, "analysis_settings.csv").Source.str.startswith("finder").any()


def test_download_panel_registers_only_selected_modules_and_serializes_on_click(monkeypatch):
    from streamlit.delta_generator import DeltaGenerator
    from survsig_remastered import session_ui

    callbacks, encoded = [], []

    def snapshot():
        encoded.append(True)
        return b'{"test":1}'

    monkeypatch.setattr(session_ui, "session_download", lambda: snapshot)
    monkeypatch.setattr(DeltaGenerator, "download_button", lambda self, label, **kw: callbacks.append(kw))
    app = AppTest.from_string("""
import pandas as pd
from survsig_remastered.results_export import CsvResult, render_result_download
values = pd.Series(["X"], dtype=str)
tables = {
    "gene_list.csv": CsvResult(values, index=False, header=False),
    "statistics_table1.csv": CsvResult(values.to_frame("Variable"), index=False),
    "express_uuid.csv": CsvResult(values.to_frame("Expression")),
}
render_result_download("demo", tables, paths={"expression": "express_uuid.csv"})
""").run()
    assert not app.exception
    assert app.segmented_control(key="export_format").value == "Standard"
    assert [cb.label for cb in app.sidebar.checkbox] == [
        BASE, "Statistics", "Include expression matrix", "Include session file",
    ]
    assert not encoded
    with ZipFile(BytesIO(callbacks[-1]["data"]())) as archive:
        assert set(archive.namelist()) == {"files.csv", "genes/gene_list.csv", "SurvSig_session.json",
                                          "statistics/statistics_table1.csv"}
    app.checkbox(key="export_session").uncheck()
    app.checkbox(key="export_section_statistics").uncheck()
    app.segmented_control(key="export_format").set_value("Full").run()
    assert not app.exception
    with ZipFile(BytesIO(callbacks[-1]["data"]())) as archive:
        assert set(archive.namelist()) == {"files.csv", "gene_list.csv", "express_uuid.csv"}
    app.checkbox(key="export_section_clustering").uncheck().run()
    assert not app.exception and callbacks[-1]["disabled"]
    assert encoded == [True]
