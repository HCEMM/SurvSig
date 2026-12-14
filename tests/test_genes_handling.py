"""Contract between the active gene list, preprocessing, diagnostics and downloads."""

from io import BytesIO
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.analysis_clustering import ClusterResults
from survsig_remastered.gene_input import GeneSelection
from survsig_remastered.gene_mapping import exact_finder_result, map_input
from survsig_remastered.gene_overview import build_overview, register_overview
from survsig_remastered.results_export import build_result_zip


@pytest.fixture(autouse=True)
def source_files(tmp_path, monkeypatch):
    folder = tmp_path / "source_data"
    folder.mkdir()
    (folder / "approved_symbols_sep.txt").write_text(
        "approved_symbol,previous_symbol_1,alias_symbol_1\nTP53,,P53\nASCL1,,\nRB1,,\nINSM1,,\n"
        "CCN1,CYR61,\nTLCD3B,FAM57B,\n"
    )
    (folder / "NE50-signatures.csv").write_text("Gene,Cluster\nINSM1,01\nASCL1,NA\n")
    monkeypatch.chdir(tmp_path)


@pytest.mark.parametrize("source", ["manual", "file", "groups"])
def test_input_keeps_partially_measured_samples(source, tmp_path):
    app = AppTest.from_string("""
import numpy as np
import pandas as pd
import streamlit as st
from survsig_remastered.gene_input import render_gene_input
df = pd.DataFrame([np.arange(9.), np.arange(9.)], index=['TP53','ASCL1'])
df.iloc[1, 0] = np.nan
src = st.session_state.source
rows = None if src == 'manual' else pd.DataFrame({'Gene':['ASCL1','TP53'], 'Cluster':['01','1']})
result = render_gene_input(df, rows, src == 'groups', st.session_state.paths, {}, cache_token='v1')
st.session_state.active = result.selected
""")
    app.session_state.source = source
    app.session_state.paths = {
        name: str(tmp_path / name)
        for name in (
            "uploaded_gene_clusters",
            "not_dictionary_genes",
            "not_dataset_genes",
            "corrected_genes",
        )
    }
    app.run(timeout=15)
    if source == "manual":
        app.text_area(key="gl_maker_feature").set_value("ASCL1 TP53").run()
    assert not app.exception
    assert app.session_state.active.shape == (2, 9)
    assert list(app.session_state.active.index) == ["TP53", "ASCL1"]
    assert np.isnan(app.session_state.active.iloc[1, 0])


def test_overview_keeps_distinct_gene_scopes_and_exports():
    samples = pd.Index([f"S{i}" for i in range(10)])
    selected = pd.DataFrame(
        [np.arange(9.0), np.arange(9.0)], index=["TP53", "ASCL1"], columns=samples[:9]
    )
    selected.iloc[1, 0] = np.nan
    inputs = pd.DataFrame(
        {"Gene": ["ASCL1", "TP53", "RB1", "TP53"], "Group": ["1", "01", "NA", "01"]}
    )
    mapping = map_input(
        inputs, "", pd.Index(["ASCL1", "TP53", "RB1"]), cluster_field="Group"
    )
    selection = GeneSelection(
        mapping, selected, pd.Series({"TP53": "01", "ASCL1": "1"})
    )
    clusters = pd.DataFrame({"Cluster": ["01"]}, index=["TP53"])
    results = ClusterResults(
        selected.loc[["TP53"]].T,
        None,
        clusters,
        True,
        exclusions={"ASCL1": "Incomplete expression"},
    )
    overview = build_overview(selection, results, samples)
    assert overview.genes.Gene.tolist() == ["TP53", "ASCL1"]
    assert overview.genes["Active cluster"].tolist() == ["01", ""]
    assert overview.genes.Clustering.tolist() == ["Used", "Incomplete expression"]
    assert overview.summary.Count.tolist() == [4, 4, 2, 1, 1]
    assert set(overview.exclusions.Reason) == {
        "Duplicate",
        "No measured expression",
        "Incomplete expression",
        "No measurements for selected genes",
    }
    assert overview.report.Input.tolist() == inputs.Gene.tolist()
    assert overview.clusters.to_dict("list") == {"Gene": ["TP53"], "Cluster": ["01"]}
    exports = {}
    register_overview(overview, exports)
    with ZipFile(BytesIO(build_result_zip(None, tables=exports))) as archive:
        assert {
            "gene_mapping.csv",
            "gene_processing.csv",
            "gene_exclusions.csv",
        } <= set(archive.namelist())
        assert b"S9" in archive.read("gene_exclusions.csv")
        assert archive.read("gene_list.csv") == b"TP53\nASCL1\n"
        assert archive.read("gene_clusters_upload.csv") == b"Gene,Cluster\nTP53,01\n"
        assert len(pd.read_csv(archive.open("gene_mapping.csv"))) == 4


def test_no_clustering_yet_does_not_imply_every_gene_was_filtered():
    matrix = pd.DataFrame({"S": [1.0, 2.0]}, index=["TP53", "ASCL1"])
    mapping = exact_finder_result(pd.Index(["TP53", "ASCL1", "MISSING"]), matrix.index)
    view = build_overview(
        GeneSelection(mapping, matrix), ClusterResults(), matrix.columns
    )
    assert view.genes.Clustering.tolist() == ["Not run", "Not run"]
    assert view.exclusions.Reason.tolist() == ["Absent from cohort"]
    assert view.clusters.empty
    assert view.report.Source.unique().tolist() == ["Finder"]


def _input_app():
    from types import SimpleNamespace

    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.analysis_clustering import ClusterResults
    from survsig_remastered.clustering_preprocess import _prepare_inputs
    from survsig_remastered.gene_input import select_input
    from survsig_remastered.gene_overview import render_overview
    from survsig_remastered.selection import render_gene_source

    own = render_gene_source()
    source = {"manual": "active", "finder": "finder-candidates", "demo": "demo"}[own]
    visible = st.toggle("Show genes", key="visible", value=True)
    names = [
        "ASCL1",
        "TP53",
        "RB1",
        "INSM1",
        "TLCD3B",
        "CCN1",
        "CDKN2A",
        "H3P10",
        "EPRS",
    ]
    data = SimpleNamespace(
        cache_token="test",
        expression=pd.DataFrame(
            np.arange(9 * len(names)).reshape(-1, 9),
            index=names,
            columns=[f"s{i}" for i in range(9)],
        ),
    )
    header = st.container() if visible else None
    exports = {}
    paths = {
        k: k
        for k in (
            "uploaded_gene_clusters",
            "corrected_genes",
            "not_dataset_genes",
            "not_dictionary_genes",
        )
    }
    try:
        active = select_input(data, paths, exports, slot=source, visible=visible)
    except ValueError as exc:
        st.error(str(exc))
        active = None
    selected = active.selected if active is not None else None
    if selected is not None:
        matrix = _prepare_inputs(selected, True, True)
        groups = active.groups
        result = ClusterResults(
            matrix[1].T,
            None,
            groups.to_frame() if groups is not None else None,
            groups is not None,
            exclusions=matrix[3],
        )
    else:
        result = ClusterResults()
    st.session_state.applied = [] if selected is None else list(selected.index)
    render_overview(active, result, data.expression.columns, exports, header=header)
    st.session_state.exports = {k: v.table for k, v in exports.items()}


@pytest.mark.parametrize("mode", ["typed", "uploaded"])
def test_matrix_limit_after_alias_resolution_rechecked_on_cached_inputs(monkeypatch, mode):
    from survsig_remastered import large_data

    monkeypatch.setattr(large_data, "MAX_MATRIX_VALUES", 18)
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    if mode == "typed":
        app.text_area(key="gl_maker_feature").set_value("TP53 P53 RB1").run()
    else:
        app.file_uploader(key="gene_uploader").upload(
            "genes.csv", b"Gene\nTP53\nP53\nRB1\n", "text/csv"
        ).run()
    assert not app.exception and not app.error
    assert set(app.session_state.applied) == {"TP53", "RB1"}
    monkeypatch.setattr(large_data, "MAX_MATRIX_VALUES", 17)
    app.run()
    assert not app.exception and app.session_state.applied == []
    assert "9 selected samples × 2 genes" in app.error[0].value
    monkeypatch.setattr(large_data, "MAX_MATRIX_VALUES", 18)
    app.run()
    assert not app.exception and not app.error
    assert set(app.session_state.applied) == {"TP53", "RB1"}


def test_input_survives_hidden_tabs_demo_and_candidate_changes():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.text_area(key="gl_maker_feature").set_value("RB1").run()
    assert app.sidebar.text_area(key="sidebar_gene_text").value == "RB1"
    app.radio(key="gene_input_mode").set_value("Upload").run()
    app.file_uploader(key="gene_uploader").upload(
        "groups.csv", b"Gene;Group\nTP53;01\nASCL1;1\nTP53;NA\n", "text/csv"
    ).run()
    assert app.session_state.applied == ["ASCL1", "TP53", "RB1"]
    app.toggle(key="remastered_uploaded_clusters").set_value(True).run()
    assert app.session_state.applied == ["ASCL1"]
    app.selectbox(key="gene_conflict:TP53").select("NA").run()
    assert app.session_state.applied == ["ASCL1", "TP53"]
    app.toggle(key="visible").set_value(False).run()
    app.run()
    assert not app.dataframe and not app.selectbox
    assert app.session_state.exports["uploaded_gene_clusters"].Cluster.tolist() == [
        "1",
        "NA",
    ]
    app.segmented_control(key="gene_source").set_value("Demo").run()
    assert app.session_state.applied == ["ASCL1", "INSM1"]
    app.segmented_control(key="gene_source").set_value("Finder").run()
    assert app.session_state.applied == []
    app.segmented_control(key="gene_source").set_value("My list").run()
    app.toggle(key="visible").set_value(True).run()
    assert app.session_state.applied == ["ASCL1", "TP53"]
    assert app.selectbox(key="gene_conflict:TP53").value == "NA"
    app.toggle(key="remastered_uploaded_clusters").set_value(False).run()
    assert app.session_state.applied == ["ASCL1", "TP53", "RB1"]
    next(b for b in app.button if b.label == "Clear retained upload").click().run()
    assert app.session_state.applied == ["RB1"]
    next(b for b in app.button if b.label == "Clear gene list").click().run()
    assert not app.exception and not app.error
    assert app.session_state.applied == [] and app.session_state.exports == {}


def test_selecting_a_view_and_filtering_never_replaces_the_export():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.segmented_control(key="gene_source").set_value("Demo").run()
    app.segmented_control(key="gh_view").set_value("Gene Clusters").run()
    assert not app.exception and not app.error
    app.selectbox(key="gh_group").select("01").run()
    assert any("1 of 2 selected genes" in label.value for label in app.caption)
    assert app.session_state.exports["gene_mapping.csv"].Symbol.tolist() == [
        "INSM1",
        "ASCL1",
    ]
    app.segmented_control(key="gene_source").set_value("My list").run()
    app.text_area(key="gl_maker_feature").set_value("TP53 ASCL1").run()
    assert app.segmented_control(key="gh_view").value == "Gene List"
    assert app.session_state.applied == ["ASCL1", "TP53"]


def test_batch_editor_applies_once_and_invalid_file_clears_the_exports():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.file_uploader(key="gene_uploader").upload(
        "groups.csv",
        b"Gene;Group\nTP53;01\nASCL1;1\nTP53;NA\nASCL1;2\nRB1;A\nRB1;B\nINSM1;B\n",
        "text/csv",
    ).run()
    app.toggle(key="remastered_uploaded_clusters").set_value(True).run()
    assert app.session_state.applied == ["INSM1"]
    app.selectbox(key="edit:active:gene_conflict:TP53").select("01").run()
    app.selectbox(key="review:active").select("gene_conflict:ASCL1").run()
    app.selectbox(key="edit:active:gene_conflict:ASCL1").select("1").run()
    assert app.session_state.applied == ["INSM1"]
    app.button(key="apply:active").click().run()
    assert not app.exception and not app.error
    assert app.session_state.applied == ["ASCL1", "TP53", "INSM1"]
    app.file_uploader(key="gene_uploader").set_value(
        ("groups.csv", b"", "text/csv")
    ).run()
    assert not app.exception and app.error
    assert app.session_state.applied == [] and app.session_state.exports == {}


def test_unknown_only_upload_provides_diagnostics_without_an_active_matrix():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.text_area(key="gl_maker_feature").set_value("NOTFOUND").run()
    assert not app.exception and not app.session_state.applied
    report = app.session_state.exports["gene_exclusions.csv"]
    assert report.Reason.tolist() == ["Unknown name"]
    assert "gene_list.csv" not in app.session_state.exports
    assert any("Samples and exclusions" in msg.value for msg in app.info)


def test_alias_and_direct_name_with_two_labels_are_one_cluster_decision():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.file_uploader(key="gene_uploader").upload(
        "cluster.csv", b"Gene,Cluster\nP53,A\nTP53,B\nASCL1,B\n", "text/csv"
    ).run()
    app.toggle(key="remastered_uploaded_clusters").set_value(True).run()
    assert not app.exception
    assert any("1 pending decision" in c.value for c in app.caption)
    assert app.session_state.applied == ["ASCL1"]


def test_draft_does_not_transfer_to_new_input_or_direct_editor():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.text_area(key="gl_maker_feature").set_value("P53 CYR61 FAM57B").run()
    app.selectbox(key="edit:active:gene_alias:P53").select("Remove gene").run()
    assert not app.button(key="apply:active").disabled
    app.text_area(key="gl_maker_feature").set_value("P53 CYR61 FAM57B RB1").run()
    assert app.selectbox(key="edit:active:gene_alias:P53").value == "TP53"
    assert app.button(key="apply:active").disabled
    assert not app.exception
    app.text_area(key="gl_maker_feature").set_value("").run()
    app.radio(key="gene_input_mode").set_value("Upload").run()
    app.file_uploader(key="gene_uploader").upload(
        "cluster.csv", b"Gene,Cluster\nP53,A\nCYR61,A\nFAM57B,B\n", "text/csv"
    ).run()
    app.toggle(key="remastered_uploaded_clusters").set_value(True).run()
    app.selectbox(key="edit:active:gene_alias:P53").select("Remove gene").run()
    app.multiselect(key="cluster_multi").set_value(["A"]).run()
    assert not app.exception
    assert app.selectbox(key="gene_alias:P53").value == "TP53"
    assert app.session_state.applied == ["TP53", "CCN1"]


def test_paste_shares_one_editable_list_across_tabs_and_sources():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    assert app.sidebar.radio(key="gene_input_mode").value == "Upload"
    assert app.file_uploader(key="gene_uploader") and not app.sidebar.text_area
    app.toggle(key="visible").set_value(False).run()
    app.sidebar.radio(key="gene_input_mode").set_value("Type or paste").run()
    assert not app.file_uploader and not app.main.text_area
    text = "ASCL1, TP53\nRB1"
    app.sidebar.text_area(key="sidebar_gene_text").set_value(text).run()
    assert app.session_state.applied == ["ASCL1", "TP53", "RB1"]
    assert not app.sidebar.info and not app.sidebar.warning
    app.toggle(key="visible").set_value(True).run()
    assert app.main.text_area(key="gl_maker_feature").value == text
    text += " INSM1"
    app.main.text_area(key="gl_maker_feature").set_value(text).run()
    assert app.sidebar.text_area(key="sidebar_gene_text").value == text
    assert len(app.session_state.exports["gene_mapping.csv"]) == 4
    app.sidebar.text_area(key="sidebar_gene_text").set_value("RB1, INSM1").run()
    assert app.main.text_area(key="gl_maker_feature").value == "RB1, INSM1"
    app.segmented_control(key="gene_source").set_value("Demo").run()
    assert not app.sidebar.text_area
    app.segmented_control(key="gene_source").set_value("Finder").run()
    app.text_area(key="finder_pasted").set_value("TP53").run()
    assert app.session_state.applied == ["TP53"]
    app.segmented_control(key="gene_source").set_value("My list").run()
    assert app.sidebar.text_area(key="sidebar_gene_text").value == "RB1, INSM1"
    assert app.session_state.applied == ["RB1", "INSM1"]
    next(b for b in app.button if b.label == "Clear gene list").click().run()
    assert not app.exception and not app.error
    assert [field.value for field in app.text_area] == ["", ""]
    assert not app.session_state.applied
    assert not app.session_state.exports


def test_mapping_notices_open_handling_and_distinguish_unmatched_from_editable():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.toggle(key="visible").set_value(False).run()
    app.sidebar.radio(key="gene_input_mode").set_value("Type or paste").run()
    app.sidebar.text_area(key="sidebar_gene_text").set_value("CYR61").run()
    assert "Mapping review" in app.sidebar.info[0].value
    app.sidebar.button(key="open_gene_mapping").click().run()
    assert app.session_state.main_analysis_tabs == "Genes Handling"
    app.toggle(key="visible").set_value(True).run()
    assert app.selectbox(key="gene_alias:CYR61").value == "CCN1"
    assert app.text_area(key="gl_maker_feature").value == "CYR61"
    app.text_area(key="gl_maker_feature").set_value("BADNAME").run()
    assert "Samples and exclusions" in app.sidebar.info[0].value
    assert not app.session_state.applied
    app.sidebar.text_area(key="sidebar_gene_text").set_value("").run()
    assert not app.exception and not app.sidebar.info and not app.sidebar.warning
    assert not app.text_area(key="gl_maker_feature").value and not app.session_state.exports


def test_text_alone_pauses_an_upload_and_preserves_groups():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.file_uploader(key="gene_uploader").upload(
        "groups.csv", b"Gene,Group\nTP53,A\nASCL1,B\nTP53,B\n", "text/csv"
    ).run()
    app.toggle(key="remastered_uploaded_clusters").set_value(True).run()
    assert "Mapping review" in app.sidebar.warning[0].value
    app.sidebar.radio(key="gene_input_mode").set_value("Type or paste").run()
    app.sidebar.text_area(key="sidebar_gene_text").set_value("INSM1").run()
    assert not app.sidebar.warning and app.session_state.applied == ["INSM1"]
    assert set(app.session_state.exports["gene_mapping.csv"].Source) == {"Manual"}
    app.sidebar.radio(key="gene_input_mode").set_value("Upload").run()
    assert app.toggle(key="remastered_uploaded_clusters").value
    assert app.session_state.applied == ["ASCL1"]
    app.toggle(key="remastered_uploaded_clusters").set_value(False).run()
    assert app.session_state.applied == ["ASCL1", "TP53", "INSM1"]
    assert app.text_area(key="gl_maker_feature").value == "INSM1"
    assert not app.exception


def test_sidebar_reports_invalid_input_and_a_retained_file_on_other_tabs():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.file_uploader(key="gene_uploader").upload(
        "genes.csv", b"Gene\nASCL1\nTP53\n", "text/csv"
    ).run()
    app.toggle(key="visible").set_value(False).run()
    app.sidebar.radio(key="gene_input_mode").set_value("Type or paste").run()
    too_many = " ".join(f"GENE{i}" for i in range(3001))
    app.sidebar.text_area(key="sidebar_gene_text").set_value(too_many).run()
    assert "3,000" in app.sidebar.error[0].value
    assert app.sidebar.button(key="open_gene_mapping")
    assert not app.session_state.applied
    app.sidebar.text_area(key="sidebar_gene_text").set_value("RB1").run()
    assert not app.error and app.session_state.applied == ["RB1"]
    app.sidebar.radio(key="gene_input_mode").set_value("Upload").run()
    assert any("saved file" in label.value for label in app.sidebar.caption)
    assert app.session_state.applied == ["ASCL1", "TP53", "RB1"]
    assert not app.exception


def test_clear_remounts_live_file_and_empties_only_the_active_editor():
    app = AppTest.from_function(_input_app, default_timeout=10).run()
    app.text_area(key="gl_maker_feature").set_value("INSM1").run()
    app.radio(key="gene_input_mode").set_value("Upload").run()
    app.segmented_control(key="gene_source").set_value("Finder").run()
    app.text_area(key="finder_pasted").set_value("RB1").run()
    for source, field, clear, extra in (
        ("Finder", "finder_pasted", "Clear candidates", "RB1"),
        ("My list", "gl_maker_feature", "Clear gene list", "INSM1"),
    ):
        app.segmented_control(key="gene_source").set_value(source).run()
        initial = app.file_uploader[0].key
        app.file_uploader[0].upload("first.csv", b"Gene\nASCL1\n", "text/csv").run()
        assert set(app.session_state.applied) == {"ASCL1", extra}
        next(b for b in app.button if b.label == clear).click().run()
        assert not app.exception and not app.session_state.applied
        assert not app.text_area(key=field).value and not app.file_uploader[0].value
        assert app.file_uploader[0].key != initial
        app.file_uploader[0].upload("second.csv", b"Gene\nTP53\n", "text/csv").run()
        assert app.session_state.applied == ["TP53"]
        next(b for b in app.button if b.label == clear).click().run()
        assert not app.exception and not app.session_state.applied and not app.file_uploader[0].value
