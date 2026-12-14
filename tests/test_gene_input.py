from io import BytesIO

import pytest
from openpyxl import Workbook
from streamlit.testing.v1 import AppTest

from survsig_remastered.gene_input import MAX_GENES, MAX_GENE_UPLOAD_BYTES, combine_gene_names, read_gene_list


def test_three_thousand_genes_accepts_manual_and_uploaded_names_as_one_list():
    uploaded = "\n".join(f"GENE{i}" for i in range(2999))
    selected = combine_gene_names(uploaded, "gene0, Gene2999")
    assert MAX_GENES == 3000
    assert len(selected) == MAX_GENES
    assert selected[-1] == "GENE2999"

    with pytest.raises(ValueError, match="3,000"):
        combine_gene_names(uploaded, "GENE2999, GENE3000")


def test_headerless_tsv_keeps_the_first_gene():
    rows = read_gene_list(b"TP53\nASCL1\n", "genes.tsv")
    assert rows.columns.tolist() == ["Gene"]
    assert rows["Gene"].tolist() == ["TP53", "ASCL1"]


def test_grouped_upload_keeps_gene_and_numeric_cluster_identifiers():
    rows = read_gene_list(b"Gene,Cluster\nTP53,01\nASCL1,NA\n", "genes.csv")
    assert rows.to_dict("list") == {"Gene": ["TP53", "ASCL1"], "Cluster": ["01", "NA"]}


def test_plain_text_keeps_every_gene_on_mixed_delimiter_lines():
    rows = read_gene_list(b"\xef\xbb\xbfGene\nTP53\tASCL1\nRB1,FOXA2\n", "genes.TXT")
    assert combine_gene_names(*rows.iloc[:, 0]) == ["TP53", "ASCL1", "RB1", "FOXA2"]


def test_clustered_text_uses_tabular_input():
    rows = read_gene_list(b"Gene\tGene Cluster\nTP53\t01\nASCL1\tNA\n", "genes.txt")
    assert rows.to_dict("list") == {"Gene": ["TP53", "ASCL1"], "Gene Cluster": ["01", "NA"]}


def test_headerless_csv_does_not_consume_first_gene_due_to_group_label():
    rows = read_gene_list(b"TP53,GroupA\nASCL1,GroupB\n", "genes.csv")
    assert rows["Gene"].tolist() == ["TP53", "ASCL1"]


def _excel_content(rows):
    workbook = Workbook()
    for row in rows:
        workbook.active.append(row)
    workbook.create_sheet("Notes").append(["Ignore me"])
    buffer = BytesIO()
    workbook.save(buffer)
    return buffer.getvalue()


def test_grouped_excel_uses_first_worksheet_and_preserves_label_text():
    content = _excel_content([[], [" Gene ", "Cluster"], ["TP53", "01"], ["ASCL1", "NA"], ["RB1", 1]])
    rows = read_gene_list(content, "genes.XLSX")
    assert rows.to_dict("list") == {"Gene": ["TP53", "ASCL1", "RB1"], "Cluster": ["01", "NA", "1"]}


def test_headerless_excel_keeps_the_first_gene_and_fills_empty_cluster_cells():
    rows = read_gene_list(_excel_content([["TP53", "01"], ["RB1", None]]), "genes.xlsx")
    assert rows.iloc[:, 0].tolist() == ["TP53", "RB1"]
    assert rows.iloc[:, 1].tolist() == ["01", ""]


def test_empty_and_invalid_excel_files_have_readable_errors():
    with pytest.raises(ValueError, match="gene list is empty"):
        read_gene_list(_excel_content([]), "empty.xlsx")
    with pytest.raises(ValueError, match="Cannot read the Excel gene list"):
        read_gene_list(b"not a workbook", "invalid.xls")


def test_oversized_workbook_rejected_before_parsing():
    with pytest.raises(ValueError, match="10 MB limit"):
        read_gene_list(b"\0" * (MAX_GENE_UPLOAD_BYTES + 1), "too-large.xlsx")


def test_gene_list_at_upload_limit_is_accepted():
    content = b"Gene\nASCL1\n".ljust(MAX_GENE_UPLOAD_BYTES, b" ")
    assert read_gene_list(content, "at-limit.txt")["Gene"].tolist() == ["ASCL1"]


@pytest.fixture
def dictionary(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    directory = tmp_path / "source_data"
    directory.mkdir()
    (directory / "approved_symbols_sep.txt").write_text(
        "approved_symbol,previous_symbol_1,alias_symbol_1\n"
        "TP53,,P53\nASCL1,,\nCDKN2A,,P16\nH3P10,,P16\nEPRS1,EPRS,\n"
    )
    return tmp_path


def test_group_filter_runs_before_deduplicating_remapped_symbols(dictionary):
    app = AppTest.from_string('''
from pathlib import Path
import pandas as pd
import streamlit as st
from survsig_remastered.gene_input import read_gene_list, render_gene_input

expression = pd.DataFrame([[2.0], [1.0]], index=['ASCL1', 'TP53'], columns=['sample'])
rows = read_gene_list(b'Gene,Cluster\\nP53,01\\n(TP53),1\\nASCL1,1\\n', 'grouped.csv')
paths = {name: str(Path.cwd() / f'{name}.csv') for name in (
    'uploaded_gene_clusters', 'not_dictionary_genes', 'not_dataset_genes', 'corrected_genes'
)}
exports = {}
render_gene_input(expression, rows, True, paths, exports)
st.session_state['exports'] = {Path(path).name: result for path, result in exports.items()}
''').run()
    assert not app.exception
    assert app.multiselect(key="cluster_multi").options == ["01", "1"]
    app.multiselect(key="cluster_multi").set_value(["1"]).run()
    assert not app.exception
    exports = app.session_state["exports"]
    assert exports["uploaded_gene_clusters.csv"].table.to_dict("list") == {
        "Samples": ["ASCL1", "TP53"], "Cluster": ["1", "1"],
    }
    assert "corrected_genes.csv" not in exports
    assert not list(dictionary.glob("*.csv"))


def test_manual_input_resolves_historical_expression_symbols_and_ambiguous_names(dictionary):
    app = AppTest.from_string('''
from pathlib import Path
import pandas as pd
import streamlit as st
from survsig_remastered.gene_input import render_gene_input

expression = pd.DataFrame([[4.0], [3.0], [2.0], [1.0]],
                          index=['EPRS', 'ASCL1', 'CDKN2A', 'H3P10'], columns=['sample'])
paths = {name: str(Path.cwd() / f'{name}.csv') for name in (
    'uploaded_gene_clusters', 'not_dictionary_genes', 'not_dataset_genes', 'corrected_genes'
)}
exports = {}
render_gene_input(expression, None, False, paths, exports)
st.session_state['exports'] = {Path(path).name: result for path, result in exports.items()}
''').run()
    app.text_area(key="gl_maker_feature").set_value("eprs1\nASCL1\np16\nunknown").run()
    assert not app.exception
    assert app.selectbox(key="gene_alias:EPRS1").value == "EPRS"
    assert app.selectbox(key="gene_alias:P16").value is None
    assert any(
        table.value["Gene"].tolist() == ["EPRS", "ASCL1"]
        for table in app.dataframe if "Gene" in table.value
    )
    app.selectbox(key="gene_alias:P16").select("CDKN2A").run()
    assert any(
        table.value["Gene"].tolist() == ["EPRS", "ASCL1", "CDKN2A"]
        for table in app.dataframe if "Gene" in table.value
    )
    corrected = app.session_state["exports"]["corrected_genes.csv"].table
    assert corrected.to_dict("list") == {"Input Gene": ["EPRS1", "P16"], "Selected Symbol": ["EPRS", "CDKN2A"]}
    app.text_area(key="gl_maker_feature").set_value("").run()
    assert not app.session_state["exports"]
    assert not list(dictionary.glob("*.csv"))
