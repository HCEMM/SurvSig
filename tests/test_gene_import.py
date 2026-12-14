"""Format detection, content identity and session-local gene import controls."""

from io import BytesIO
from struct import pack

import pandas as pd
import pytest
from openpyxl import Workbook
from streamlit.testing.v1 import AppTest

from survsig_remastered import gene_import as imp
from survsig_remastered.gene_mapping import map_input


def _workbook():
    book = Workbook()
    book.active.append(["Symbol", "Class"])
    book.active.append(["TP53", "01"])
    book.create_sheet("Other").append(["RB1", "NA"])
    stream = BytesIO()
    book.save(stream)
    return stream.getvalue()


@pytest.mark.parametrize("filename,sep", [
    ("genes.CSV", ";"), ("genes.csv", "\t"), ("genes.tsv", ","),
    ("genes.TXT", ";"), ("genes.txt", ","), ("genes.txt", "\t"),
])
def test_detection_keeps_gene_and_cluster_separate(filename, sep):
    content = f'\ufeffGene{sep}Cluster\nTP53{sep}01\n"ASCL1"{sep}NA\n'.encode()
    rows = imp.read_gene_list(content, filename)
    assert rows.to_dict("list") == {"Gene": ["TP53", "ASCL1"], "Cluster": ["01", "NA"]}
    assert imp.group_columns(rows) == ["Cluster"]


def test_free_text_override_and_explicit_header_rules():
    data = b"TP53,ASCL1\nMT-CO1,HLA-DRA\n"
    plain = imp.read_gene_list(data, "list.csv", delimiter="Free text")
    assert imp.combine_gene_names(*plain.Gene) == ["TP53", "ASCL1", "MT-CO1", "HLA-DRA"]
    table = imp.read_gene_list(data, "list.txt", delimiter="Comma", header="No header")
    assert table.columns.tolist() == ["Gene", "Column 2"]
    assert table["Gene"].tolist() == ["TP53", "MT-CO1"]
    titled = imp.read_gene_list(data, "list.csv", header="First row")
    assert titled.columns.tolist() == ["TP53", "ASCL1"]


def test_parse_errors_and_preserved_tokens():
    with pytest.raises(ValueError, match="unique"):
        imp.read_gene_list(b"Gene;gene\nASCL1;ASCL1", "list.csv")
    with pytest.raises(ValueError, match="UTF-8"):
        imp.read_gene_list(b"\xff", "list.tsv")
    assert imp.gene_tokens("tp53", "TP53, ASCL1") == ["TP53", "TP53", "ASCL1"]


def test_long_free_text_record_and_cr_line_endings():
    line = b"ASCL1 " * 25000
    assert imp.read_gene_list(line, "list.txt").iloc[0, 0].encode() == line
    assert imp.read_gene_list(b"Gene;Cluster\rTP53;01\r", "list.csv").iloc[0].tolist() == ["TP53", "01"]


@pytest.mark.parametrize("filename,line", [
    ("list.txt", b"Gene\nASCL1\n\nTP53"),
    ("list.csv", b"Gene;Class\nASCL1;1\n\nTP53;2"),
])
def test_mapping_can_recover_source_row_numbers_across_blank_lines(filename, line, symbol_dictionary):
    for leading in [0, 1]:
        rows = imp.read_gene_list(b"\n" * leading + line, filename)
        assert rows.Gene.tolist() == ["ASCL1", "TP53"]
        report = map_input(rows, "", pd.Index(["ASCL1", "TP53"])).report
        assert report.Row.tolist() == [2 + leading, 4 + leading]


def test_excel_report_preserves_source_row_numbers_and_leading_zeroes(symbol_dictionary):
    book = Workbook()
    for row in [["Gene", "Class"], ["ASCL1", "01"], [], ["TP53", "1"]]:
        book.active.append(row)
    stream = BytesIO()
    book.save(stream)
    rows = imp.read_gene_list(stream.getvalue(), "genes.xlsx")
    report = map_input(rows, "", pd.Index(["ASCL1", "TP53"]), cluster_field="Class").report
    assert report.Row.tolist() == [2, 4]
    assert report["Input cluster"].tolist() == ["01", "1"]


def test_legacy_excel_preserves_cluster_text():
    # A small BIFF2 worksheet with text cells, without an extra Excel writer.
    def record(kind, data=b""):
        return pack("<HH", kind, len(data)) + data

    content = record(9, pack("<HH", 2, 16))
    for i, row in enumerate(((b"Gene", b"Cluster"), (b"TP53", b"01"), (b"ASCL1", b"NA"))):
        for j, text in enumerate(row):
            content += record(4, pack("<HH3xB", i, j, len(text)) + text)
    rows = imp.read_gene_list(content + record(10), "genes.xls")
    assert rows.to_dict("list") == {"Gene": ["TP53", "ASCL1"], "Cluster": ["01", "NA"]}


def _panel():
    from types import SimpleNamespace

    import streamlit as st

    from survsig_remastered.gene_import import load_gene_upload

    session = st.session_state
    upload = None
    if session.value is not None:
        upload = SimpleNamespace(name=session.filename, getvalue=lambda: session.value)
    try:
        session.rows, session.revision = load_gene_upload(
            upload, slot=session.slot, visible=session.visible, demo=session.slot == "demo",
        )
    except ValueError as error:
        session.rows, session.revision = None, ""
        st.error(str(error))


def _app(value, name="genes.csv", visible=True):
    app = AppTest.from_function(_panel)
    app.session_state.value = value
    app.session_state.filename = name
    app.session_state.visible = visible
    app.session_state.slot = "active"
    app.run(timeout=10)
    assert not app.exception
    return app


def _picker(app, label):
    return next(widget for widget in app.selectbox if widget.label == label)


def _track_reads(monkeypatch):
    reads = []
    parser = imp.read_gene_list

    def counted(*args, **kwargs):
        reads.append(args[1])
        return parser(*args, **kwargs)

    monkeypatch.setattr(imp, "read_gene_list", counted)
    return reads


def test_excel_cache_invalidation_and_retained_switches(monkeypatch):
    reads = _track_reads(monkeypatch)
    app = _app(_workbook(), "genes.xlsx", visible=False)
    assert not app.dataframe and not app.selectbox
    assert app.session_state.rows["Class"].tolist() == ["01"]
    revision = app.session_state.revision
    app.session_state.filename = "same.xlsx"
    app.session_state.visible = True
    app.run()
    assert app.session_state.revision == revision
    assert len(app.dataframe) == 1 and len(reads) == 1
    _picker(app, "Worksheet").select("Other").run()
    assert len(reads) == 2 and app.session_state.revision != revision
    assert app.session_state.rows.iloc[0].tolist() == ["RB1", "NA"]
    app.session_state.visible = False
    app.run()
    assert app.session_state.rows.iloc[0].tolist() == ["RB1", "NA"]
    assert not app.selectbox
    app.session_state.slot = "finder-candidates"
    app.session_state.value = None
    app.run()
    assert app.session_state.rows is None
    app.session_state.slot = "active"
    app.session_state.visible = True
    app.run()
    assert _picker(app, "Worksheet").value == "Other"
    assert app.session_state.rows.iloc[0].tolist() == ["RB1", "NA"]
    assert len(reads) == 2
    app.button[0].click().run()
    assert app.session_state.rows is None and app.session_state.revision == ""


def test_new_content_resets_menus_invalid_input_cannot_revive_old_list(monkeypatch):
    reads = _track_reads(monkeypatch)
    app = _app(b"Class;Gene;Extra\n01;TP53;RB1\n")
    assert app.session_state.rows.columns[0] == "Gene"
    original = app.session_state.revision
    _picker(app, "Gene column").select("Extra").run()
    assert app.session_state.rows.iloc[0, 0] == "RB1"
    assert app.session_state.revision != original and len(reads) == 1
    _picker(app, "Header").select("No header").run()
    assert len(reads) == 2
    assert len(app.session_state.rows) == 2
    app.session_state.value = b"Gene;Class\nASCL1;1\n"
    app.run()
    assert _picker(app, "Header").value == "Auto"
    assert app.session_state.rows.iloc[0].tolist() == ["ASCL1", "1"]
    assert len(reads) == 3 and app.session_state.revision != original
    app.session_state.value = b""
    app.run()
    assert app.error and app.session_state.rows is None
    app.session_state.value = None
    app.run()
    assert app.session_state.rows is None


def test_streamlit_file_id_skips_reads_only_inside_the_same_slot(monkeypatch):
    from types import SimpleNamespace
    from unittest.mock import Mock

    monkeypatch.setattr(imp.st, "session_state", {})
    reader = Mock(return_value=b"Gene\nASCL1")
    upload = SimpleNamespace(name="genes.csv", file_id="first", getvalue=reader)
    first = imp._source(upload, "active")
    assert imp._source(upload, "active") is first
    assert reader.call_count == 1
    assert imp._source(upload, "finder-candidates") is not first
    upload.file_id = "re-upload"
    assert imp._source(upload, "active") is first
    assert reader.call_count == 3
    upload.file_id = "replacement"
    reader.return_value = b"Gene\nINSM1"
    assert imp._source(upload, "active").identity != first.identity
    assert reader.call_count == 4


def test_cache_limits_and_isolation(monkeypatch):
    reads = _track_reads(monkeypatch)
    content = b"Gene,Cluster\nTP53,A"
    app = _app(content)
    other = _app(content)
    assert len(reads) == 2
    assert app.session_state.rows is not other.session_state.rows
    monkeypatch.setattr(imp, "ML_CACHE_TTL_SECONDS", 0)
    app.run()
    assert len(reads) == 3
    monkeypatch.setattr(imp, "_MAX_TABLE_BYTES", 1)
    app.run()
    monkeypatch.setattr(imp, "ML_CACHE_TTL_SECONDS", 86400)
    app.run()
    assert len(reads) == 5
    assert app.session_state.rows.iloc[0, 0] == "TP53"


def test_symbol_column_preferred_to_generic_id_and_ambiguous_headers_require_review():
    app = _app(b"ID;Gene symbol;Class\n42;TP53;01")
    assert app.session_state.rows.iloc[0, 0] == "TP53"
    app.session_state.value = b"Class;Marker;Value\n01;TP53;7"
    app.run()
    assert app.session_state.rows is None and app.error and app.dataframe
    _picker(app, "Gene column").select("Marker").run()
    assert app.session_state.rows.iloc[0, 0] == "TP53"
    assert not app.error


def test_blank_first_sheet_can_be_replaced_and_preview_keeps_only_five_rows():
    book = Workbook()
    sheet = book.create_sheet("Genes")
    sheet.append(["Gene"])
    for i in range(10):
        sheet.append([f"Gene{i}"])
    stream = BytesIO()
    book.save(stream)
    app = _app(stream.getvalue(), "genes.xlsx")
    assert app.error
    _picker(app, "Worksheet").select("Genes").run()
    assert not app.error and len(app.session_state.rows) == 10
    assert len(app.dataframe[0].value) == 5


def test_legacy_first_column_and_single_column_fallback():
    app = _app(b"Marker;Cluster;Mean\nTP53;A;7\n")
    assert app.session_state.rows.columns[0] == "Marker"
    assert app.session_state.rows.iloc[0, 0] == "TP53"
    app.session_state.value = b"Class\nTP53\n"
    app.run()
    assert app.session_state.rows.iloc[0, 0] == "TP53"


@pytest.mark.parametrize("filename", ["list.txt", "list.csv", "list.tsv"])
def test_repeated_rows_guard_preserves_header_and_never_truncates(filename, monkeypatch):
    monkeypatch.setattr(imp, "MAX_GENE_ENTRIES", 10)
    entries = b"TP53\n" * 10
    assert len(imp.read_gene_list(b"Gene\n" + entries, filename)) == 10
    for header in (b"", b"Gene\n"):
        with pytest.raises(ValueError, match="including repeats"):
            imp.read_gene_list(header + entries + b"TP53\n", filename)


def test_repeated_entries_across_sources_and_single_large_lines(symbol_dictionary):
    duplicate = "TP53 " * imp.MAX_GENE_ENTRIES
    assert imp.combine_gene_names(duplicate) == ["TP53"]
    with pytest.raises(ValueError, match="100,000"):
        imp.combine_gene_names(duplicate, "TP53")
    with pytest.raises(ValueError, match="100,000"):
        map_input(pd.DataFrame({"Gene": ["TP53"]}), duplicate, pd.Index(["TP53"]))
    with pytest.raises(ValueError, match="100,000"):
        map_input(None, "TP53_" * (imp.MAX_GENE_ENTRIES + 1), pd.Index(["TP53"]))


def test_empty_input_does_not_require_a_gene_dictionary(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    result = map_input(None, "   \n\t", pd.Index(["TP53"]))
    assert result.report.empty and result.resolved == {} and result.choices == {}
