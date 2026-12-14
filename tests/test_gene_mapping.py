from contextlib import nullcontext
from pathlib import Path
from unittest.mock import Mock

import pandas as pd
import pytest

from survsig_remastered import gene_mapping as gm
from survsig_remastered import numerical_cache
from survsig_remastered.gene_import import read_gene_list


@pytest.fixture
def catalogue(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    path = tmp_path / "source_data" / "approved_symbols_sep.txt"
    path.parent.mkdir()
    path.write_text(
        "approved_symbol,previous_symbol_1,alias_symbol_1\n"
        "TP53,,P53\nASCL1,,\nCDKN2A,,P16\nH3P10,,P16\nEPRS1,EPRS,\n"
        "FOXA2,,HNF3B\nGTF2H2C_2,,\nHOXA@,,\nCCD#,,\n"
    )
    return pd.Index(["ASCL1", "TP53", "CDKN2A", "H3P10", "EPRS", "MT-CO1"])


def test_group_counts_and_conflicts_are_scoped_to_active_groups(catalogue):
    table = pd.DataFrame({
        "Gene": ["TP53", "tp53", "P53", "ASCL1", "MT-CO1", "P16", ""],
        "Group": ["01", "1", "1", "NA", "", "omit", "NA"],
    })
    original = table.copy()
    assert gm.group_options(table, "Group") == {"01": 1, "1": 2, "NA": 1, "OMIT": 1}
    opts = {"cluster_field": "Group", "chosen_groups": ("01", "1", "NA")}
    mapped = gm.map_input(table, "NOT_USED", catalogue, **opts)
    assert mapped.resolved == {"ASCL1": "ASCL1"}
    assert mapped.clusters == {"ASCL1": "NA"}
    assert mapped.report.Status.tolist() == [
        "Cluster conflict", "Cluster conflict", "Cluster conflict", "Selected",
        "Missing cluster", "Cluster not selected", "Missing name",
    ]
    assert mapped.choices == {
        "gene_alias:P53": ("TP53", "Remove gene"),
        "gene_conflict:TP53": ("01", "1", "Remove gene"),
    }
    assert mapped.defaults == {"gene_alias:P53": "TP53", "gene_conflict:TP53": None}
    for action, expected in (("1", "1"), ("01", "01"), ("Remove gene", None)):
        applied = gm.map_input(table, "", catalogue, **opts, decisions={"gene_conflict:TP53": action})
        assert applied.clusters.get("TP53") == expected
        assert ("TP53" in applied.resolved.values()) == bool(expected)
        assert "Cluster conflict" not in set(applied.report.Status)
        if action == "1":
            assert applied.report.Status.tolist()[:3] == ["Other cluster chosen", "Selected", "Duplicate"]
        if action == "Remove gene":
            assert applied.report.Status.tolist()[:3] == ["Removed"] * 3
    filtered = gm.map_input(table, "", catalogue, cluster_field="Group", chosen_groups=("1",))
    assert filtered.clusters == {"TP53": "1"}
    assert "gene_conflict:TP53" not in filtered.choices
    assert "gene_alias:P16" not in filtered.choices
    assert filtered.report.Status.tolist()[:3] == ["Cluster not selected", "Selected", "Duplicate"]
    empty = gm.map_input(table, "", catalogue, cluster_field="Group", chosen_groups=())
    assert not empty.choices and not empty.resolved and not empty.clusters
    pd.testing.assert_frame_equal(table, original)


def test_repeated_inputs_are_audited_in_source_order(catalogue):
    table = pd.DataFrame({"Gene": ["p53", "ASCL1"]}, index=[1, 2])
    manual = "TP53, TP53 / mt-co1\n\neprs1;P16\nFOXA2 HNF3B X X"
    mapped = gm.map_input(table, manual, catalogue)
    assert mapped.resolved == {
        "P53": "TP53", "ASCL1": "ASCL1", "TP53": "TP53", "MT-CO1": "MT-CO1", "EPRS1": "EPRS",
    }
    assert not mapped.clusters
    assert tuple(mapped.missing) == ("FOXA2", "HNF3B")
    assert tuple(mapped.unknown) == ("X",)
    assert mapped.report.Source.tolist() == ["Upload"] * 2 + ["Manual"] * 9
    assert mapped.report.Row.tolist() == [2, 3, 1, 1, 1, 3, 3, 4, 4, 4, 4]
    assert mapped.report.Input.tolist()[:5] == ["p53", "ASCL1", "TP53", "TP53", "mt-co1"]
    assert mapped.report.Mapping.tolist() == [
        "Corrected", "Exact", "Exact", "Exact", "Exact", "Corrected", "Ambiguous",
        "Missing", "Missing", "Unknown", "Unknown",
    ]
    assert mapped.report.Status.tolist() == [
        "Selected", "Selected", "Duplicate", "Duplicate", "Selected", "Selected", "Ambiguous",
        "Absent from cohort", "Absent from cohort", "Unknown name", "Unknown name",
    ]
    assert mapped.choices["gene_alias:P16"] == ("CDKN2A", "H3P10", "Remove gene")
    assert mapped.defaults["gene_alias:P16"] is None
    assert mapped.defaults["gene_alias:EPRS1"] == "EPRS"
    applied = gm.map_input(table, manual, catalogue, decisions={"gene_alias:P16": "H3P10",
                                                               "gene_alias:EPRS1": "Remove gene"})
    assert applied.resolved["P16"] == "H3P10" and "EPRS1" not in applied.resolved
    assert applied.defaults["gene_alias:P16"] == "H3P10"
    assert applied.report.Status.tolist()[5:7] == ["Removed", "Selected"]
    invalid = gm.map_input(None, "P16", catalogue, decisions={"gene_alias:P16": "stale"})
    assert invalid.defaults["gene_alias:P16"] is None and not invalid.resolved
    exact = gm.map_input(None, "P16", catalogue.append(pd.Index(["P16"])))
    assert exact.resolved == {"P16": "P16"} and not exact.choices


def test_group_labels_keep_original_spelling_and_count_unique_input_names(catalogue):
    table = pd.DataFrame({"Gene": ["TP53", "(TP53)", "ASCL1"], "Group": ["Ab ", "aB", "AB"]})
    assert gm.group_options(table, "Group") == {"AB": 2}
    mapped = gm.map_input(table, "", catalogue, cluster_field="Group", slot="demo")
    assert mapped.report["Original cluster"].tolist() == ["Ab", "aB", "AB"]
    assert mapped.report["Input cluster"].tolist() == ["AB"] * 3
    assert mapped.report.Source.tolist() == ["Demo"] * 3
    assert mapped.clusters == {"TP53": "AB", "ASCL1": "AB"}
    table.loc[0, "Gene"] = "TP53 ASCL1"
    with pytest.raises(ValueError, match="one gene per row"):
        gm.map_input(table, "", catalogue, cluster_field="Group")


def test_finder_is_exact_and_case_sensitive_without_aliases(catalogue):
    result = gm.exact_finder_result(pd.Index(["P53", "TP53", "tp53", "TP53", "EPRS1"]), catalogue)
    assert result.report.Source.tolist() == ["Finder"] * 5
    assert result.report.Status.tolist() == [
        "Absent from cohort", "Selected", "Absent from cohort", "Duplicate", "Absent from cohort",
    ]
    assert result.resolved == {"TP53": "TP53"}
    assert result.missing == ("P53", "tp53", "EPRS1")
    assert not result.clusters and not result.choices


@pytest.mark.parametrize("filename", ["list.txt", "list.tsv", "list.csv"])
def test_report_rows_retain_header_and_blank_line_offsets(filename, catalogue):
    table = read_gene_list(b"Gene\nASCL1\n\nTP53\n", filename)
    report = gm.map_input(table, "", catalogue).report
    assert report[["Row", "Input"]].values.tolist() == [[2, "ASCL1"], [4, "TP53"]]


def test_approved_names_with_historical_separators_stay_intact(catalogue):
    rare = ["GTF2H2C_2", "HOXA@", "CCD#"]
    available = catalogue.append(pd.Index(rare))
    table = pd.DataFrame({"Gene": rare, "Group": ["A"] * len(rare)})
    assert gm.group_options(table, "Group") == {"A": 3}
    assert gm.map_input(table, "", available, cluster_field="Group").resolved == dict(zip(rare, rare, strict=True))
    mixed = gm.map_input(None, "(gtf2h2c_2),HOXA@;CCD# / TP53_ASCL1#P53@MT-CO1", available)
    assert mixed.report.Name.tolist() == [*rare, "TP53", "ASCL1", "P53", "MT-CO1"]
    assert not mixed.missing and not mixed.unknown


def test_input_limits_use_distinct_normalized_names_across_sources(catalogue):
    table = pd.DataFrame({"Gene": [f"G{i}" for i in range(3000)]})
    mapped = gm.map_input(table, "G0 g1", catalogue)
    assert len(mapped.unknown) == 3000 and len(mapped.report) == 3002
    with pytest.raises(ValueError, match="3,000"):
        gm.map_input(table, "TP53", catalogue)
    assert gm.map_input(None, "", catalogue).report.empty
    assert gm.exact_finder_result(pd.Index([]), catalogue).report.empty


def test_cache_exact_keys_scope_expiry_and_independent_reports(catalogue, monkeypatch):
    session = {}
    monkeypatch.setattr(gm.st, "session_state", session)
    monkeypatch.setattr(gm.st, "spinner", nullcontext)
    monkeypatch.setattr(gm, "get_script_run_ctx", lambda **_: True)
    monkeypatch.setattr(gm, "_parse", Mock(wraps=gm._parse))
    monkeypatch.setattr(gm, "_lookup", Mock(wraps=gm._lookup))
    monkeypatch.setattr(gm, "_apply", Mock(wraps=gm._apply))
    table = pd.DataFrame({"Gene": ["P16", "ASCL1"], "Cluster": ["B", "A"]})
    assert gm.group_options(table, "Cluster") == {"B": 1, "A": 1}
    result = gm.map_input(table, "", catalogue, cluster_field="Cluster")
    result.report.loc[0, "Status"] = "changed"
    result.resolved.clear()
    same = gm.map_input(table.copy(), "", catalogue.copy(), cluster_field="Cluster")
    assert same.resolved == {"ASCL1": "ASCL1"} and same.report.at[0, "Status"] == "Ambiguous"
    assert gm._parse.call_count == gm._lookup.call_count == gm._apply.call_count == 1
    choice = gm.map_input(table, "", catalogue, cluster_field="Cluster", decisions={"gene_alias:P16": "H3P10"})
    assert choice.clusters == {"H3P10": "B", "ASCL1": "A"}
    assert gm._lookup.call_count == 1 and gm._apply.call_count == 2
    limited = gm.map_input(table, "", catalogue.drop("CDKN2A"), cluster_field="Cluster")
    assert limited.clusters == choice.clusters
    assert gm._lookup.call_count == 2
    path = Path("source_data/approved_symbols_sep.txt")
    path.write_text(path.read_text().replace("H3P10,,P16", "H3P10,,XYZ"))
    revised = gm.map_input(table, "", catalogue.drop("CDKN2A"), cluster_field="Cluster")
    assert revised.missing == ("P16",) and revised.clusters == {"ASCL1": "A"}
    assert gm._parse.call_count == 2 and gm._lookup.call_count == 3
    table.loc[0, "Gene"] = "TP53"
    changed = gm.map_input(table, "", catalogue, cluster_field="Cluster")
    assert changed.clusters == {"TP53": "B", "ASCL1": "A"}
    assert gm._parse.call_count == 3 and gm._lookup.call_count == 4
    finder = gm.map_input(table, "", catalogue, slot="finder-candidates")
    assert finder.report.Source.unique().tolist() == ["Finder candidates"]
    assert gm._parse.call_count == 4 and gm._lookup.call_count == 5
    gm.clear_mapping("finder-candidates")
    assert list(session) == ["_gene_mapping:active"]
    other = {}
    monkeypatch.setattr(gm.st, "session_state", other)
    gm.map_input(table, "", catalogue, cluster_field="Cluster")
    assert gm._lookup.call_count == 6
    monkeypatch.setattr(gm.st, "session_state", session)
    monkeypatch.setattr(numerical_cache, "ML_CACHE_TTL_SECONDS", 0)
    gm.map_input(table, "", catalogue, cluster_field="Cluster")
    assert gm._lookup.call_count == 7


def test_validated_upload_scope_skips_deserialization_and_revalidates_decisions(catalogue, monkeypatch):
    monkeypatch.setattr(gm.st, "session_state", {})
    monkeypatch.setattr(gm.st, "spinner", nullcontext)
    monkeypatch.setattr(gm, "get_script_run_ctx", lambda **_: True)
    records = Mock(wraps=gm._records)
    monkeypatch.setattr(gm, "_records", records)
    table = pd.DataFrame({"Gene": ["P16", "ASCL1"], "Cluster": ["B", "A"]})
    options = dict(input_scope=("upload", b"", "Cluster", "v1", b"all"), cluster_field="Cluster")
    first = gm.map_input(table, "", catalogue, **options)
    first.report.loc[0, "Status"] = "changed"
    second = gm.map_input(table, "", catalogue, **options)
    assert first.revision == second.revision and records.call_count == 1
    assert second.report.Status.iloc[0] == "Ambiguous"
    corrected = gm.map_input(table, "", catalogue, decisions={"gene_alias:P16": "H3P10"}, **options)
    assert corrected.revision != second.revision and corrected.clusters["H3P10"] == "B"
    restricted = gm.map_input(table, "", catalogue, chosen_groups=("A",), **options)
    assert restricted.report.Status.iloc[0] == "Cluster not selected"
    options["input_scope"] = ("upload", b"", "Cluster", "v1", b"subset")
    revised = gm.map_input(table, "", catalogue.drop("CDKN2A"), **options)
    assert revised.clusters == corrected.clusters and revised.revision != first.revision
    assert records.call_count == 4
