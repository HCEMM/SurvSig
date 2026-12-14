"""In-memory GMT input, independent of the installed annotation releases."""

import pytest

from survsig_remastered import ontology_gmt as gmt


SYMBOLS = {"TP53": ("7157",), "RB1": ("5925",), "HOXA@": ("42",), "MULTI": ("7157", "99")}


def test_symbols_are_exact_and_deduplicated_within_each_set_only():
    payload = (
        "\ufeff\r\nα signaling\thttps://example.invalid/path\tTP53\tMULTI\t TP53 \tHOXA@\r\n"
        "set_2\t\tTP53\tRB1\tunmapped\r\n"
        "not covered\tna\ttp53\r\n"
    ).encode()
    parsed = gmt.parse_gmt(payload, SYMBOLS, id_type="symbols")
    assert parsed.names == {"α signaling": "α signaling", "set_2": "set_2"}
    assert parsed.members == {"α signaling": {"7157", "99", "42"}, "set_2": {"7157", "5925"}}
    assert parsed.counts["input_sets"] == 3
    assert parsed.counts["mapped"] == 6 and parsed.counts["unmapped"] == 2
    assert parsed.counts["duplicate_pairs"] == 2 and parsed.counts["empty_sets"] == 1


def test_custom_entrez_members_use_all_hgnc_ids_before_cohort_filtering():
    data = b"Set_1\tna\t7157\t5925\t123456789\t7157\nSet_2\tna\t7157"
    result = gmt.parse_gmt(data, SYMBOLS, id_type="entrez")
    assert result.members == {"Set_1": {"7157", "5925"}, "Set_2": {"7157"}}
    assert result.counts["mapped"] == 4 and result.counts["unmapped"] == 1
    assert result.counts["duplicate_pairs"] == 1
    with pytest.raises(ValueError, match="HGNC"):
        gmt.parse_gmt(b"Set_3\tna\t123456789", SYMBOLS, id_type="entrez")


def test_medicus_uses_msigdb_ids_and_readable_labels_without_links():
    key = "KEGG_MEDICUS_REFERENCE_EGF_EGFR_RAS_ERK_SIGNALING_PATHWAY"
    env = "KEGG_MEDICUS_ENV_FACTOR_METALS_TO_PI3K"
    payload = f"{key}\thttps://example.invalid/{key}\t1\t2\n{env}\tna\t3".encode()
    result = gmt.parse_gmt(payload, {}, id_type="entrez", medicus=True)
    assert result.names[key] == "Reference · EGF EGFR RAS ERK signaling pathway"
    assert "PI3K" in result.names[env] and "_" not in result.names[env]
    assert result.members == {key: {"1", "2"}, env: {"3"}}
    for bad in ("KEGG_ABC", "KEGG_MEDICUS_", "REACTOME_AB", "KEGG_MEDICUS_FOO BAR"):
        with pytest.raises(ValueError, match="KEGG_MEDICUS"):
            gmt.parse_gmt(f"{bad}\tna\t1".encode(), {}, id_type="entrez", medicus=True)
    with pytest.raises(ValueError, match="Entrez"):
        gmt.parse_gmt(payload, SYMBOLS, id_type="symbols", medicus=True)


@pytest.mark.parametrize(("payload", "message"), [
    (b"\xef\xbb\xbf\n\r\n", "empty"),
    (b"test\tna\t\xff", "UTF-8"),
    (b"set_name,na,TP53", "tab"),
    (b"set\tna", "tab"),
    (b"\tna\tTP53", "name"),
    (b"set\tna\tTP53\t\tRB1", "row 1"),
    (b"set\tna\tTP53 RB1", "row 1"),
    (b"set\tna\tNONE\n set \tna\tRB1", "Duplicate"),
    (b"set\tna\tNONE", "HGNC"),
    (b"test\tna\tTP53\t7157", "Entrez"),
    (b"set\tna\tTP53\x00", "row 1"),
])
def test_bad_symbol_gmt_is_rejected_with_actionable_message(payload, message):
    with pytest.raises(ValueError, match=message):
        gmt.parse_gmt(payload, SYMBOLS, id_type="symbols")


@pytest.mark.parametrize("gene", ["TP53", "0", "012", "-1", "3.0", "2e5", "1/2", "hsa:7157", "１２"])
def test_only_positive_decimal_entrez_ids(gene):
    with pytest.raises(ValueError, match="Entrez"):
        gmt.parse_gmt(f"Set\tna\t7157\t{gene}".encode(), SYMBOLS, id_type="entrez")


@pytest.mark.parametrize("name", ["=1+3", "+CMD", " -1", "@test", "<img>", "a\u202eb", "x" * 257,
                                  "[foo](https://example.invalid/)", "https://example.invalid/example"])
def test_untrusted_names_are_rejected_without_echoing_user_content(name):
    with pytest.raises(ValueError) as error:
        gmt.parse_gmt(f"{name}\tna\tTP53".encode(), SYMBOLS, id_type="symbols")
    assert name not in str(error.value)


def test_limits_include_unmapped_sets_and_repeated_or_expanded_members(monkeypatch):
    with pytest.raises(ValueError, match="10 MiB"):
        gmt.parse_gmt(b"x" * (gmt.MAX_BYTES + 1), SYMBOLS, id_type="symbols")
    monkeypatch.setattr(gmt, "MAX_SETS", 1)
    with pytest.raises(ValueError, match="sets"):
        gmt.parse_gmt(b"A\tna\tUNK\nB\tna\tTP53", SYMBOLS, id_type="symbols")
    monkeypatch.setattr(gmt, "MAX_MEMBERS", 1)
    for line in (b"A\tna\tUNK\tUNK", b"A\tna\tMULTI"):
        with pytest.raises(ValueError, match="limit"):
            gmt.parse_gmt(line, SYMBOLS, id_type="symbols")
    with pytest.raises(ValueError, match="row 1"):
        gmt.parse_gmt(b"A\tna\t" + b"\t" * 100_001, SYMBOLS, id_type="symbols")
    with pytest.raises(ValueError, match="format"):
        gmt.parse_gmt(b"A\tna\tTP53", SYMBOLS, id_type="unknown")
