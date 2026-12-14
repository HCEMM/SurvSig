"""Cross-view contracts for the Gene List / Gene Clusters enrichment tab."""

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix
from streamlit.testing.v1 import AppTest

from survsig_remastered import ontology, ontology_custom, ontology_runs
from survsig_remastered.ontology_inputs import (
    COHORT,
    SELECTED,
    Inputs,
    Query,
    audit,
    cluster_members,
)
from survsig_remastered.ontology_reference import Reference


def _reference(aspect="BP"):
    symbols = {f"G{i}": (str(i),) for i in range(120)}
    genes = tuple(str(i) for i in range(120))
    return Reference(aspect, "reference", "2026", symbols, genes,
                     (f"{aspect}-A", f"{aspect}-B"), ("First term", "Second term"),
                     csr_matrix(np.array([np.arange(120) < 10, np.arange(120) % 2 == 0], np.int32)))


def _app():
    from types import SimpleNamespace

    import pandas as pd
    import streamlit as st

    from survsig_remastered.ontology import render_ontology

    samples = st.session_state.get("samples", ["S1", "S2"])
    data = SimpleNamespace(cohort="Fixture", cache_token="r1",
                           expression=pd.DataFrame(index=[f"G{i}" for i in range(120)], columns=samples))
    selected = data.expression.iloc[:st.session_state.get("n", 24)]
    genes = pd.DataFrame({"Cluster": ["01"] * 10 + ["1"] * 12}, index=data.expression.index[:22])
    results = SimpleNamespace(genes=genes, gene_clusters_active=st.session_state.get("clustered", True))
    exports = {}
    render_ontology(data, results, selected, exports, active=st.session_state.get("active", True))
    st.session_state["tables"] = {name: result.table for name, result in exports.items()}


def _run(app):
    app.run(timeout=30)
    assert not app.exception, [e.message for e in app.exception]
    assert not app.error
    return app.session_state["tables"]


@pytest.fixture
def view(monkeypatch):
    monkeypatch.setattr(ontology, "load_reference", _reference)
    monkeypatch.setattr(ontology, "reference_revision", lambda aspect: "reference")
    return AppTest.from_function(_app)


def test_list_without_sample_fit_and_threshold_edits_do_not_recompute(view, monkeypatch):
    view.session_state["n"] = 9
    view.session_state["clustered"] = False
    assert not _run(view)
    assert not view.button
    view.session_state["n"] = 10
    assert not _run(view)
    assert view.segmented_control(key="ontology_view").value == "Gene List"
    view.button(key="ontology_apply").click()
    tables = _run(view)
    terms = tables["ontology_go_bp_list_terms.csv"]
    assert set(terms["N"]) == {120}
    assert set(terms["n"]) == {10}
    assert len(terms) == 2 and terms.passes_filters.sum() == 1
    assert tables["ontology_go_bp_list_settings.csv"].at[0, "Background"] == COHORT
    monkeypatch.setattr(ontology_runs, "enrich", lambda *_a, **_kw: pytest.fail("unnecessary calculations"))
    view.selectbox(key="ontology_p").select(0.01)
    assert _run(view)["ontology_go_bp_list_settings.csv"].at[0, "P_cutoff"] == 0.01
    view.session_state["active"] = False
    monkeypatch.setattr(ontology, "load_reference", lambda _: pytest.fail("hidden reference load"))
    assert _run(view)["ontology_go_bp_list_terms.csv"].equals(terms)
    view.session_state["samples"] = ["S1"]
    assert not _run(view)


def test_paged_ontology_search_covers_all_terms_and_preserves_full_csv(view, monkeypatch):
    ref = _reference()
    ref = replace(ref, term_ids=tuple(f"T{i:03}" for i in range(252)), names=tuple(map(str, range(252))),
                  matrix=csr_matrix(np.tile(np.arange(120) < 10, (252, 1)).astype(np.int32)))
    monkeypatch.setattr(ontology, "load_reference", lambda _: ref)
    _run(view)
    view.button(key="ontology_apply").click()
    full = _run(view)["ontology_go_bp_list_terms.csv"]
    assert len(full) == 252 and full.geneID.notna().all()
    page = view.dataframe[-1].value
    assert len(page) == 250 and "geneID" not in page and "EntrezID" not in page
    next(widget for widget in view.selectbox if widget.label == "Results page").select(250)
    pd.testing.assert_frame_equal(_run(view)["ontology_go_bp_list_terms.csv"], full)
    assert view.dataframe[-1].value.ID.tolist() == ["T250", "T251"]
    view.text_input(key="ontology_find_ontology_go_bp_list").set_value("T000")
    pd.testing.assert_frame_equal(_run(view)["ontology_go_bp_list_terms.csv"], full)
    assert view.dataframe[-1].value.ID.tolist() == ["T000"]


def test_list_cluster_switch_and_full_selected_background_including_omissions(view):
    assert not _run(view)
    view.button(key="ontology_apply").click()
    full = _run(view)["ontology_go_bp_list_terms.csv"]
    assert set(full.n) == {24}
    view.segmented_control(key="ontology_view").set_value("Gene Clusters")
    assert not _run(view)
    assert view.multiselect(key="ontology_groups").value == ["01", "1"]
    assert view.selectbox(key="ontology_background").value == COHORT
    view.button(key="ontology_apply").click()
    tables = _run(view)
    cohort = tables["ontology_go_bp_clusters_cohort_terms.csv"]
    assert set(cohort.Cluster) == {"01", "1"} and set(cohort.N) == {120}
    view.selectbox(key="ontology_background").select(SELECTED)
    assert not _run(view)
    view.multiselect(key="ontology_groups").set_value(["01"])
    assert not _run(view)
    view.button(key="ontology_apply").click()
    tables = _run(view)
    terms = tables["ontology_go_bp_clusters_list_terms.csv"]
    assert set(terms.N) == {24} and set(terms.n) == {10}
    mapping = tables["ontology_go_bp_clusters_list_mapping.csv"]
    assert mapping["In query"].sum() == 10 and (mapping.Cluster == "").sum() == 2
    assert len(mapping) == 24
    view.segmented_control(key="ontology_view").set_value("Gene List")
    assert _run(view)["ontology_go_bp_list_terms.csv"].equals(full)
    view.segmented_control(key="ontology_view").set_value("Gene Clusters")
    assert _run(view)["ontology_go_bp_clusters_list_terms.csv"].equals(terms)
    view.session_state["active"] = False
    view.session_state["clustered"] = False
    assert not _run(view)


def test_all_and_kegg_have_distinct_downloads_and_revision_validation(view, monkeypatch):
    _run(view)
    view.selectbox(key="ontology_aspect").select("ALL")
    _run(view)
    view.button(key="ontology_apply").click()
    tables = _run(view)
    all_terms = tables["ontology_go_all_list_terms.csv"]
    assert set(all_terms.Ontology) == {"BP", "CC", "MF"}
    assert len(tables["ontology_go_all_list_settings.csv"]) == 3
    view.selectbox(key="ontology_database").select("KEGG")
    assert not _run(view)
    view.button(key="ontology_apply").click()
    assert "ontology_kegg_list_terms.csv" in _run(view)
    view.session_state["active"] = False
    monkeypatch.setattr(ontology, "reference_revision", lambda _: "replaced")
    assert not _run(view)


def test_reactome_switch_background_cache_and_revision(view, monkeypatch):
    _run(view)
    assert view.selectbox(key="ontology_database").options == [
        "Gene Ontology", "Reactome", "KEGG MEDICUS", "KEGG Pathways", "Custom gene sets"]
    view.selectbox(key="ontology_database").select("REACTOME")
    assert not _run(view)
    assert "GO aspect" not in [s.label for s in view.selectbox]
    view.button(key="ontology_apply").click()
    tables = _run(view)
    assert set(tables["ontology_reactome_list_terms.csv"].Ontology) == {"REACTOME"}
    assert tables["ontology_reactome_list_settings.csv"].at[0, "Revision"] == "reference"
    view.segmented_control(key="ontology_view").set_value("Gene Clusters")
    assert not _run(view)
    view.selectbox(key="ontology_background").select(SELECTED)
    assert not _run(view)
    view.button(key="ontology_apply").click()
    terms = _run(view)["ontology_reactome_clusters_list_terms.csv"]
    assert set(terms.Cluster) == {"01", "1"} and set(terms.N) == {24}
    monkeypatch.setattr(ontology_runs, "enrich", lambda *_a, **_kw: pytest.fail("unnecessary calculations"))
    view.selectbox(key="ontology_p").select(.01)
    assert "ontology_reactome_clusters_list_terms.csv" in _run(view)
    view.selectbox(key="ontology_database").select("GO")
    assert not _run(view)
    view.selectbox(key="ontology_database").select("REACTOME")
    assert "ontology_reactome_clusters_list_terms.csv" in _run(view)
    monkeypatch.setattr(ontology, "load_reference", lambda a: replace(_reference(a), revision="next"))
    assert not _run(view)

    def broken_reference(_):
        raise ValueError("Invalid reference")

    monkeypatch.setattr(ontology, "reference_revision", broken_reference)
    assert not _run(view)
    assert view.selectbox(key="ontology_database").value == "GO"


def test_mapper_uses_only_selected_symbols_and_plain_link(view, monkeypatch):
    def revision(aspect):
        if aspect == "KEGG":
            raise FileNotFoundError
        return "reference"

    monkeypatch.setattr(ontology, "reference_revision", revision)
    assert not _run(view)
    assert not view.code
    view.session_state["ontology_mapper"] = True
    assert not _run(view)
    assert view.code[0].value.splitlines() == [f"G{i}" for i in range(24)]
    assert view.get("link_button")[0].url == "https://www.kegg.jp/kegg/mapper/search.html"
    view.segmented_control(key="ontology_view").set_value("Gene Clusters")
    assert not _run(view)
    assert view.code[0].value.splitlines() == [f"G{i}" for i in range(10)]
    view.selectbox(key="ontology_mapper_group").select("1")
    assert not _run(view)
    assert view.code[0].value.splitlines() == [f"G{i}" for i in range(10, 22)]
    view.multiselect(key="ontology_groups").set_value(["01"])
    assert not _run(view)
    assert view.code[0].value.splitlines() == [f"G{i}" for i in range(10)]
    assert view.session_state["_ontology_session"].cache.size == 0


def test_mapper_can_be_opened_below_local_enrichment_minimum(view):
    view.session_state["n"] = 3
    view.session_state["ontology_mapper"] = True
    assert not _run(view)
    assert view.code[0].value.splitlines() == ["G0", "G1", "G2"]
    assert not view.button
    assert view.get("link_button")[0].url == "https://www.kegg.jp/kegg/mapper/search.html"


def test_absent_pathways_and_expired_hidden_export(view, monkeypatch):
    def revision(aspect):
        if aspect in ("REACTOME", "MEDICUS", "KEGG"):
            raise FileNotFoundError
        return "reference"

    monkeypatch.setattr(ontology, "reference_revision", revision)
    assert not _run(view)
    assert view.selectbox(key="ontology_database").options == ["Gene Ontology", "Custom gene sets"]
    view.button(key="ontology_apply").click()
    assert _run(view)
    view.session_state["active"] = False
    monkeypatch.setattr(ontology_runs, "ML_CACHE_TTL_SECONDS", 0)
    assert not _run(view)


def test_audit_and_empty_results():
    genes = ("G0", "alias", "none", "unknown")
    ref = replace(_reference(), symbols={"G0": ("0", "1"), "alias": ("0",), "none": ("unannotated",)})
    inputs = Inputs("fixture", None, ("S",), genes, genes, ())
    query = Query(inputs, COHORT, (), (("BP", "reference"),))
    with pytest.raises(ValueError):
        replace(query, background=SELECTED)
    info = audit(query, (ref,))
    assert info.mapping.Mapping.tolist() == ["Annotated", "Annotated", "Unannotated", "Unmapped"]
    assert info.counts.loc[0, ["n", "N"]].tolist() == [2, 2]
    assert info.counts.Status.iloc[0] == "Group equals background"
    run = ontology_runs.OntologySession().apply(query, (ref,), info, "BH", 500, (.05, .2), requested=True)
    assert run.table.empty and run.settings.Tested.iloc[0] == 0


def test_reject_stale_clusters():
    groups = SimpleNamespace(gene_clusters_active=True, genes=pd.DataFrame({"Cluster": ["G1"]}, index=["old"]))
    with pytest.raises(ValueError, match="unique selected gene"):
        cluster_members(groups, ("new",))
    groups.gene_clusters_active = False
    assert not cluster_members(groups, ("new",))


def test_session_isolation_and_no_mixed_release(view, monkeypatch):
    _run(view)
    view.button(key="ontology_apply").click()
    assert _run(view)
    other = AppTest.from_function(_app)
    assert not _run(other)
    assert other.session_state["_ontology_session"].cache.size == 0
    monkeypatch.setattr(ontology, "load_reference",
                        lambda aspect: replace(_reference(aspect), revision=aspect))
    view.selectbox(key="ontology_aspect").select("ALL")
    assert not _run(view)
    assert "changed while loading" in view.warning[0].value
    view.session_state["active"] = False
    assert not _run(view)


def test_medicus_exports_and_term_limits(view, monkeypatch):
    metadata = (("Attribution", "Source credit"), ("License", "https://creativecommons.org/licenses/by-sa/4.0/"))
    monkeypatch.setattr(ontology, "load_reference", lambda a: replace(_reference(a), metadata=metadata))
    _run(view)
    view.selectbox(key="ontology_database").select("MEDICUS")
    assert not _run(view)
    assert view.number_input(key="ontology_minimum").value == 10
    view.button(key="ontology_apply").click()
    tables = _run(view)
    assert len(tables) == 3
    assert tables["ontology_kegg_medicus_list_settings.csv"].at[0, "Attribution"] == "Source credit"
    assert len(tables["ontology_kegg_medicus_list_terms.csv"]) == 2
    view.number_input(key="ontology_minimum").set_value(61)
    tables = _run(view)
    assert tables["ontology_kegg_medicus_list_terms.csv"].empty
    assert tables["ontology_kegg_medicus_list_settings.csv"].at[0, "BelowMinSize"] == 2
    assert any("2 below 61" in m.value for m in view.caption)
    view.number_input(key="ontology_maximum").set_value(50)
    assert not _run(view)
    assert view.button(key="ontology_apply").disabled
    view.number_input(key="ontology_minimum").set_value(1)
    assert _run(view)["ontology_kegg_medicus_list_settings.csv"].at[0, "AboveMaxSize"] == 1
    view.segmented_control(key="ontology_view").set_value("Gene Clusters")
    assert not _run(view)
    view.button(key="ontology_apply").click()
    assert "ontology_kegg_medicus_clusters_cohort_terms.csv" in _run(view)


def test_source_reload_replaces_stale_apply_method_on_the_first_click(view, monkeypatch):
    class OldSession:
        current = None
        preview = None

        def get(self, query):
            return None

        def apply(self, query, refs, mapping, method, maximum, cutoffs, *, requested):
            pytest.fail("The old method cannot accept the new minimum argument")

    metadata = (("Attribution", "Source credit"), ("License", "https://creativecommons.org/licenses/by-sa/4.0/"))
    monkeypatch.setattr(ontology, "load_reference", lambda a: replace(_reference(a), metadata=metadata))
    _run(view)
    view.selectbox(key="ontology_database").select("MEDICUS")
    assert not _run(view)
    view.number_input(key="ontology_minimum").set_value(11)
    view.session_state["_ontology_session"] = OldSession()
    view.button(key="ontology_apply").click()
    tables = _run(view)
    assert tables["ontology_kegg_medicus_list_settings.csv"].at[0, "MinSize"] == 11
    assert isinstance(view.session_state["_ontology_session"], ontology_runs.OntologySession)
    view.session_state["active"] = False
    view.session_state["_ontology_session"] = OldSession()
    assert not _run(view)
    assert "_ontology_session" not in view.session_state


def test_reload_keeps_private_gmt_and_invalidates_only_analysis(custom):
    original = custom.session_state[ontology._CUSTOM]
    custom.session_state["_ontology_session"] = SimpleNamespace(current=None)
    custom.button(key="ontology_apply").click()
    assert "ontology_custom_list_terms.csv" in _run(custom)
    assert custom.session_state[ontology._CUSTOM] is original


def _gmt(prefix="G"):
    def row(label, genes):
        return "\t".join([label, "na", *(prefix + str(gene) for gene in genes)]) + "\n"
    return (row("A", range(1, 13)) + row("B", range(13, 61)) + row("C", [1, 1, 999])).encode()


@pytest.fixture
def custom(view, monkeypatch):
    monkeypatch.setattr(ontology_custom, "symbol_map", lambda: ("hgnc", _reference().symbols))
    _run(view)
    view.selectbox(key="ontology_database").select("CUSTOM")
    assert not _run(view)
    view.file_uploader(key="ontology_gmt").upload("demo.gmt", _gmt(), "text/plain")
    assert not _run(view)
    return view


def test_custom_private_index_hidden_exports_and_retained_upload(custom, monkeypatch):
    custom.button(key="ontology_apply").click()
    tables = _run(custom)
    assert len(tables) == 3
    info = tables["ontology_custom_list_settings.csv"].iloc[0]
    assert (info.GeneSets, info.DuplicatePairs, info.UnmappedEntries, info.BelowMinSize) == (3, 1, 1, 1)
    assert info.GMT_ID_type == "symbols" and info.N == 60 and info.n == 23
    assert set(tables["ontology_custom_list_terms.csv"].ID) == {"A", "B"}
    other = AppTest.from_function(_app)
    _run(other)
    other.selectbox(key="ontology_database").select("CUSTOM")
    assert not _run(other)
    assert ontology._CUSTOM not in other.session_state
    monkeypatch.setattr(ontology_custom, "parse_gmt", lambda *_a, **_kw: pytest.fail("unnecessary parse"))
    custom.session_state["active"] = False
    assert len(_run(custom)) == 3
    custom.session_state["active"] = True
    assert len(_run(custom)) == 3
    custom.segmented_control(key="ontology_view").set_value("Gene Clusters")
    assert not _run(custom)
    custom.selectbox(key="ontology_background").select(SELECTED)
    assert not _run(custom)
    custom.button(key="ontology_apply").click()
    frame = _run(custom)["ontology_custom_clusters_list_terms.csv"]
    assert set(frame.N) == {23} and set(frame.Cluster) == {"01", "1"}
    custom.session_state["active"] = False
    monkeypatch.setattr(ontology_custom, "symbol_map", lambda: ("changed", _reference().symbols))
    assert not _run(custom)


def test_custom_replacement_format_errors_and_removal(custom):
    custom.button(key="ontology_apply").click()
    assert _run(custom)
    custom.file_uploader(key="ontology_gmt").set_value(("demo.gmt", b"malformed", "text/plain"))
    assert not _run(custom)
    assert "separated by tabs" in custom.warning[0].value
    assert not custom.session_state["_ontology_session"].runs
    assert not custom.session_state["_ontology_session"].cache.size
    custom.file_uploader(key="ontology_gmt").set_value(("demo.gmt", _gmt(""), "text/plain"))
    assert not _run(custom)
    assert "Entrez" in custom.warning[0].value
    custom.selectbox(key="ontology_custom_ids").select("entrez")
    assert not _run(custom)
    custom.button(key="ontology_apply").click()
    assert _run(custom)["ontology_custom_list_settings.csv"].at[0, "GMT_ID_type"] == "entrez"
    custom.file_uploader(key="ontology_gmt").clear()
    assert not _run(custom)
    assert ontology._CUSTOM not in custom.session_state


def test_custom_ttl_and_dictionary_change(monkeypatch):
    source = ontology_custom.CustomGMT("demo.gmt", _gmt())
    monkeypatch.setattr(ontology_custom, "symbol_map", lambda: ("hgnc", _reference().symbols))
    ref = source.load("symbols")
    assert not ref.matrix.data.flags.writeable
    assert source.load("symbols") is ref
    assert source.revision("entrez") != ref.revision
    monkeypatch.setattr(ontology_custom, "ML_CACHE_TTL_SECONDS", 0)
    assert source.load("symbols") is not ref
    monkeypatch.setattr(ontology_custom, "symbol_map", lambda: ("new", _reference().symbols))
    assert source.load("symbols").revision != ref.revision

