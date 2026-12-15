"""Independent Finder sample filters, one-time copy and cohort cache reuse."""
from dataclasses import replace

import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered import finder_reference, selection
from survsig_remastered.cohort import CohortData


def _lung(name="George-SCLC"):
    columns = list("abcdef")
    values = pd.DataFrame([[2., 4., 3., 1., 0., 2.]], columns=columns, index=["G"])
    fields = pd.DataFrame({"A": ["a", "b", "b", "a", "a", "b"],
                           "B": ["u", "u", "v", None, "v", None]}, index=columns)
    return CohortData(name, values, fields, pd.DataFrame(columns=["Time", "Status"]),
                      "OS", ("A", "B"), "r1")


def _panel(data, filters, tmp_path):
    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.finder_reference import select_reference
if st.toggle("Visible", key="visible", value=True):
    local = {}
    source = select_reference(st.session_state.active, st.session_state.root,
                              st.session_state.basis, st.session_state.filters,
                              reference_filters=local)
    st.session_state.source = source
    st.session_state.local = local
""")
    app.session_state.active = data
    app.session_state.basis = data.cohort
    app.session_state.filters = filters
    app.session_state.root = tmp_path
    return app.run()


def test_snapshot_replaces_old_choices_and_survives_hidden_finder(tmp_path, monkeypatch):
    whole = _lung()
    monkeypatch.setattr(finder_reference, "cached_cohort", lambda *args: whole)
    filters = {"combine_fields": "AND", "filter: A": ["a"], "filter: B": [None]}
    app = _panel(whole.for_samples(pd.Index(["d"])), filters, tmp_path)
    assert not app.exception and app.session_state.source is whole
    assert app.multiselect[1].options == ["u (2)", "v (2)", "(Missing) (2)"]
    app.button(key="gf_copy_sidebar").click().run()
    assert not app.exception and not app.warning
    assert app.session_state.local == filters
    assert app.multiselect[1].values == ["(Missing) (2)"]
    assert app.session_state.source.expression.columns.tolist() == ["d"]
    app.toggle(key="visible").set_value(False).run()
    app.session_state.filters = {"combine_fields": "OR", "filter: A": ["b"]}
    app.session_state.active = whole.for_samples(pd.Index(list("bcf")))
    app.toggle(key="visible").set_value(True).run()
    assert app.session_state.source.expression.columns.tolist() == ["d"]
    app.button(key="gf_copy_sidebar").click().run()
    assert app.session_state.source.expression.columns.tolist() == list("bcf")
    assert app.session_state.local == app.session_state.filters
    app.multiselect(key="subtype:('finder_reference', 'George-SCLC'):A").select("a").run()
    assert app.session_state.filters["filter: A"] == ["b"]
    app.button(key="gf_all_samples").click().run()
    assert app.session_state.local == {"combine_fields": "OR"}
    assert app.session_state.source is whole
    assert not app.exception and not app.warning


def test_copy_transfers_exclusion_and_prevents_cross_cohort_copy(tmp_path, monkeypatch):
    whole = replace(_lung("Rousseaux-Mixed(non-NE)"), endpoint="DFI")
    reduced = whole.for_samples(pd.Index(list("abc")))
    other = _lung()
    calls = []

    def load(root, basis, endpoint, exclude, tumors):
        calls.append((basis, endpoint, exclude))
        if basis == other.cohort:
            return other
        return reduced if exclude else whole

    monkeypatch.setattr(finder_reference, "cached_cohort", load)
    app = _panel(reduced, {"exclude_NTL": True}, tmp_path)
    assert app.session_state.source is whole
    app.button(key="gf_copy_sidebar").click().run()
    assert app.session_state.source is reduced
    assert app.session_state.local["exclude_NTL"]
    app.session_state.basis = other.cohort
    app.run()
    assert not app.exception and app.button(key="gf_copy_sidebar").disabled
    assert app.session_state.source is other
    assert calls == [(whole.cohort, "DFI", False), (whole.cohort, "DFI", True), (other.cohort, "OS", False)]


def _tcga(tmp_path, monkeypatch):
    prep, source = tmp_path / "TCGA_prep", tmp_path / "source_data"
    prep.mkdir()
    source.mkdir()
    monkeypatch.setenv("SURVSIG_COHORT_CACHE_DIR", str(tmp_path / "cache"))
    (prep / "TCGA-CDR_clinical_data.tsv").write_text(
        "bcr_patient_barcode\ttype\tgender\tOS\tOS.time\tPFI\tPFI.time\n"
        "TCGA-AA-0001\tLUAD\tFEMALE\t0\t30\t1\t50\n"
        "TCGA-AA-0002\tCHOL\tFEMALE\t1\t60\t0\t70\n"
        "TCGA-AA-0003\tLUAD\tMALE\t0\t80\t0\t90\n"
        "TCGA-AA-0004\tBRCA\tMALE\t1\t90\t1\t100\n"
    )
    (prep / "TCGAbiolinks_subtypes.tsv").write_text(
        "pan.samplesID\tcancer.type\tSubtype_mRNA\nTCGA-AA-0002-01A\tCHOL\t1\n"
    )
    (source / "tcga_mapped_fillna.csv").write_text(
        "Gene,TCGA-AA-0003,TCGA-AA-0002,TCGA-AA-0001,TCGA-AA-0004\n"
        "tp53,3,7,0,1\negfr,1,,7,3\ncdk1,,3,,\n"
    )


def test_tcga_starts_with_all_types_copies_and_resets_to_all(tmp_path, monkeypatch):
    from survsig_remastered.tcga import tcga_with_endpoint

    _tcga(tmp_path, monkeypatch)
    active = tcga_with_endpoint(selection.tcga_for_filters(tmp_path, ("LUAD",)), "PFI")
    filters = {"tumor_types": ("LUAD",), "combine_fields": "OR", "filter: Gender": ["FEMALE"]}
    app = _panel(active.for_samples(active.expression.columns[-1:]), filters, tmp_path)
    assert not app.exception and app.session_state.source.endpoint == "PFI"
    assert app.session_state.local["tumor_types"] == ("LUAD", "CHOL", "BRCA")
    assert app.session_state.source.expression.shape == (3, 4)
    gender = "subtype:('finder_reference', 'TCGA'):Gender"
    assert set(app.multiselect(key=gender).options) == {"FEMALE (2)", "MALE (2)"}
    app.button(key="gf_copy_sidebar").click().run()
    assert app.session_state.local == filters
    assert set(app.multiselect(key=gender).options) == {"FEMALE (1)", "MALE (1)"}
    pd.testing.assert_frame_equal(app.session_state.active.expression, app.session_state.source.expression)
    app.multiselect(key="gf_tumor_types").set_value([]).run()
    assert app.session_state.source is None and app.info
    app.button(key="gf_all_samples").click().run()
    assert not app.exception and not app.warning
    assert set(app.multiselect(key=gender).options) == {"FEMALE (2)", "MALE (2)"}
    assert app.session_state.source.expression.shape == (3, 4)
    assert app.session_state.filters == filters


def test_tcga_subsets_share_exact_views_and_use_separate_cache_slots(tmp_path, monkeypatch):
    _tcga(tmp_path, monkeypatch)
    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered.selection import render_global_subtypes, tcga_for_filters
from survsig_remastered.finder_reference import select_reference
root = st.session_state.root
tumors = ("LUAD", "CHOL", "BRCA")
data = tcga_for_filters(root, tumors)
filters = {}
active = render_global_subtypes(data, ("TCGA", tumors, False), filters=filters, root=root)
source = select_reference(active, root, "TCGA", filters)
st.session_state.active = active
st.session_state.source = source
""")
    app.session_state.root = tmp_path
    app.run()
    active_key = "subtype:('TCGA', ('LUAD', 'CHOL', 'BRCA'), False):Gender"
    app.multiselect(key=active_key).select("FEMALE").run()
    current = app.session_state.active.expression
    assert current.shape == (3, 2) and app.session_state.source.expression.shape == (3, 4)
    app.button(key="gf_copy_sidebar").click().run()
    assert not app.exception
    assert app.session_state.source.expression is current
    app.multiselect(key=active_key).set_value(["MALE"]).run()
    assert app.session_state.source.expression is current
    assert app.session_state.active.expression is not current
    app.button(key="gf_all_samples").click().run()
    assert app.session_state.source.expression.shape == (3, 4)
    assert app.session_state.active.expression is app.session_state["_filtered_active"][2]


def test_tcga_metadata_does_not_evict_active_and_finder_expression(tmp_path, monkeypatch):
    _tcga(tmp_path, monkeypatch)

    def read_pair():
        result = []
        for tumors in (("LUAD", "CHOL"), ("LUAD", "CHOL", "BRCA")):
            meta = selection.tcga_for_filters(tmp_path, tumors)
            result.append(selection.admitted_tcga(tmp_path, meta, tumors, meta.expression.columns, preview=True))
        return result

    lower, upper = read_pair()
    second_lower, second_upper = read_pair()
    assert second_lower is lower and second_upper is upper
