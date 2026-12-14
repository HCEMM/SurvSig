"""Cross-view contracts for Single Gene and the global sample selector."""

from dataclasses import replace

import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered.cohort import CohortData
from survsig_remastered.gene_expression import expression_revision
from survsig_remastered.ssgsea_plots import jitter_plot, profile_plot, scan_plot


def test_expression_identity_tracks_the_actual_samples_genes_and_source_only():
    ids = pd.Index(["S1", "S2", "S3", "S4"])
    expr = pd.DataFrame(np.arange(8).reshape((2, 4)), index=["A", "B"], columns=ids)
    data = CohortData("cohort", expr, pd.DataFrame(index=ids),
                      pd.DataFrame({"Time": [1], "Status": [0]}, index=ids[:1]), "OS", (), "source")
    revision = expression_revision(data, "A")
    assert revision == expression_revision(replace(data, endpoint="DFI"), "A")
    assert revision != expression_revision(data, "B")
    assert revision != expression_revision(replace(data, cache_token="new-source"), "A")
    assert revision != expression_revision(replace(data, expression=expr.iloc[::-1]), "A")
    assert revision != expression_revision(data.for_samples(ids[::-1]), "A")
    assert expression_revision(data.for_samples(ids[:2]), "A") != expression_revision(data.for_samples(ids[2:]), "A")
    direct = replace(data, cache_token=None)
    assert expression_revision(direct, "A") != expression_revision(replace(direct, expression=expr + 5), "A")


def test_gene_profiles_use_expression_labels_and_show_endpoint_exclusions():
    profile = pd.DataFrame({
        "Expression": [1., 3., 2.], "Cluster": ["Low", "High", "Intermediate"],
        "Included": [False, True, False], "Exclusion": ["missing OS", "", "Intermediate excluded"],
    }, index=["sample1", "sample2", "sample3"])
    for builder in (profile_plot, jitter_plot):
        fig = builder(profile, (1.5, 2.5), {"Low": "blue", "Intermediate": "green", "High": "red"}, True)
        assert fig.layout.yaxis.title.text == "Expression"
        assert [trace.customdata[0] for trace in fig.data] == ["missing OS", "Intermediate excluded", "included"]
        for trace in fig.data:
            assert "Expression" in trace.hovertemplate and "%{customdata}" in trace.hovertemplate
            assert list(trace.y) == [profile.Expression[trace.text[0]]]
        assert fig.data[1].marker.symbol == "circle-open"
    scan = pd.DataFrame({"Threshold_Percentage": [10, 50], "Threshold_Value": [1.2, 2.],
                         "P_Value": [.1, .2], "P_Value_FDR": [.2, .2]})
    plot = scan_plot(scan, unit="Expression")
    assert "Expression cutoff" in plot.data[0].hovertemplate
    assert "Expression 1.2" in plot.layout.annotations[-1].text


def _app():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.analysis_tabs import legacy_views
    from survsig_remastered.cohort import CohortData
    from survsig_remastered.gene_expression import render_gene_expression
    from survsig_remastered.selection import render_global_subtypes

    ids = pd.Index([f"S{i:02}" for i in range(24)])
    genes = ["A", "TP53", "B", "C"]
    expr = pd.DataFrame(np.random.default_rng(42).normal(size=(4, 24)), index=genes, columns=ids)
    expr.loc["B", "S03"] = np.nan
    meta = pd.DataFrame({"Sex": ["F", "M"] * 12, "Type": ["U"] * 12 + ["V"] * 12}, index=ids)
    survival = pd.DataFrame({"Time": np.arange(22), "Status": [1, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1] * 2}, index=ids[:22])
    if st.session_state.get("no_endpoint"):
        survival = survival.iloc[:0]
    data = CohortData("George-SCLC", expr, meta, survival, st.session_state.get("endpoint", "OS"),
                      ("Sex", "Type"), "source")
    data = render_global_subtypes(data, ("demo",))
    exports = {}
    selected = expr.loc[["B", "C"]] if st.session_state.get("shortlist") else None
    render_gene_expression(data, legacy_views(data), None, selected, exports,
                           active=st.session_state.get("active", True))
    st.session_state["tables"] = {key: value.table for key, value in exports.items()}


def _run(at):
    at.run(timeout=45)
    assert not at.exception, [e.message for e in at.exception]
    assert not at.error, [e.value for e in at.error]
    return at.session_state["tables"]


def test_gene_views_keep_x_until_swap_and_invalidate_hidden_results(monkeypatch):
    from survsig_remastered import gene_compare

    calls = []
    rank = gene_compare.rank_genes

    def counted(*args, **kwargs):
        calls.append(args[1])
        return rank(*args, **kwargs)

    monkeypatch.setattr(gene_compare, "rank_genes", counted)
    at = AppTest.from_function(_app)
    assert not _run(at)
    assert at.selectbox(key="gene_primary").value == "TP53"
    assert at.segmented_control(key="gene_view").value == "Survival"
    at.selectbox(key="gene_surv_method").select("Median")
    _run(at)
    at.button(key="gene_surv_apply").click()
    membership = _run(at)["gene_groups.csv"]
    assert len(membership) == 24 and membership.Included.sum() == 22
    at.segmented_control(key="gene_view").set_value("Compare")
    tables = _run(at)
    assert not calls and "gene_compare_pair.csv" in tables
    at.button(key="gene_compare_scan").click()
    scan = _run(at)["gene_compare_scan.csv"]
    at.selectbox(key="gene_compare_y").select("B")
    tables = _run(at)
    assert tables["gene_compare_pair.csv"].N.iat[0] == 23
    assert tables["gene_compare_scan.csv"].equals(scan)
    assert tables["gene_groups.csv"].equals(membership)
    at.session_state["active"] = False
    assert _run(at)["gene_compare_scan.csv"].equals(scan)
    at.session_state["active"] = True
    at.session_state["endpoint"] = "DFI"
    assert _run(at)["gene_compare_scan.csv"].equals(scan)
    assert calls == ["TP53"]
    at.button(key="gene_compare_swap").click()
    tables = _run(at)
    assert at.selectbox(key="gene_primary").value == "B"
    assert at.selectbox(key="gene_compare_y").value == "TP53"
    assert "gene_groups.csv" not in tables and "gene_compare_scan.csv" not in tables
    assert calls == ["TP53"]


def test_global_filter_changes_both_views_without_a_second_sample_selector():
    at = AppTest.from_function(_app)
    _run(at)
    at.multiselect(key="subtype:('demo',):Sex").set_value(["F"])
    at.selectbox(key="gene_surv_method").select("Median")
    _run(at)
    at.button(key="gene_surv_apply").click()
    membership = _run(at)["gene_groups.csv"]
    assert len(membership) == 12 and membership.Included.sum() == 11
    at.segmented_control(key="gene_view").set_value("Compare")
    _run(at)
    at.button(key="gene_compare_scan").click()
    assert _run(at)["gene_compare_scan.csv"].N.max() == 12
    at.multiselect(key="subtype:('demo',):Sex").set_value(["M"])
    tables = _run(at)
    assert "gene_groups.csv" not in tables and "gene_compare_scan.csv" not in tables
    assert tables["gene_compare_samples.csv"].index.intersection(membership.index).empty
    at.multiselect(key="subtype:('demo',):Type").set_value(["U"])
    assert len(_run(at)["gene_compare_samples.csv"]) == 18
    at.radio(key="subtype_mode:('demo',)").set_value("AND")
    assert not _run(at)
    assert any("at least 8" in message.value for message in at.warning)


def test_no_endpoint_defaults_to_compare_and_distribution_opens_on_request():
    at = AppTest.from_function(_app)
    at.session_state["no_endpoint"] = True
    at.session_state["shortlist"] = True
    assert "gene_compare_pair.csv" in _run(at)
    assert at.segmented_control(key="gene_view").value == "Compare"
    assert len(at.selectbox(key="gene_primary").options) == 4
    assert not any(item.key == "gene_distribution_field" for item in at.selectbox)
    at.selectbox(key="gene_shortlist").select("C")
    _run(at)
    at.button(key="gene_use_shortlist").click()
    at.session_state["gene_distribution"] = True
    _run(at)
    assert at.selectbox(key="gene_primary").value == "C"
    assert at.selectbox(key="gene_distribution_field").value == "Monochrome"
    at.selectbox(key="gene_distribution_field").select("Sex")
    _run(at)
    assert at.selectbox(key="gene_distribution_field").value == "Sex"
    assert any("gene_plot_distribution" in fig.proto.id for fig in at.get("plotly_chart"))
