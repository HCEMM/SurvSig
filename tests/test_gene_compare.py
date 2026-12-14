"""Verify gene candidate families, display scaling and Streamlit action boundaries."""

from io import BytesIO
from unittest.mock import Mock
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.multitest import multipletests
from streamlit.testing.v1 import AppTest

from survsig_remastered import (
    correlation,
    gene_compare,
    numerical_cache,
    ssgsea_compare,
)
from survsig_remastered.results_export import build_result_zip


@pytest.mark.parametrize("method, reference", [("Pearson", stats.pearsonr), ("Spearman", stats.spearmanr)])
@pytest.mark.parametrize("target_row", [0, 3, 5])
def test_scan_omits_primary_before_bh_and_reranks_each_finite_pair(method, reference, target_row):
    expr = pd.DataFrame([
        [2, 1, 2, 6, 8, 3, 5, 6, 2],
        [4, 2, 1, 3, 7, 6, np.nan, 2, 5],
        [4, 2, 1, 3, 7, 6, np.inf, 2, 5],
        [4, 4, 4, 4, 4, 4, 4, 4, 4],
        [2, 1, 3, 4, 3, 7, 6, np.nan, 9],
        [3, 2, 1, np.nan, 8, 7, 6, 7, 3],
    ], index=["A", "Z", "B", "Constant", "D", "X"])
    order = expr.index.drop("X").insert(target_row, "X")
    expr = expr.reindex(order)
    ranked, candidates = gene_compare.rank_genes(expr, "X", method)
    table = correlation.scan_correlations(expr, expr.loc["X"], method, block_size=2, exclude="X")
    assert candidates == 5 and table.index.tolist() == list(order.drop("X"))
    assert len(ranked) == 4 and set(ranked.Y) == {"A", "B", "D", "Z"}
    assert ranked.Y.tolist().index("B") < ranked.Y.tolist().index("Z")
    p = []
    for row in ranked.itertuples():
        pairs = expr.loc[["X", row.Y]].T
        pairs = pairs.loc[np.isfinite(pairs).all(axis=1)]
        r, prob = reference(pairs["X"], pairs[row.Y])
        assert row.N == len(pairs)
        assert row.Correlation == pytest.approx(r)
        assert row.P_Value == pytest.approx(prob)
        p.append(prob)
    np.testing.assert_allclose(ranked.P_Value_FDR, multipletests(p, method="fdr_bh")[1])
    assert ranked.P_Value.is_monotonic_increasing
    pd.testing.assert_frame_equal(ranked.set_index("Y"), table.loc[ranked.Y], check_names=False)


def _app():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.analysis_tabs import legacy_views
    from survsig_remastered.cohort import CohortData
    from survsig_remastered.gene_compare import render_gene_compare
    from survsig_remastered.gene_expression import expression_revision

    state = st.session_state
    names = [f"G{i}" for i in range(state.get("count", 6))]
    ids = pd.Index([f"S{i}" for i in range(12)])
    rng = np.random.default_rng(state.get("seed", 229))
    expr = pd.DataFrame(rng.random((len(names), len(ids))), index=names, columns=ids)
    if len(names) >= 4:
        expr.loc["G0", "S0"] = np.nan
        expr.loc["G1", "S1"] = np.inf
        expr.loc["G3"] = 7.
    if state.get("other_ids"):
        ids = ids[::-1]
        expr = expr.loc[:, ids]
    meta = pd.DataFrame({"Histology": ["A", "B", "NA_Smoker"] * 4}, index=ids)
    surv = pd.DataFrame({"Time": [], "Status": []}, index=ids[:0])
    data = CohortData("George-SCLC", expr, meta, surv, state.get("endpoint", "OS"), ("Histology",),
                      state.get("source", "revision"))
    clusters = None
    if state.get("clustered"):
        clusters = pd.DataFrame({"Cluster": ["S1", "S2"] * 5}, index=ids[1:11][::-1])
    gene = st.selectbox("Primary gene", names, key="gene_primary", persist_state="page")
    tables = {}
    render_gene_compare(data, legacy_views(data), clusters, gene, expression_revision(data, gene),
                        tables, active=state.get("opened", True))
    state.tables = tables


def _run(at):
    at.run(timeout=45)
    assert not at.exception
    assert not at.error, [item.value for item in at.error]
    return {key: value.table for key, value in at.session_state.tables.items()}


def test_compare_uses_full_profiles_for_z_but_the_same_pairs_for_all_three_plots(monkeypatch):
    pair = Mock(wraps=correlation.correlate)
    groups = Mock(wraps=correlation.group_comparisons)
    monkeypatch.setattr(correlation, "correlate", pair)
    monkeypatch.setattr(correlation, "group_comparisons", groups)
    at = AppTest.from_function(_app)
    at.session_state.seed = 190
    before = _run(at)
    assert pair.call_count == 1 and groups.call_count == 2
    sample = before["gene_compare_samples.csv"]
    assert len(sample) == 12 and sample.Included.sum() == 10
    assert sample.loc["S0", "Excluded reason"] == "Non-finite X"
    assert sample.loc["S1", "Excluded reason"] == "Non-finite Y"
    assert (sample.Group == "Missing").sum() == 4
    assert len(at.get("plotly_chart")) == 3
    assert "gene_compare_scan.csv" not in before
    at.toggle(key="gene_compare_zscore").set_value(True)
    at.selectbox(key="gene_compare_stars").select("BH-adjusted p")
    at.number_input(key="gene_marker_size:compare_scatter").set_value(14.)
    after = _run(at)
    assert pair.call_count == 1 and groups.call_count == 2
    shown = after["gene_compare_samples.csv"]
    for axis in "XY":
        finite = sample.loc[np.isfinite(sample[axis]), axis]
        z = (finite - finite.mean()) / finite.std(ddof=0)
        pd.testing.assert_series_equal(shown[axis], sample[axis])
        np.testing.assert_allclose(shown.loc[z.index, axis + "_display"], z)
        table = after[f"gene_compare_groups_{axis.lower()}.csv"]
        row = table.iloc[0]
        assert row.N_1 + row.N_2 == 6 and row.BH_tests == 1
        assert row.Median_1 == pytest.approx(z.loc[shown.Included & shown.Group.eq(row.Group_1)].median())
        assert row.Median_1_original == before[f"gene_compare_groups_{axis.lower()}.csv"].Median_1.iat[0]
    at.selectbox(key="gene_compare_y").select("G3")
    constant = _run(at)
    assert np.isnan(constant["gene_compare_pair.csv"].Correlation.iat[0])
    assert constant["gene_compare_pair.csv"].Y_display_unit.iat[0] == "Expression"
    assert len(at.get("plotly_chart")) == 3


def test_full_numeric_scan_first_thousand_and_swap(monkeypatch):
    spy = Mock(wraps=correlation.scan_correlations)
    monkeypatch.setattr(correlation, "scan_correlations", spy)
    at = AppTest.from_function(_app)
    at.session_state.count = 1008
    _run(at)
    assert at.selectbox(key="gene_compare_y").value == "G501"
    at.selectbox(key="gene_compare_y").select("G2")
    at.button(key="gene_compare_scan").click()
    tables = _run(at)
    scan = tables["gene_compare_scan.csv"]
    assert len(scan) == 1006 and scan.BH_tests.eq(1006).all() and scan.Candidates.eq(1007).all()
    assert scan.X.eq("G0").all() and "G0" not in set(scan.Y)
    preview = next(table.value for table in at.dataframe if "P_Value_FDR" in table.value and "Y" in table.value)
    pd.testing.assert_frame_equal(preview, scan[preview.columns].head(1000), check_dtype=False)
    with ZipFile(BytesIO(build_result_zip(None, tables=at.session_state.tables))) as archive:
        full = pd.read_csv(archive.open("gene_compare_scan.csv"), float_precision="round_trip")
        pd.testing.assert_frame_equal(full, scan, check_dtype=False)
    for partner in ("G2", "G1", "G9"):
        at.selectbox(key="gene_compare_y").select(partner)
        pair = _run(at)["gene_compare_pair.csv"].iloc[0]
        assert pair.Y == partner and pair.P_Value_FDR == scan.set_index("Y").at[partner, "P_Value_FDR"]
    assert spy.call_count == 1
    at.button(key="gene_compare_swap").click()
    swapped = _run(at)
    assert "gene_compare_scan.csv" not in swapped and "P_Value_FDR" not in swapped["gene_compare_pair.csv"]
    assert at.selectbox(key="gene_primary").value == "G9"
    assert at.selectbox(key="gene_compare_y").value == "G0"
    assert spy.call_count == 1


def test_hidden_exports_drop_stale_groups_and_expired_fdr_without_recomputing(monkeypatch):
    at = AppTest.from_function(_app)
    at.session_state.clustered = True
    _run(at)
    at.selectbox(key="gene_compare_field").select("Sample cluster")
    at.button(key="gene_compare_scan").click()
    visible = _run(at)
    assert (visible["gene_compare_samples.csv"].Group == "Missing").sum() == 2
    cache = at.session_state[ssgsea_compare._CACHE]
    assert cache.max_entries == 4 and cache.max_bytes == 32 * 1024**2
    for call in ("scan_correlations", "correlate", "group_comparisons"):
        monkeypatch.setattr(correlation, call, Mock(side_effect=AssertionError("hidden computation")))
    at.session_state.opened = False
    at.session_state.endpoint = "DSS"
    hidden = _run(at)
    assert all(hidden[name].equals(table) for name, table in visible.items())
    assert not at.get("plotly_chart")
    at.session_state.clustered = False
    hidden = _run(at)
    assert not any("groups" in name for name in hidden)
    assert "Group" not in hidden["gene_compare_samples.csv"]
    assert "P_Value_FDR" in hidden["gene_compare_pair.csv"]
    now = numerical_cache.monotonic()
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: now + numerical_cache.ML_CACHE_TTL_SECONDS + 1)
    hidden = _run(at)
    assert "gene_compare_scan.csv" not in hidden and "P_Value_FDR" not in hidden["gene_compare_pair.csv"]
    at.session_state.other_ids = True
    assert not _run(at)


def test_pair_method_independent_from_explicit_scan_method_and_grouping():
    at = AppTest.from_function(_app)
    _run(at)
    at.selectbox(key="gene_compare_scan_method").select("Pearson")
    at.button(key="gene_compare_scan").click()
    first = _run(at)
    assert "P_Value_FDR" not in first["gene_compare_pair.csv"]
    at.selectbox(key="gene_compare_method").select("Pearson")
    at.selectbox(key="gene_compare_field").select("Monochrome")
    second = _run(at)
    assert "P_Value_FDR" in second["gene_compare_pair.csv"]
    assert not any("groups" in name for name in second)
    assert second["gene_compare_scan.csv"].equals(first["gene_compare_scan.csv"])
    at.selectbox(key="gene_compare_scan_method").select("Spearman")
    assert "gene_compare_scan.csv" not in _run(at)


def test_short_gene_lists_and_unversioned_scan():
    at = AppTest.from_function(_app)
    at.session_state.count = 1
    assert not _run(at)
    assert not any(s.key == "gene_compare_y" for s in at.selectbox)
    at.session_state.count = 2
    at.session_state.source = None
    _run(at)
    assert at.selectbox(key="gene_compare_y").options == ["G1"]
    at.button(key="gene_compare_scan").click()
    assert "gene_compare_scan.csv" in _run(at)
    assert "gene_compare_scan.csv" not in _run(at)
    at.session_state.opened = False
    at.session_state.seed = 200
    assert not _run(at)
