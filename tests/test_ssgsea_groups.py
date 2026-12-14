import numpy as np
import pandas as pd
import pytest
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from statsmodels.stats.multitest import multipletests
from streamlit.testing.v1 import AppTest

from survsig_remastered import ssgsea_groups as groups
from survsig_remastered.elbow import BOTH, ELBOW, LOWER, UPPER


def _data(values):
    index = pd.Index([f"sample-{i}" for i in range(len(values))])
    scores = pd.Series(values, index=index, name="All Genes")
    rng = np.random.default_rng(42)
    survival = pd.DataFrame(
        {"Time": rng.integers(1, 21, len(index)), "Status": rng.integers(0, 2, len(index))},
        index=index,
    )
    return scores, survival


@pytest.mark.parametrize(("method", "expected"), [
    ("Median", ["Low", "Low", "Low", "High", "High"]),
    ("Single percentile", ["Low", "Low", "High", "High", "High"]),
    ("NES cutoff", ["Low", "Low", "High", "High", "High"]),
    ("Automatic", ["Low", "Low", "High", "High", "High"]),
    ("Two percentiles", ["Low", "Intermediate", "Intermediate", "Intermediate", "High"]),
])
def test_boundary_rules_and_sample_alignment_for_all_methods(method, expected):
    scores, survival = _data([0, 1, 2, 3, 4, 99, 99, 99, 99, 99, np.inf, np.nan])
    survival.loc["sample-5", "Time"] = np.nan
    survival.loc["sample-6", "Time"] = -1
    survival.loc["sample-7", "Time"] = np.inf
    survival.loc["sample-8", "Status"] = 2
    survival.loc["unscored"] = (1, 1)
    survival = survival.drop("sample-9").iloc[::-1]
    original = survival.copy()
    result = groups.group_scores(scores, survival, method, limits=(25, 75), interval=(50, 50))
    assert result.thresholds == ((1.0, 3.0) if method == "Two percentiles" else (2.0,))
    assert result.profile.index.tolist() == scores.index[:5].tolist()
    assert result.profile.columns.tolist() == ["NES", "Time", "Status", "Cluster"]
    assert result.rows.Cluster.tolist() == expected
    assert result.rows.Time.tolist() == survival.loc[scores.index[:5], "Time"].tolist()
    pd.testing.assert_frame_equal(result.rows, result.profile.drop(columns="NES"))
    pd.testing.assert_frame_equal(original, survival)
    assert (result.scan is not None) == (method == "Automatic")
    assert result.fallback is None


def test_intermediate_exclusion_is_a_post_mask_on_the_shared_survival_rows():
    scores, survival = _data(range(101))
    full = groups.group_scores(scores, survival, "Two percentiles")
    masked = groups.group_scores(scores, survival, "Two percentiles", exclude=True)
    assert masked.thresholds == full.thresholds == (33.0, 66.0)
    pd.testing.assert_frame_equal(full.profile, masked.profile)
    pd.testing.assert_frame_equal(masked.rows, full.rows[full.rows.Cluster != "Intermediate"])
    assert masked.rows.Cluster.value_counts().to_dict() == {"Low": 33, "High": 34}
    assert masked.profile.Cluster.eq("Intermediate").sum() == 34


@pytest.mark.parametrize(("mode", "thresholds", "labels"), [
    (BOTH, (0., 11.), ("Low", "Intermediate", "High")),
    (LOWER, (0.,), ("Low", "Rest", "Rest")),
    (UPPER, (11.,), ("Rest", "Rest", "High")),
])
def test_elbows_use_view_specific_populations_and_ignore_event_values(mode, thresholds, labels):
    values, survival = _data(np.r_[np.arange(-60, 0, 10), np.linspace(0, 1, 18),
                                    np.arange(11, 91, 10), np.nan, np.inf])
    survival = survival.iloc[:30]
    nes = groups.group_scores(values, survival, ELBOW, elbow_mode=mode)
    gene = groups.group_expression(values, survival, ELBOW, endpoint="OS", elbow_mode=mode)
    assert nes.thresholds == gene.thresholds == thresholds
    assert nes.scan is gene.scan is nes.fallback is gene.fallback is None
    assert nes.profile.Cluster.tolist() == [labels[0]] * 6 + [labels[1]] * 18 + [labels[2]] * 6
    assert gene.profile.Cluster.tolist() == nes.profile.Cluster.tolist() + [labels[2]] * 2
    pd.testing.assert_frame_equal(gene.rows, nes.rows)
    other = groups.group_scores(values, survival.assign(Time=1., Status=0), ELBOW,
                                elbow_mode=mode, exclude=True)
    assert other.thresholds == nes.thresholds
    assert other.rows.Cluster.tolist() == nes.rows.Cluster[nes.rows.Cluster != "Intermediate"].tolist()


def test_elbows_never_split_equal_measurements_at_either_cutoff(monkeypatch):
    values, survival = _data(np.repeat([0., 1., 2.], 10))
    monkeypatch.setattr(groups, "distribution_cutoffs", lambda *_: (1., 2.))
    result = groups.group_scores(values, survival, ELBOW)
    assert result.profile.Cluster.tolist() == ["Low"] * 10 + ["Intermediate"] * 10 + ["High"] * 10


def _reference_scan(scores, survival, percentiles):
    """Recompute every grid point independently as in the original app."""
    records = []
    for percentile in percentiles:
        cutoff = scores.quantile(percentile / 100)
        low = scores.lt(cutoff)
        a, b = survival.loc[low], survival.loc[~low]
        p = logrank_test(a.Time, b.Time, a.Status, b.Status).p_value
        data = survival.assign(High_Group=np.where(low, 0, 1))
        cph = CoxPHFitter(penalizer=0.0001).fit(data, "Time", event_col="Status")
        hr = cph.summary.loc["High_Group", "exp(coef)"]
        records.append([percentile, cutoff, p, hr, 1 / hr])
    scan = pd.DataFrame(records, columns=[
        "Threshold_Percentage", "Threshold_Value", "P_Value", "HR", "HR_reciprocal",
    ])
    scan["P_Value_FDR"] = multipletests(scan.P_Value, method="fdr_bh")[1]
    return scan


def test_automatic_scan_reuses_identical_partitions_before_full_grid_bh(monkeypatch):
    scores, survival = _data([0, 1, 1, 2, 2, 2, 3, 4, 4, 5, 6, 6, 7, 8, 9])
    survival["Time"] = [7, 3, 14, 9, 13, 6, 2, 8, 7, 5, 12, 10, 8, 4, 9]
    survival["Status"] = [1, 0, 1] * 5
    reference = _reference_scan(scores, survival, range(10, 91))
    seen = []
    original = groups._partition_statistics

    def count(profile, low):
        seen.append(tuple(low))
        return original(profile, low)

    monkeypatch.setattr(groups, "_partition_statistics", count)
    result = groups.group_scores(scores, survival, "Automatic")
    assert len(seen) == len(set(seen)) < reference.Threshold_Value.nunique() < len(reference)
    pd.testing.assert_frame_equal(result.scan, reference, rtol=1e-12, atol=1e-14)
    best = reference.loc[reference.P_Value.idxmin(), "Threshold_Value"]
    assert result.thresholds == (best,)
    assert result.rows.Cluster.tolist() == np.where(scores < best, "Low", "High").tolist()


def test_automatic_grid_chooses_first_minimum_and_respects_step(monkeypatch):
    scores, survival = _data(range(101))
    monkeypatch.setattr(groups, "_partition_statistics", lambda *_: (0.01, 2.0))
    result = groups.group_scores(scores, survival, "Automatic", step=10, interval=(5, 91))
    assert result.thresholds == (5.0,)
    assert result.scan.Threshold_Percentage.tolist() == list(range(5, 92, 10))
    assert result.rows.loc["sample-5", "Cluster"] == "High"


def test_failed_scan_uses_median_then_quartile_and_preserves_legacy_fallback_ties():
    scores, survival = _data([0, 0, 1, 1, 2, 3])
    result = groups.group_scores(scores, survival, "Automatic")
    assert result.scan is None
    assert "50th" in result.fallback
    assert result.rows.Cluster.tolist() == ["Low"] * 4 + ["High"] * 2

    scores, survival = _data([0, 0, 1, 1, 1, 1])
    result = groups.group_scores(scores, survival, "Automatic")
    assert "25th" in result.fallback
    assert result.thresholds == (0.25,)
    assert result.rows.Cluster.tolist() == ["Low"] * 2 + ["High"] * 4


@pytest.mark.parametrize(("values", "method", "options", "message"), [
    ([2], "Median", {}, "two scored samples"),
    ([2, 2], "Median", {}, "constant"),
    ([0, 0, 1], "Single percentile", {}, "empty"),
    ([0, 1, 1], "Median", {}, "empty"),
    ([0, 1], "Two percentiles", {"exclude": True}, "empty"),
    ([1, 2, 3], "NES cutoff", {"cutoff": 4}, "empty"),
    ([0, 1, 2], "Automatic", {"step": 3}, "step"),
    ([0, 1, 2], "Automatic", {"interval": (0, 80)}, "percentiles"),
    ([0, 1, 2], "Two percentiles", {"limits": (70, 30)}, "ordered"),
])
def test_invalid_or_empty_grouping_reports_the_reason(values, method, options, message):
    with pytest.raises(ValueError, match=message):
        groups.group_scores(*_data(values), method, **options)


def test_duplicate_ids_cannot_inflate_group_sizes():
    scores, survival = _data(range(6))
    with pytest.raises(ValueError, match="unique"):
        groups.group_scores(scores, pd.concat([survival, survival]), "Median")
    with pytest.raises(ValueError, match="unique"):
        groups.group_scores(pd.concat([scores, scores]), survival, "Median")


def test_missing_endpoint_records_are_reported_before_thresholding():
    with pytest.raises(ValueError, match="two scored samples"):
        groups.group_scores(pd.Series([1, 2]), pd.DataFrame(columns=["Time", "Status"]), "Automatic")


def _scan_app():
    from unittest.mock import patch
    import pandas as pd
    import streamlit as st
    from survsig_remastered import ssgsea_groups as groups

    scores = pd.Series(range(10), name="A")
    survival = pd.DataFrame({
        "Time": [1, 2, 2, 4, 5, 2, 2, 4, 7, 9], "Status": [1, 0, 1, 1, 0, 0, 1, 1, 0, 1],
    })
    if st.toggle("Change NES"):
        scores[0] = 4
    if st.toggle("Change event"):
        survival.loc[0, "Status"] = 0
    step = 5 if st.toggle("Change grid") else 10
    with patch.object(groups, "_partition_statistics", wraps=groups._partition_statistics) as stats:
        result = groups.group_scores(scores, survival, "Automatic", interval=(25, 75), step=step)
        st.session_state.grid = result.scan
        st.session_state.calls = stats.call_count


def test_scan_cache_tracks_scores_endpoint_and_applied_grid():
    app = AppTest.from_function(_scan_app).run(timeout=30)
    assert not app.exception
    assert app.session_state.calls == 5
    for i in range(3):
        app.run()
        assert not app.exception
        assert app.session_state.calls == 0
        app.toggle[i].set_value(True).run()
        assert not app.exception
        if i < 2:
            assert app.session_state.calls > 0
        else:
            # With these tied scores all extra percentiles yield previously
            # tested partitions. Adjustments must still use all eleven tests.
            assert app.session_state.calls == 0
            grid = app.session_state.grid
            assert len(grid) == 11
            np.testing.assert_array_equal(grid.P_Value_FDR, multipletests(grid.P_Value, method="fdr_bh")[1])
