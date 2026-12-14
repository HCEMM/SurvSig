"""Numerical and input checks for the Statistics clinical associations panel."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.contingency_tables import Table
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.nonparametric import rank_compare_2indep

from survsig_remastered.statistics_associations import association_detail, association_overview


def _categorical(counts):
    labels, values = [], []
    for cluster, row in enumerate(counts):
        for level, count in zip("abcd", row):
            labels.extend([f"S{cluster + 1}"] * count)
            values.extend([level] * count)
    return pd.Series(values, name="Subtype"), pd.Series(labels)


def _overview(values, labels, **opts):
    return association_overview(values.to_frame(), labels, **opts)[0].iloc[0]


@pytest.mark.parametrize("yates", [False, True])
def test_dense_pearson_yates_only_affects_test(yates):
    table = np.array([[16, 5], [7, 13]])
    values, labels = _categorical(table)
    row = _overview(values, labels, yates=yates)
    ref = stats.chi2_contingency(table, correction=yates)
    assert ("Yates" in row.Test) == yates
    assert row.Statistic == pytest.approx(ref.statistic)
    assert row.p == pytest.approx(ref.pvalue)
    assert row["BH p"] == row.p
    assert row["Effect size"] == pytest.approx(stats.contingency.association(table))
    detail = association_detail(values, labels, yates=yates)
    np.testing.assert_equal(detail.counts.to_numpy(), table)
    np.testing.assert_allclose(detail.expected, ref.expected_freq)
    np.testing.assert_allclose(detail.residuals, Table(table, shift_zeros=False).standardized_resids)
    assert detail.pairwise.loc[0, "BH p"] == pytest.approx(row.p)


def test_sparse_fisher_is_two_sided_and_keeps_real_zero_counts():
    table = np.array([[4, 0], [1, 7]])
    values, labels = _categorical(table)
    row = _overview(values, labels, yates=True)
    assert "Fisher" in row.Test
    assert row.p == pytest.approx(stats.fisher_exact(table, alternative="two-sided").pvalue)
    assert row["Effect size"] == pytest.approx(stats.contingency.association(table))
    detail = association_detail(values, labels, yates=True)
    assert detail.counts.loc["S1", "b"] == 0
    np.testing.assert_allclose(detail.residuals, Table(table, shift_zeros=False).standardized_resids)


def test_sparse_larger_table_uses_seeded_fixed_margin_monte_carlo():
    table = np.array([[5, 1, 0], [2, 4, 0], [1, 0, 3]])
    values, labels = _categorical(table)
    opts = dict(resamples=2311, seed=163)
    row = _overview(values, labels, yates=True, **opts)
    ref = stats.chi2_contingency(table, correction=False, method=stats.MonteCarloMethod(
        n_resamples=2311, batch=1024, rng=np.random.default_rng(163)))
    assert "Monte Carlo" in row.Test
    assert row.Resamples == 2311 and row.Seed == 163
    assert row.p == pytest.approx(ref.pvalue)
    assert row.Statistic == pytest.approx(ref.statistic)
    assert row.p == _overview(values, labels, **opts).p
    pairs = association_detail(values, labels, **opts).pairwise
    assert "Fisher" in pairs.Test[0]  # Third category absent from both S1 and S2
    assert "Monte Carlo" in pairs.Test[1]
    np.testing.assert_allclose(pairs["BH p"], multipletests(pairs.p, method="fdr_bh")[1])


def test_table1_aligns_samples_and_uses_field_specific_denominators():
    labels = pd.Series(["S2", "S2", "S1", "S1", "S1"], index=list("abcde"))
    features = pd.DataFrame({
        "Age": [53., 32., 30., np.inf, 100.],
        "Subtype": ["B", None, "A", "A", "C"],
    }, index=list("dcbax"))
    overview, table = association_overview(features, labels)
    assert list(overview.Type) == ["Continuous", "Categorical"]
    assert list(overview.N) == [3, 3]
    assert list(overview.Missing) == [2, 2]
    assert list(table.columns) == ["Variable", "Level", "Overall", "S2", "S1", "p", "BH p"]
    subtypes = table.loc[table.Variable == "Subtype"].set_index("Level")
    assert subtypes.loc["A", "Overall"] == "2/3 (66.7%)"
    assert subtypes.loc["A", "S2"] == "2/2 (100.0%)"
    assert subtypes.loc["B", "S1"] == "1/1 (100.0%)"
    assert subtypes.loc["Missing", "S1"] == "2/3 (66.7%)"
    assert "C" not in subtypes.index
    age = table.loc[table.Variable == "Age"].iloc[0]
    assert age.Overall == "32 [31, 42.5]"
    assert age.S2 == "30 [30, 30]"
    assert age.S1 == "42.5 [37.25, 47.75]"
    np.testing.assert_allclose(table["BH p"].dropna(), overview["BH p"])


def test_mann_whitney_rank_biserial_orientation_and_t_interval_with_ties():
    x = np.array([4., 7., 8., 10., 12., 18.])
    y = np.array([3., 4., 4., 5., 8., 10.])
    values = pd.Series(np.r_[x, y], name="Age")
    labels = pd.Series(["S2"] * len(x) + ["S1"] * len(y))
    row = _overview(values, labels)
    mw = stats.mannwhitneyu(x, y, alternative="two-sided")
    rb = rank_compare_2indep(x, y, use_t=True)
    assert "Mann" in row.Test
    assert row.Statistic == pytest.approx(mw.statistic)
    assert row.p == pytest.approx(mw.pvalue)
    assert row["Effect size"] == pytest.approx(2 * rb.prob1 - 1)
    assert row["Effect size"] > 0
    np.testing.assert_allclose(
        [row["Lower 95% CI"], row["Upper 95% CI"]],
        np.clip(2 * np.asarray(rb.conf_int()) - 1, -1, 1),
    )
    ordered = labels.astype(pd.CategoricalDtype(["S1", "S2", "S3"], ordered=True))
    detail = association_detail(values, ordered)
    assert detail.counts.empty and detail.expected.empty and detail.residuals.empty
    pair = detail.pairwise.iloc[0]
    assert pair.A == "S1" and pair.B == "S2"
    assert pair["Effect size"] == pytest.approx(-row["Effect size"])
    assert pair["Lower 95% CI"] == pytest.approx(-row["Upper 95% CI"])
    assert pair["BH p"] == pytest.approx(row.p)


def test_kruskal_wallis_and_dunn_tie_correction_include_all_nonmissing_groups():
    groups = [[1., 1., 2.], [1., 2., 2., 3.], [4., 5., 6.]]
    labels = pd.Series(list("AAABBBBCCCD"))
    values = pd.Series(np.r_[np.concatenate(groups), np.nan], name="Age")
    row = _overview(values, labels)
    kw = stats.kruskal(*groups)
    assert "Kruskal" in row.Test
    assert row.Statistic == pytest.approx(kw.statistic)
    assert row["Effect size"] == pytest.approx(kw.statistic / 9)
    assert row.p == pytest.approx(kw.pvalue)
    pairs = association_detail(values, labels).pairwise
    assert len(pairs) == 6 and pairs.p.count() == 3
    assert pairs.loc[pairs.B == "D", "BH p"].isna().all()
    # Values 1 and 2 each occur three times. Pooled ranks 2, 5, 7, 8, 9, 10.
    means = np.array([3., 19./4., 9.])
    variance = 10 * 11 / 12 - (2 * (3**3 - 3)) / (12 * 9)
    expected_z = [(means[a]-means[b]) / np.sqrt(variance * (1/len(groups[a]) + 1/len(groups[b])))
                  for a, b in [(0, 1), (0, 2), (1, 2)]]
    valid = pairs.dropna(subset=["p"])
    assert valid.Test.str.contains("Dunn").all()
    np.testing.assert_allclose(valid.Statistic, expected_z)
    raw = 2 * stats.norm.sf(np.abs(expected_z))
    np.testing.assert_allclose(valid.p, raw)
    np.testing.assert_allclose(valid["BH p"], multipletests(raw, method="fdr_bh")[1])
    assert valid.loc[valid.B == "C", "Lower 95% CI"].isna().all()


def test_global_bh_excludes_unavailable_and_constant_fields():
    labels = pd.Series(list("AAABBBCC"))
    features = pd.DataFrame({"Missing": [None] * 8, "Constant": [7] * 8,
                             "Age": [1., 2., 4., 2., 2., 1., np.nan, np.nan],
                             "Subtype": list("AAABAB") + [None, None]})
    overview, table = association_overview(features, labels)
    assert overview["BH p"].isna().tolist() == [True, True, False, False]
    np.testing.assert_allclose(overview["BH p"].dropna(),
                               multipletests(overview.p.dropna(), method="fdr_bh")[1])
    assert table["p"].count() == 2
    detail = association_detail(features.Subtype, labels)
    assert detail.counts.loc["C"].sum() == 0
    assert detail.residuals.loc["C"].isna().all()
    assert detail.pairwise.loc[0, "BH p"] == detail.pairwise.loc[0, "p"]
    assert detail.pairwise.loc[1:, "BH p"].isna().all()
    for field in ("Constant", "Missing"):
        assert association_detail(features[field], labels).pairwise.p.isna().all()


def test_one_cluster_empty_and_duplicate_sample_ids():
    labels = pd.Series(["S1", "S1"])
    values = pd.Series(["A", "B"], name="Subtype")
    for n in (0, 2):
        row = _overview(values[:n], labels[:n])
        assert pd.isna(row.p) and pd.isna(row["BH p"])
        assert association_detail(values[:n], labels[:n]).pairwise.empty
    with pytest.raises(ValueError, match="unique"):
        association_detail(values.set_axis(["x", "x"]), labels)


def test_field_memo_reuses_raw_results_and_recomputes_bh_per_selection():
    labels = pd.Series(list("A" * 10 + "B" * 10))
    features = pd.DataFrame({"Age": np.arange(20), "Subtype": list("AB" * 10)})
    cache, calls = {}, []

    def memo(field, compute):
        if field not in cache:
            calls.append(field)
            cache[field] = compute()
        return cache[field]

    full, full_table = association_overview(features, labels, memo=memo)
    one, one_table = association_overview(features[["Age"]], labels, memo=memo)
    assert calls == ["Age", "Subtype"]
    assert full.loc[0, "BH p"] == pytest.approx(2 * one.loc[0, "BH p"])
    assert full_table.loc[1, "BH p"] == pytest.approx(full.loc[0, "BH p"])
    assert one_table.loc[1, "BH p"] == pytest.approx(one.loc[0, "p"])
    pd.testing.assert_frame_equal(one_table, association_overview(features[["Age"]], labels)[1])
