import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.multitest import multipletests

from survsig_remastered.correlation import (
    correlate,
    group_comparisons,
    scan_correlations,
)


@pytest.mark.parametrize(("method", "reference"), [
    ("Spearman", stats.spearmanr), ("Pearson", stats.pearsonr),
])
def test_pair_and_scan_use_both_finite_masks_and_reordered_sample_ids(method, reference):
    y = pd.Series([7, -1, 2, np.inf, 2, 4, 5, np.nan, 3], index=list("abcdefghi"))
    frame = pd.DataFrame([
        [3, 5, 1, 0, 3, 5, 8, 1, 1],
        [7, 0, 2, 1, np.nan, 2, 9, 0, 1],
        [5, 2, 3, 7, 4, -np.inf, 5, 7, 2],
        [6, 8, 3, 7, np.inf, 5, 7, 7, 2],
        [9, 1, 2, 7, 2, 4, 6, 4, 3],
        [5, 5, 5, 8, 5, 5, 5, 7, 5],
        [np.nan] * 8 + [1],
    ], columns=y.index, index=pd.Index(list("XZABCDE"), name="candidate"), dtype="float32")
    frame = frame.assign(unselected=-123).iloc[:, ::-1]
    original = frame.copy()

    scan = scan_correlations(frame, y, method, block_size=3)
    assert scan.columns.tolist() == ["N", "Correlation", "P_Value", "P_Value_FDR"]
    pd.testing.assert_index_equal(scan.index, frame.index)
    assert scan.N.tolist() == [7, 6, 6, 6, 7, 7, 1]
    expected_p = []
    pairs = ["abcefgi", "abcfgi", "abcegi", "abcfgi", "abcefgi"]
    for candidate, ids in zip("XZABC", pairs, strict=True):
        samples = list(ids)
        x = frame.loc[candidate]
        r, p = reference(x.loc[samples].astype(float), y.loc[samples], alternative="two-sided")
        expected_p.append(p)
        expected = len(samples), r, p
        np.testing.assert_allclose(correlate(x, y, method), expected, rtol=1e-12, atol=1e-15)
        np.testing.assert_allclose(scan.loc[candidate].iloc[:3], expected, rtol=1e-12, atol=1e-15)
    assert scan.loc[["D", "E"]].iloc[:, 1:].isna().all().all()
    adjusted = multipletests(expected_p, method="fdr_bh")[1]
    np.testing.assert_allclose(scan.P_Value_FDR.iloc[:5], adjusted, rtol=1e-12, atol=1e-15)
    for size in (1, 2, 64, None):
        pd.testing.assert_frame_equal(
            scan_correlations(frame, y, method, block_size=size), scan, check_exact=True,
        )
    pd.testing.assert_frame_equal(frame, original)


@pytest.mark.parametrize("method", ["Pearson", "Spearman"])
@pytest.mark.parametrize(("x", "y", "n"), [
    ([2, 2, 2], [4, 1, 2], 3),
    ([1, 2, 3], [0, 0, 0], 3),
    ([np.inf, 2, 3], [1, 0, 0], 2),
    ([np.inf, np.nan, 3], [1, 2, 0], 1),
    ([1, 2, 3], [np.nan, np.inf, -np.inf], 0),
    ([], [], 0),
])
def test_unestimable_pairs_keep_counts_but_no_statistics(x, y, n, method):
    x, y = pd.Series(x, dtype=float), pd.Series(y, dtype=float)
    np.testing.assert_equal(correlate(x, y, method), (n, np.nan, np.nan))
    scan = scan_correlations(x.to_frame().T, y, method)
    assert scan.N.tolist() == [n]
    assert scan.iloc[:, 1:].isna().all().all()


@pytest.mark.parametrize(("method", "expected"), [
    ("Pearson", (2, -1, 1)), ("Spearman", (2, np.nan, np.nan)),
])
def test_two_finite_pairs_require_a_finite_two_sided_p_value(method, expected):
    x, y = pd.Series([1, 2]), pd.Series([3, 2])
    np.testing.assert_equal(correlate(x, y, method), expected)
    scan = scan_correlations(x.to_frame().T, y, method)
    np.testing.assert_equal(scan.iloc[0].to_numpy(), np.array([*expected, expected[-1]]))


def test_pandas_missing_sentinel_in_object_rows_uses_the_same_pair_mask():
    x = pd.Series([pd.NA, 1, 3, 7])
    y = pd.Series([9, 1, 4, 0])
    expected = (3, -0.5, 2 / 3)
    np.testing.assert_allclose(correlate(x, y, "Spearman"), expected)
    scan = scan_correlations(x.to_frame().T, y, "Spearman")
    np.testing.assert_allclose(scan.iloc[0, :3], expected)


@pytest.mark.parametrize(("method", "reference"), [
    ("Spearman", stats.spearmanr), ("Pearson", stats.pearsonr),
])
def test_perfect_correlations_match_scipy_even_at_very_small_p(method, reference):
    for n in (3, 4, 5, 9, 17):
        y = pd.Series(np.arange(n, dtype=float))
        frame = pd.DataFrame([-y, y, y // 2, -y // 2])
        scan = scan_correlations(frame, y, method)
        expected = [reference(x, y) for _, x in frame.iterrows()]
        np.testing.assert_allclose(scan[["Correlation", "P_Value"]], expected, rtol=1e-12, atol=0)


def test_pairwise_u_uses_aligned_known_categories_fixed_direction_and_one_bh_family():
    values = pd.Series([7, 4, 8, 1, 1, 2, 6, 9, 5, 10, np.inf, 11], index=list("abcdefghijkl"))
    labels = pd.Series(
        ["Z", "Missing", "Z", "A", "A", "A", "Missing", "Z", None, pd.NA, "B"],
        index=list("abcdefghijk"), dtype="category",
    ).iloc[::-1]
    result = group_comparisons(values, labels)
    assert result.columns.tolist() == [
        "Group_1", "Group_2", "N_1", "N_2", "Median_1", "Median_2", "U", "P_Value", "P_Value_FDR",
    ]
    assert result.iloc[:, :7].values.tolist() == [
        ["A", "Missing", 3, 2, 1, 5, 0],
        ["A", "Z", 3, 3, 1, 8, 0],
        ["Missing", "Z", 2, 3, 5, 8, 0],
    ]
    raw = [stats.mannwhitneyu(a, b, alternative="two-sided").pvalue for a, b in [
        ([1, 1, 2], [4, 6]), ([1, 1, 2], [7, 8, 9]), ([4, 6], [7, 8, 9]),
    ]]
    np.testing.assert_allclose(result.P_Value, raw)
    np.testing.assert_allclose(result.P_Value_FDR, multipletests(raw, method="fdr_bh")[1])
    pd.testing.assert_frame_equal(group_comparisons(values.iloc[::-1], labels.iloc[::-1]), result)
    single = group_comparisons(values, labels[labels == "Z"])
    assert single.empty and single.columns.equals(result.columns)


def test_missing_annotations_do_not_convert_integer_group_names_to_floats():
    values = pd.Series([7, 4, 8])
    labels = pd.Series([2, 10])
    result = group_comparisons(values, labels)
    assert result[["Group_1", "Group_2", "U"]].values.tolist() == [["10", "2", 0]]


def test_many_group_comparisons_batch_work_and_match_individual_scipy_tests(monkeypatch):
    rng = np.random.default_rng(42)
    samples = [
        rng.normal(size=1), rng.normal(size=8), rng.normal(size=8),
        np.arange(8), np.arange(8) + .5, np.arange(8) + 1,
        np.zeros(9), np.zeros(10), np.ones(8),
        *[rng.integers(0, 7, n) for n in range(9, 15)],
        *[rng.normal(size=n) for n in range(11, 17)],
    ]
    labels = pd.Series(np.repeat([f"G{i:02}" for i in range(len(samples))], list(map(len, samples))))
    values = pd.Series(np.concatenate(samples))
    expected = np.array([
        stats.mannwhitneyu(a, b, alternative="two-sided")
        for i, a in enumerate(samples) for b in samples[i + 1:]
    ])
    valid = np.isfinite(expected[:, 1])
    adjusted = multipletests(expected[valid, 1], method="fdr_bh")[1]
    original = stats.mannwhitneyu
    calls = []

    def count(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(stats, "mannwhitneyu", count)
    result = group_comparisons(values, labels)
    np.testing.assert_allclose(result[["U", "P_Value"]], expected, rtol=1e-13, atol=0)
    np.testing.assert_allclose(result.P_Value_FDR[valid], adjusted, rtol=1e-13, atol=0)
    assert result.P_Value_FDR[~valid].isna().all()
    assert len(calls) < len(expected)


def test_ambiguous_sample_ids_or_invalid_scan_options_are_rejected():
    y = pd.Series([1, 2], index=["a", "b"])
    repeated = pd.concat([y, y])
    with pytest.raises(ValueError, match="unique"):
        correlate(y, repeated, "Pearson")
    with pytest.raises(ValueError, match="unique"):
        scan_correlations(repeated.to_frame().T, y, "Pearson")
    with pytest.raises(ValueError, match="unique"):
        group_comparisons(y, repeated)
    with pytest.raises(ValueError, match="method"):
        correlate(y, y, "unknown")
    with pytest.raises(ValueError, match="method"):
        scan_correlations(y.to_frame().T, y, "unknown")
    with pytest.raises(ValueError, match="block_size"):
        scan_correlations(y.to_frame().T, y, "Pearson", block_size=0)
