from dataclasses import replace
from warnings import warn

import numpy as np
import pandas as pd
import pytest
from sklearn.decomposition import TruncatedSVD
from sklearn.exceptions import ConvergenceWarning
from sklearn.preprocessing import StandardScaler

from survsig_remastered.cohort import CohortData
from survsig_remastered.finder_core import (
    CONTINUOUS,
    MAD,
    SD,
    FinderCache,
    FinderOptions,
    FinderResult,
)
from survsig_remastered.finder_expression import (
    expression_axes,
    expression_result,
    project_result,
    variation_axes,
)


def cohort(rows, names):
    frame = pd.DataFrame(rows, index=list(names), dtype=float)
    frame.columns = [f"s{i}" for i in range(frame.shape[1])]
    return CohortData(
        "George-SCLC", frame, pd.DataFrame(index=frame.columns),
        pd.DataFrame(columns=["Time", "Status"]), "OS", (),
    )


def test_elbow_uses_full_reference_then_active_pancancer_limit(monkeypatch):
    from survsig_remastered import finder_expression
    from survsig_remastered.finder_session import apply_finder

    scores = np.r_[np.linspace(300, 10, 950), np.linspace(9.999, 0, 5000)]
    source = cohort(np.column_stack([-scores, scores]), [f"G{i}" for i in range(len(scores))])
    # Only three matching genes in the active cohort, including one beyond the budget.
    active = cohort(np.ones((3, 10_205)), ["G0", "G733", "G734"])
    cache = FinderCache()
    options = FinderOptions(method=SD, count=2)
    manual = apply_finder(source, active, options, cache, b"ref", b"active")
    assert manual.result.details["Suggested K"] == 950 and len(manual.result.genes) == 1
    monkeypatch.setattr(finder_expression, "_variation", lambda *args: pytest.fail("recomputed SD"))
    auto = apply_finder(source, active, replace(options, count=None, elbow=True), cache, b"ref", b"active")
    assert auto.result.genes.tolist() == ["G0", "G733"]
    row = auto.exports()["finder_settings.csv"].table.iloc[0]
    assert row["Suggested K"] == 950
    assert row["Applied K"] == row["Transfer limit"] == row["Elbow K within limit"] == 734
    assert row["Transferred"] == 2 and row["Gene number selection"] == "Automatic (Elbow)"
    assert auto.result.table["Top K"].sum() == 734
    assert len(auto.result.table) == len(scores)


def test_elbow_capped_in_tied_block_keeps_only_complete_blocks():
    scores = np.r_[100, 90, 90, 65, 36, np.arange(15, 0, -1)]
    source = cohort(np.column_stack([-scores, scores]), [f"G{i}" for i in range(len(scores))])
    opts = FinderOptions(method=SD, elbow=True)
    auto = expression_result(source, opts, FinderCache(), None, max_genes=2)
    assert auto.details["Suggested K"] == 6 and auto.genes.tolist() == ["G0"]
    source.expression.iloc[0] = source.expression.iloc[1]
    with pytest.raises(ValueError, match="split the top tied scores"):
        expression_result(source, opts, FinderCache(), None, max_genes=2)


def test_partial_gene_never_loses_other_genes_measurements_unless_legacy():
    source = cohort([range(9), [0, 0, 2, 2, np.inf, 4, 4, 6, 6]], "AB")
    original = source.expression.copy()
    cache = FinderCache()
    genes, samples = expression_axes(source, False, cache, b"source")
    assert list(genes) == ["A"] and len(samples) == 9
    with pytest.raises(ValueError, match="Standard Deviation"):
        expression_result(source, FinderOptions(count=1), cache, b"source")
    opts = FinderOptions(method=SD, count=2)
    result = expression_result(source, opts, cache, b"source")
    table = result.table.set_index("Gene")
    assert len(result.samples) == 9
    assert table.loc[["A", "B"], "N"].tolist() == [9, 8]
    np.testing.assert_allclose(table.loc[["A", "B"], "Score"], [np.sqrt(20 / 3), np.sqrt(5)])
    genes, samples = expression_axes(source, True, cache, b"source")
    assert list(genes) == ["A", "B"] and len(samples) == 8 and "s4" not in samples
    legacy = expression_result(source, replace(opts, legacy=True), cache, b"source")
    assert legacy.table["N"].tolist() == [8, 8]
    assert legacy.table.set_index("Gene").loc["A", "Score"] == pytest.approx(np.sqrt(7.5))
    pd.testing.assert_frame_equal(source.expression, original)


def test_mad_uses_unscaled_median_keeps_zeros_and_reports_invalid_genes():
    source = cohort([
        [0, 0, 0, 0, 1000, np.nan],
        [-np.inf, -1, 0, 10, 11, np.nan],
        [0, np.inf, np.nan, np.nan, np.nan, np.nan],
        [np.nan] * 6,
    ], "ABCD")
    genes, samples = variation_axes(source, False, FinderCache(), None)
    assert list(genes) == ["A", "B"] and len(samples) == 5
    opts = FinderOptions(method=MAD, count=2, percentile=50, components=9)
    result = expression_result(source, opts, FinderCache(), None)
    assert list(result.genes) == ["B", "A"]
    audit = result.table.set_index("Gene")
    assert audit.loc[["A", "B"], "Score"].tolist() == [0, 5.5]
    assert audit.loc[["C", "D"], "N"].tolist() == [1, 0]
    assert audit.loc[["C", "D"], "Rank"].isna().all()
    assert audit.loc["C", "Reason"] and audit.loc["D", "Reason"]
    assert result.warnings and result.details["Zero MAD"] == 1
    assert list(project_result(result, source, opts, FinderCache(), None).genes) == ["A", "B"]


def test_svd_matches_reference_and_reuses_loadings_for_ranking_k_and_percentile(monkeypatch):
    source = cohort(np.random.default_rng(42).normal(size=(8, 24)), "ABCDEFGH")
    original = source.expression.copy()
    loadings = TruncatedSVD(n_components=2, random_state=42).fit(
        StandardScaler().fit_transform(original.to_numpy().T)
    ).components_.T
    calls = []
    fit = TruncatedSVD.fit

    def counted(self, values):
        calls.append(values.shape)
        warn("convergence test", ConvergenceWarning)
        return fit(self, values)

    monkeypatch.setattr(TruncatedSVD, "fit", counted)
    cache = FinderCache()
    options = FinderOptions(components=2, count=5, percentile=50)
    for ranking, scores in [
        ("Sum Square", np.sum(loadings**2, axis=1)),
        ("Variance", np.var(loadings, axis=1, ddof=1)),
        ("Average Absolute", np.mean(abs(loadings), axis=1)),
        ("Max Absolute", np.max(abs(loadings), axis=1)),
    ]:
        opts = replace(options, ranking=ranking)
        ranked = expression_result(source, opts, cache, b"a")
        audit = ranked.table.set_index("Gene").loc[original.index]
        np.testing.assert_allclose(audit["Score"], scores)
        assert ranked.warnings
        assert list(ranked.genes) == list(original.index[np.argsort(-scores)[:5]])
        assert len(project_result(ranked, source, opts, cache, b"a").genes) == 2
    for count, percentile, n in [(5, 95, 1), (7, 50, 3)]:
        opts = replace(options, count=count, percentile=percentile)
        ranked = expression_result(source, opts, cache, b"a")
        assert len(project_result(ranked, source, opts, cache, b"a").genes) == n
    assert calls == [(24, 8)]
    expression_result(source, options, cache, b"other")
    expression_result(source, replace(options, seed=3), cache, b"a")
    assert len(calls) == 3
    pd.testing.assert_frame_equal(source.expression, original)


def test_reference_variance_precedes_intersection_and_uses_only_ranked_samples():
    source = cohort([
        [0, 10, 20, 0], [0, 1, 2, 300], [0, 2, 4, np.nan],
    ], "ABC")
    target = cohort([[0, -np.inf, 4], [1, 2, 3]], "CB")
    opts = FinderOptions(count=3, legacy=True, percentile=50, variance_source="Reference cohort")
    cache = FinderCache()
    ref = expression_result(source, opts, cache, b"source")
    assert ref.details["Variance threshold"] == 4
    assert ref.table["Top K"].sum() == 3
    assert list(ref.genes) == ["A"]
    projected = project_result(ref, target, opts, cache, b"target")
    assert projected.genes.empty and not projected.table["Selected"].any()
    assert projected.table["Reference selected"].sum() == 1
    assert not projected.table.set_index("Gene").loc["A", "Available"]
    opts = replace(opts, variance_source="Active cohort")
    ref = expression_result(source, opts, cache, b"source")
    projected = project_result(ref, target, opts, cache, b"target")
    assert projected.details["Variance threshold"] == 4.5
    assert list(projected.genes) == ["C"]
    assert projected.table.set_index("Gene").loc["C", "Variance N"] == 2
    assert ref.table["Selected"].all()


def test_strict_percentile_rejects_ties_and_insufficient_values_without_backfilling():
    target = cohort([[0, 1, 2], [3, 4, 5], [np.nan, 0, np.inf], [0, 99, 100]], "ABCD")
    table = pd.DataFrame({
        "Gene": list("CABXD"), "Rank": range(1, 6), "Score": range(5, 0, -1),
        "N": 3, "Selected": [True] * 4 + [False], "Reason": [""] * 4 + ["Outside K"],
    })
    ref = FinderResult(table, pd.Index(list("CABX")), target.expression.columns)
    opts = FinderOptions(count=4, percentile=95)
    result = project_result(ref, target, opts, FinderCache(), None)
    assert result.genes.empty and result.warnings
    assert result.details["Variance threshold"] == 1
    assert result.details["Variance ties"] == 2
    assert result.table["Reason"].str.len().gt(0).all()
    assert result.table.set_index("Gene").loc["D", "Reason"] == "Outside K"
    clinical = project_result(ref, target, replace(opts, method=CONTINUOUS), FinderCache(), None)
    assert list(clinical.genes) == ["A", "B", "C"]
    assert clinical.table.set_index("Gene").loc[["A", "B", "C"], "Active order"].tolist() == [1, 2, 3]
    assert "Variance" not in clinical.table


@pytest.mark.parametrize("changes", [
    {"components": 4}, {"percentile": 0.0}, {"percentile": 100.0}, {"count": 0}, {"count": 4},
])
def test_invalid_component_controls_cannot_silently_change_selection(changes):
    source = cohort([[0, 1, 2], [3, 1, 4], [0, 0, 1]], "ABC")
    with pytest.raises(ValueError):
        expression_result(source, replace(FinderOptions(count=2), **changes), FinderCache(), None)


def test_float32_variance_keeps_original_percentile_rounding_at_near_ties():
    # The interpolated 95th percentile rounds to B's variance in the source precision.
    target = cohort([[-1, 0, 1], [-1.000000119, 0, 1.000000119]], "AB")
    target = replace(target, expression=target.expression.astype("float32"))
    opts = FinderOptions(count=2, percentile=95)
    ref = expression_result(target, opts, FinderCache(), None)
    projected = project_result(ref, target, opts, FinderCache(), None)
    expected = np.percentile(target.expression.var(axis=1).to_numpy(), 95)
    assert projected.details["Variance threshold"] == expected
    assert projected.genes.empty


def test_projected_gene_requires_one_active_measurement_and_exact_case():
    source = cohort([[0, 1, 3], [0, 2, 4], [1, 2, 3]], "ABC")
    target = cohort([[1, 2, 3], [np.nan, -np.inf, np.inf], [np.nan, 0, np.inf]], "aBC")
    opts = FinderOptions(method=SD, count=3)
    ref = expression_result(source, opts, FinderCache(), None)
    result = project_result(ref, target, opts, FinderCache(), None)
    assert list(result.genes) == ["C"]
    assert result.table.set_index("Gene").loc["B", "Reason"]
    assert result.table.set_index("Gene").loc["C", "Active N"] == 1


def test_component_uses_full_genes_after_removing_only_wholly_unmeasured_samples():
    source = cohort([
        [0, 1, 4, np.nan], [3, 5, 0, np.inf], [1, 2, np.nan, -np.inf], [np.nan] * 4,
    ], "ABCD")
    original = source.expression.copy()
    result = expression_result(source, FinderOptions(count=2), FinderCache(), None)
    expected = TruncatedSVD(n_components=1, random_state=42).fit(
        StandardScaler().fit_transform(np.array([[0, 3], [1, 5], [4, 0]], dtype=float))
    )
    audit = result.table.set_index("Gene")
    assert result.samples.tolist() == ["s0", "s1", "s2"]
    np.testing.assert_allclose(audit.loc[["A", "B"], "Score"], abs(expected.components_[0]))
    assert audit.loc[["C", "D"], "N"].tolist() == [2, 0]
    assert audit.loc[["C", "D"], "Reason"].str.len().gt(0).all()
    pd.testing.assert_frame_equal(source.expression, original)


def test_singular_ica_offers_a_method_for_constant_data():
    source = cohort([[1, 1, 1], [1, 1, 1]], "AB")
    with pytest.raises(ValueError, match="Standard Deviation"):
        expression_result(source, FinderOptions(method="ICA", count=1), FinderCache(), None)


@pytest.mark.parametrize("percentile", [None, 50])
def test_active_coverage_reports_partial_and_unmeasured_samples_before_variance(percentile):
    source = cohort([[0, 3, 5], [0, 1, 4], [1, 2, 1]], "ABC")
    target = cohort([
        [0, 2, np.inf, np.nan], [1, 3, np.nan, -np.inf], [5, 1, 9, np.nan],
    ], "ABC")
    opts = FinderOptions(count=3, percentile=percentile)
    ref = expression_result(source, opts, FinderCache(), None)
    projected = project_result(ref, target, opts, FinderCache(), None)
    audit = projected.counts.set_index("Stage")["Count"]
    assert audit["Partially measured active samples at intersection"] == 1
    assert audit["Unmeasured active samples at intersection"] == 1
    assert audit["Partially measured active genes at intersection"] == 3


def test_expression_finder_gene_limit_keeps_the_complete_reference():
    data = cohort(np.random.default_rng(42).normal(size=(3001, 8)), [f"G{i}" for i in range(3001)])
    cache = FinderCache()
    opts = FinderOptions(method=SD, count=3000)
    ranked = expression_result(data, opts, cache, b"source")
    assert len(ranked.genes) == 3000 and len(ranked.table) == 3001
    with pytest.raises(ValueError, match="output limit"):
        expression_result(data, replace(opts, count=3001), cache, b"source")
