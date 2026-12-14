from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix
from scipy.stats import false_discovery_control, fisher_exact

from survsig_remastered import ontology_stats as ora
from survsig_remastered.ontology_inputs import COHORT, Inputs, Query, audit
from survsig_remastered.ontology_runs import OntologySession


def _genes(*indices):
    return tuple(f"G{i}" for i in indices)


def _reference(aspect="BP", revision="v1", n=41):
    # T1 and T2 overlap, T3 is too small, T4 contains the whole population.
    # T5 is large enough but has no hit in the first few genes.
    symbols = {f"G{i}": (str(i),) for i in range(n)}
    symbols.update({"Alias": ("1",), "Double": ("1", "12", "100"), "Unannotated": ("100",)})
    matrix = np.zeros((5, n), dtype=np.uint8)
    matrix[0, :10] = 1
    matrix[1, 1:13] = 1
    matrix[2, :9] = 1
    matrix[3, :] = 1
    matrix[4, -11:] = 1
    return SimpleNamespace(
        aspect=aspect, revision=revision, release="local", symbols=symbols,
        gene_ids=tuple(str(i) for i in range(n)), matrix=csr_matrix(matrix),
        term_ids=("T1", "T2", "T3", "T4", "T5"), names=tuple("abcde"),
    )


BACKGROUND = _genes(*range(40)) + ("Alias", "G1", "Unannotated", "Unknown")
GROUP = _genes(0, 1, 2, 13) + ("G1", "Unannotated", "Unknown", "G40")


def test_universe_intersection_counts_ratios_and_upper_tail_fisher():
    df = ora.enrich(_reference(), BACKGROUND, {"Gene List": GROUP}).set_index("ID")
    assert set(df.index) == {"T1", "T2", "T4"}
    assert df.loc["T1", "Description"] == "a"
    assert df.loc["T1", "geneID"] == "G0/G1/G2"
    assert df.loc["T2", "geneID"] == "G1/G2"
    assert df.loc["T2", "EntrezID"] == "1/2"
    assert df.loc["T4", "EntrezID"] == "0/1/2/13"
    for term, k, m in [("T1", 3, 10), ("T2", 2, 12), ("T4", 4, 40)]:
        row = df.loc[term]
        assert (row.Count, row.n, row.M, row.N) == (k, 4, m, 40)
        assert row.GeneRatio == k / 4 and row.BgRatio == m / 40
        expected = fisher_exact([[k, 4-k], [m-k, 36-m+k]], alternative="greater").pvalue
        assert row.pvalue == pytest.approx(expected, rel=1e-12)
    np.testing.assert_allclose(df.loc[["T1", "T2", "T4"], "p.adjust"],
                               df.loc[["T1", "T2", "T4"], "pvalue"] * [3, 1.5, 1])


def test_annotated_entrez_ids_count_once_even_with_ambiguous_mappings():
    groups = {"01": ("Double", "Double"), "1": ("G12", "Alias", "G1")}
    df = ora.enrich(_reference("KEGG"), BACKGROUND, groups).set_index(["Cluster", "ID"])
    assert df["Ontology"].eq("KEGG").all()
    assert df["n"].eq(2).all()
    assert df.loc[("01", "T2"), "Count"] == 2
    assert df.loc[("01", "T2"), "geneID"] == "Double"
    assert df.loc[("01", "T2"), "EntrezID"] == "1/12"
    assert set(df.loc[("1", "T2"), "geneID"].split("/")) == {"G1", "Alias", "G12"}
    assert set(df.loc[("1", "T1"), "geneID"].split("/")) == {"G1", "Alias"}
    assert df.loc[("1", "T1"), "Count"] == 1


def test_selected_only_background_limits_membership_and_changes_term_sizes():
    ref = _reference()
    cohort = ora.enrich(ref, BACKGROUND, {"a": GROUP})
    selected = ora.enrich(ref, _genes(*range(1, 20)), {"a": GROUP})
    assert "T1" in set(cohort.ID) and "T1" not in set(selected.ID)
    assert selected.N.eq(19).all() and selected.n.eq(3).all()
    assert selected.loc[selected.ID == "T2", "pvalue"].iat[0] != cohort.loc[cohort.ID == "T2", "pvalue"].iat[0]


def test_no_eligible_group_or_term_preserves_typed_empty_schema():
    ref = _reference()
    groups = {"empty": (), "missing": ("Unknown", "Unannotated"), "identical": BACKGROUND}
    valid = ora.enrich(ref, BACKGROUND, {"ok": GROUP})
    mixed = ora.enrich(ref, BACKGROUND, {**groups, "ok": GROUP})
    pd.testing.assert_frame_equal(mixed, valid)
    for df in (
        ora.enrich(ref, BACKGROUND, groups),
        ora.enrich(ref, (), {"a": GROUP}),
        ora.enrich(ref, BACKGROUND, {}),
        ora.enrich(ref, BACKGROUND, {"a": _genes(20)}, max_size=10),
    ):
        assert df.empty
        assert list(df.columns) == list(valid.columns)
        assert pd.api.types.is_numeric_dtype(df["GeneRatio"])
        filtered = ora.filter_results(df, 0.05, 0.2)
        assert filtered["passes_filters"].dtype == bool


def test_large_intersections_do_not_overflow_binary_storage():
    ref = _reference(n=1001)
    groups = {"many": _genes(*range(400))}
    result = ora.enrich(ref, _genes(*range(1000)), groups, max_size=1000)
    row = result.loc[result.ID == "T4"].iloc[0]
    assert (row.Count, row.M, row.n, row.N) == (400, 1000, 400, 1000)
    assert row.pvalue == 1
    assert "T4" not in set(ora.enrich(ref, _genes(*range(1001)), groups, max_size=1000).ID)


def test_default_upper_bound_is_inclusive_and_expands_without_new_tails(monkeypatch):
    ref = _reference(n=501)
    groups = {"a": _genes(1, 2, 3)}
    cache = ora.make_cache()
    assert "T4" in set(ora.enrich(ref, _genes(*range(500)), groups, cache=cache).ID)
    background = _genes(*range(501))
    assert "T4" not in set(ora.enrich(ref, background, groups, cache=cache).ID)
    monkeypatch.setattr(ora.hypergeom, "sf", lambda *_: pytest.fail("unnecessary tail evaluation"))
    assert "T4" in set(ora.enrich(ref, background, groups, max_size=501, cache=cache).ID)


def test_minimum_is_inclusive_and_rebuilds_correction_without_new_tails(monkeypatch):
    ref = _reference()
    cache = ora.make_cache()
    groups = {"a": GROUP}
    default = ora.enrich(ref, BACKGROUND, groups, cache=cache)
    monkeypatch.setattr(ora.hypergeom, "sf", lambda *_: pytest.fail("unnecessary tail evaluation"))
    expanded = ora.enrich(ref, BACKGROUND, groups, minimum=9, cache=cache)
    assert expanded.ID.tolist() == ["T1", "T2", "T3", "T4"]
    np.testing.assert_allclose(expanded["p.adjust"], false_discovery_control(expanded.pvalue))
    np.testing.assert_allclose(expanded.qvalue, ora._qvalues(expanded.pvalue.to_numpy()))
    assert expanded.loc[expanded.ID == "T3", "M"].item() == 9
    tight = ora.enrich(ref, BACKGROUND, groups, minimum=9, max_size=9, cache=cache)
    assert tight.ID.tolist() == ["T3"]
    assert tight.pvalue.item() == tight["p.adjust"].item()
    pd.testing.assert_frame_equal(default, ora.enrich(ref, BACKGROUND, groups, cache=cache))


@pytest.mark.parametrize(("minimum", "maximum"), [(0, 10), (10, 9), (10, 1001)])
def test_invalid_size_bounds_rejected_even_without_eligible_queries(minimum, maximum):
    with pytest.raises(ValueError, match="size"):
        ora.enrich(_reference(), (), {}, max_size=maximum, minimum=minimum)


def test_singleton_size_is_measured_in_the_annotated_background():
    exclusions = {}
    rows = ora.enrich(_reference(), _genes(0, 30, 31), {"a": _genes(0), "b": _genes(30)},
                      max_size=1, minimum=1, exclusions=exclusions)
    assert rows.ID.tolist() == ["T1", "T3"]
    assert rows.M.eq(1).all() and rows.Count.eq(1).all()
    np.testing.assert_allclose(rows["p.adjust"], 1 / 3)
    assert exclusions == {("BP", "a"): (0, 1), ("BP", "b"): (0, 2)}


def test_session_tracks_overlapping_size_exclusions_even_for_empty_families(monkeypatch):
    # T4 is always above the 1000-gene ceiling. T5 has no hits, so it is never
    # counted as a size exclusion. The same cluster names recur across branches.
    refs = (_reference("BP", n=1001), _reference("MF", n=1001))
    refs[1].matrix = refs[1].matrix.multiply(np.array([[1], [1], [0], [1], [1]])).tocsr()
    clusters = (("hits", _genes(0, 1, 2)), ("large", _genes(99)), ("empty", ("unknown",)))
    inputs = Inputs("fixture", None, ("sample",), _genes(*range(1001)),
                    tuple(symbol for _, symbols in clusters for symbol in symbols), clusters)
    query = Query(inputs, COHORT, tuple(dict(clusters)), tuple((ref.aspect, ref.revision) for ref in refs))
    mapping = audit(query, refs)
    session = OntologySession()
    first = session.apply(query, refs, mapping, "BH", 500, (.05, .2), requested=True)
    assert first.minimum == 10
    cols = ["BelowMinSize", "AboveMaxSize", "Tested"]
    assert first.settings[cols].values.tolist() == [
        [1, 1, 2], [0, 1, 0], [0, 0, 0],
        [0, 1, 2], [0, 1, 0], [0, 0, 0],
    ]
    monkeypatch.setattr(ora.hypergeom, "sf", lambda *_: pytest.fail("unnecessary tail evaluation"))
    empty = session.apply(query, refs, mapping, "BH", 11, (.05, .2), requested=False, minimum=11)
    assert empty.table.empty and empty.minimum == 11
    assert empty.settings[cols].values.tolist() == [
        [2, 2, 0], [0, 1, 0], [0, 0, 0],
        [1, 2, 0], [0, 1, 0], [0, 0, 0],
    ]
    relaxed = session.apply(query, refs, mapping, "BH", 11, (.05, .2), requested=False, minimum=1)
    assert relaxed.settings.MinSize.eq(1).all()
    assert relaxed.settings[cols].iloc[0].tolist() == [0, 2, 2]
    edited = session.apply(query, refs, mapping, "BH", 11, (1., 1.), requested=False, minimum=1)
    assert edited.settings.Passing.equals(edited.settings.Tested)
    pd.testing.assert_frame_equal(edited.settings[cols], relaxed.settings[cols])
    assert edited.started == relaxed.started
    assert session.apply(query, refs, mapping, "BH", 11, (1., 1.), requested=True, minimum=1) is edited


def test_batched_overlaps_match_individual_queries_across_sizes_and_empty_groups():
    ref = _reference(n=1100)
    background = _genes(*range(1100))
    # T4 now exceeds 1000, so several annotated groups have no eligible terms.
    groups = {f"C{i}": _genes(*range(i % 30, i % 30 + 1 + i // 10)) for i in range(43)}
    together = ora.enrich(ref, background, groups)
    separate = pd.concat([
        ora.enrich(ref, background, {label: members}) for label, members in groups.items()
    ], ignore_index=True)
    pd.testing.assert_frame_equal(together, separate)
    assert "C23" not in set(together.Cluster)
    assert ora.enrich(ref, background, {"empty": _genes(15)}).empty


def test_repeated_margins_share_tail_evaluation_but_retain_all_hypotheses(monkeypatch):
    ref = _reference()
    sf = ora.hypergeom.sf
    inputs = []

    def trace(k_minus_one, population, size, query):
        inputs.extend(zip(k_minus_one, size, query))
        return sf(k_minus_one, population, size, query)

    monkeypatch.setattr(ora.hypergeom, "sf", trace)
    groups = {"a": _genes(0, 1, 2), "b": _genes(0, 1, 3)}
    result = ora.enrich(ref, BACKGROUND, groups)
    # T3 (size 9) is now selectable. Its tail is shared like the other three,
    # while the default correction family still excludes it in both groups.
    assert len(inputs) == len(set(inputs)) == 4
    assert {m for _, m, _ in inputs} == {9, 10, 12, 40}
    assert len(result) == 6
    smallest = result.loc[result.ID == "T1"]
    np.testing.assert_allclose(smallest["p.adjust"], 3 * smallest.pvalue)


@pytest.mark.parametrize(("method", "expected"), [
    ("none", [0.032, 0.01, 0.027, 0.08, 0.5]),
    ("BH", [0.16 / 3, 0.05, 0.16 / 3, 0.1, 0.5]),
    ("BY", [0.16 * 137 / 180, 0.05 * 137 / 60, 0.16 * 137 / 180, 0.1 * 137 / 60, 1]),
    ("bonferroni", [0.16, 0.05, 0.135, 0.4, 1]),
    ("holm", [0.108, 0.05, 0.108, 0.16, 0.5]),
    ("hochberg", [0.096, 0.05, 0.096, 0.16, 0.5]),
    ("hommel", [0.096, 0.05, 0.081, 0.16, 0.5]),
])
def test_adjustment_methods_with_unsorted_probabilities(method, expected):
    p = np.array([0.032, 0.01, 0.027, 0.08, 0.5])
    np.testing.assert_allclose(ora._adjust(p, method), expected, rtol=1e-13)
    np.testing.assert_allclose(ora._adjust(np.array([0.07]), method), [0.07])


def test_fast_holm_matches_statsmodels_with_ties_and_clipping():
    p = np.array([0.001, 0.8, 0.005, 0.005, 0.0, 1.0, 0.75])
    np.testing.assert_array_equal(ora._adjust(p, "holm"), ora.multipletests(p, method="holm")[1])


def test_storey_qvalues_include_lambda_handle_ties_and_fail_when_pi0_zero():
    p = np.array([0.05, 0.01, 0.01, 0.5])
    np.testing.assert_allclose(ora._qvalues(p), np.array([0.2/3, 0.02, 0.02, 0.5]) * 2/3.8)
    assert np.isnan(ora._qvalues(np.array([0.001]))).all()
    assert np.isnan(ora._qvalues(np.array([0.001, 0.02]))).all()
    np.testing.assert_allclose(ora._qvalues(np.array([0.05])), [0.05])
    np.testing.assert_allclose(ora._qvalues(np.array([0.9, 0.8])), [0.9, 0.9])


def test_families_independent_per_group_even_when_one_q_estimate_fails():
    ref = _reference()
    groups = {"01": _genes(*range(10)), "1": _genes(0, 23)}
    full = ora.enrich(ref, BACKGROUND, groups, max_size=10)
    assert full["Cluster"].tolist() == ["01", "1"]
    assert full["q_filter_applied"].tolist() == [False, True]
    assert pd.isna(full.iloc[0].qvalue)
    assert full.iloc[1].qvalue == pytest.approx(full.iloc[1].pvalue)
    filtered = ora.filter_results(full, 1, 0.001)
    assert filtered.passes_filters.tolist() == [True, False]
    for label, genes in groups.items():
        one = ora.enrich(ref, BACKGROUND, {"Gene List": genes}, max_size=10)
        rows = full.loc[full.Cluster == label].reset_index(drop=True)
        pd.testing.assert_frame_equal(rows, one.assign(Cluster=label))


def test_filters_are_inclusive_require_both_p_columns_and_return_a_copy():
    df = pd.DataFrame({
        "pvalue": [0.05, 0.051, 0.04, 0.04], "p.adjust": [0.05, 0.04, 0.051, 0.04],
        "qvalue": [0.2, 0.1, 0.1, 0.201], "q_filter_applied": True,
    })
    filtered = ora.filter_results(df, 0.05, 0.2)
    assert filtered.passes_filters.tolist() == [True, False, False, False]
    filtered.loc[0, "qvalue"] = 0.0
    assert "passes_filters" not in df and df.qvalue.iat[0] == 0.2


def test_cache_reuses_only_mathematically_identical_stages(monkeypatch):
    ref = _reference()
    cache = ora.make_cache()
    calls = []

    def trace(func):
        def wrapped(*args, **kwargs):
            calls.append(func.__name__)
            return func(*args, **kwargs)
        return wrapped

    for name in ("_background", "_qvalues", "_adjust"):
        monkeypatch.setattr(ora, name, trace(getattr(ora, name)))
    monkeypatch.setattr(ora.hypergeom, "sf", trace(ora.hypergeom.sf))
    first = ora.enrich(ref, BACKGROUND, {"Gene List": GROUP}, cache=cache)
    assert calls.count("sf") == calls.count("_background") == 1
    first.loc[0, "pvalue"] = -1
    calls.clear()
    alias = {"renamed": ("G13", "G2", "Alias", "G0")}
    warm = ora.enrich(ref, BACKGROUND[::-1], alias, cache=cache)
    assert warm["pvalue"].ge(0).all() and "Alias" in warm.geneID.iat[0]
    assert not calls
    new_method = ora.enrich(ref, BACKGROUND, alias, method="BY", cache=cache)
    assert calls == ["_adjust"]
    np.testing.assert_equal(warm.qvalue.to_numpy(), new_method.qvalue.to_numpy())
    calls.clear()
    smaller = ora.enrich(ref, BACKGROUND, alias, max_size=10, cache=cache)
    assert smaller["p.adjust"].iat[0] == smaller.pvalue.iat[0]
    assert sorted(calls) == ["_adjust", "_qvalues"]
    calls.clear()
    groups = {**alias, "new": _genes(1, 8, 12), "same": GROUP}
    ora.enrich(ref, BACKGROUND, groups, max_size=10, cache=cache)
    assert calls.count("sf") == calls.count("_adjust") == 1
    assert "_background" not in calls
    calls.clear()
    ora.enrich(ref, BACKGROUND, {**groups, "new": _genes(1, 9, 12)}, max_size=10, cache=cache)
    assert calls.count("sf") == calls.count("_adjust") == 1
    assert "_background" not in calls


def test_reference_background_and_session_isolation_with_ttl(monkeypatch):
    now = 100
    monkeypatch.setattr(ora, "monotonic", lambda: now)
    cache, other = ora.make_cache(), ora.make_cache()
    assert cache.max_entries == 8 and cache.max_bytes == 32 * 1024**2
    group = {"a": GROUP}
    refs = [_reference(aspect) for aspect in ("BP", "MF", "CC")]
    bp = ora.enrich(refs[0], BACKGROUND, group, cache=cache)
    all_go = pd.concat([ora.enrich(ref, BACKGROUND, group, cache=cache) for ref in refs])
    pd.testing.assert_frame_equal(all_go.loc[all_go.Ontology == "BP"], bp)
    assert len(cache.cache) == 3 and not other.cache
    ora.enrich(_reference(revision="new"), BACKGROUND, group, cache=cache)
    ora.enrich(refs[0], BACKGROUND[1:], group, cache=cache)
    assert len(cache.cache) == 5 and 0 < cache.size <= cache.max_bytes
    now += ora.ML_CACHE_TTL_SECONDS - 1
    ora.enrich(refs[0], BACKGROUND, group, cache=cache)
    assert len(cache.cache) == 5
    now += 1
    cache.prune_expired()
    assert cache.size == 0 and not cache.cache


def test_cache_byte_limit_and_lru_evict_whole_background_packs():
    cache = ora.make_cache(max_entries=2)
    for rev in ("v1", "v2", "v1", "v3"):
        ora.enrich(_reference(revision=rev), BACKGROUND, {"a": GROUP}, cache=cache)
        if rev == "v1":
            recent = next(reversed(cache.cache))
    assert len(cache.cache) == 2 and recent in cache.cache
    tiny = ora.make_cache(max_bytes=8)
    result = ora.enrich(_reference(), BACKGROUND, {"a": GROUP}, cache=tiny)
    assert not result.empty and tiny.size == 0 and not tiny.cache


def test_invalid_adjustment_is_reported_even_if_no_terms_are_tested():
    with pytest.raises(ValueError, match="adjustment"):
        ora.enrich(_reference(), (), {}, method="typo")


def test_ontology_session_expands_only_requested_hits_and_reuses_families(monkeypatch):
    refs = (_reference("BP"), _reference("MF"))
    groups = (("01", ("Double", "Double")), ("1", ("G12", "Alias", "G1")))
    inputs = Inputs("fixture", "v1", ("sample",), BACKGROUND, ("Double", "G12", "Alias", "G1"), groups)
    query = Query(inputs, COHORT, ("01", "1"), tuple((ref.aspect, ref.revision) for ref in refs))
    mapping = audit(query, refs)
    session = OntologySession()
    expected = ora.filter_results(pd.concat(
        [ora.enrich(ref, BACKGROUND, dict(groups), method="BY") for ref in refs], ignore_index=True
    ), 0.1, 0.2)
    calls = []
    expand = ora.Overlaps.strings

    def trace(self, row):
        calls.append(row)
        return expand(self, row)

    monkeypatch.setattr(ora.Overlaps, "strings", trace)
    first = session.apply(query, refs, mapping, "BH", 500, (.05, .2), requested=True)
    assert "geneID" not in first.summary and "EntrezID" not in first.summary
    monkeypatch.setattr(ora, "_overlap", lambda *_: pytest.fail("unnecessary overlap calculation"))
    adjusted = session.apply(query, refs, mapping, "BY", 500, (.1, .2), requested=False)
    assert adjusted.overlaps is first.overlaps and adjusted.started == first.started
    exports = {}
    adjusted.export(exports)
    assert not calls
    details = adjusted.expanded(adjusted.summary.iloc[[-1, 0]])
    assert len(calls) == 2
    pd.testing.assert_frame_equal(details, expected.iloc[[-1, 0]])
    pd.testing.assert_frame_equal(exports[query.filename + "_terms.csv"].table, expected)
    assert len(calls) == len(expected) + 2
