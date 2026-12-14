from dataclasses import replace
from math import ceil

import numpy as np
import pandas as pd
import pytest
from scipy.stats import kruskal, mannwhitneyu
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import KBinsDiscretizer, StandardScaler
from statsmodels.stats.multitest import multipletests

from survsig_remastered import finder_stats as stats
from survsig_remastered.cohort import CohortData
from survsig_remastered.finder_core import (
    BINNED,
    CONTINUOUS,
    KRUSKAL,
    MANN,
    FinderCache,
    FinderOptions,
)
from survsig_remastered.finder_session import apply_finder


def cohort(sizes=(12, 12), n=30):
    groups = np.repeat(list("ABCDEFGH")[:len(sizes)], sizes)
    samples = pd.Index([f"s{i}" for i in range(len(groups))])
    expression = pd.DataFrame(
        np.random.default_rng(42).normal(size=(n, len(groups))), columns=samples,
        index=[f"G{i}" for i in range(n)],
    )
    return CohortData(
        "George-SCLC", expression, pd.DataFrame({"NE": groups}, index=samples),
        pd.DataFrame({"Time": 1, "Status": np.arange(len(groups)) % 2}, index=samples),
        "OS", ("NE",),
    )


def options(method, **kwargs):
    return FinderOptions(method=method, field="NE", groups=("A", "B"), **kwargs)


def result(data, opts):
    return stats.clinical_result(data, opts, FinderCache(), None)


def test_elbow_reuses_training_f_order_and_fits_only_selected_genes(monkeypatch):
    data = cohort(n=22)
    scores = np.r_[np.nan, np.inf, 120, 96, 72, 48, np.arange(16, 0, -1)]
    monkeypatch.setattr(stats, "_f_scores", lambda *args: scores)
    cache = FinderCache()
    manual = stats.clinical_result(data, options(CONTINUOUS, count=10), cache, b"ref")
    assert manual.details["Suggested K"] == 6 and len(manual.genes) == 10
    monkeypatch.setattr(stats, "_ordered_f", lambda *args: pytest.fail("rebuilt training ranking"))
    auto = apply_finder(data, data, options("Nearest Centroid", elbow=True), cache, b"ref", b"ref")
    assert auto.result.genes.tolist() == list(data.expression.index[1:7])
    assert auto.result.details["Applied K"] == 6
    assert auto.result.samples.equals(manual.samples)
    assert auto.result.samples.intersection(auto.result.held_out).empty
    assert auto.model_result[0].Genes.iloc[0].split(",") == auto.result.genes.tolist()
    with pytest.raises(ValueError, match="score ranking"):
        result(data, options(MANN, elbow=True))


def test_cross_cohort_budget_caps_transfer_only_and_reuses_all_tests(monkeypatch):
    reference = cohort(n=1602)
    reference.expression.iloc[:, :12] = 0
    reference.expression.iloc[:, 12:] = 1
    # Sparse survival annotations must not change the active matrix budget.
    x = pd.DataFrame(np.broadcast_to(np.float32(1), (1602, 10000)), index=reference.expression.index)
    active = replace(reference, cohort="TCGA", expression=x, annotations=pd.DataFrame(index=x.columns),
                     survival=reference.survival.iloc[:0], subtype_fields=())
    cache = FinderCache()
    auto = options(MANN)
    run = apply_finder(reference, active, auto, cache, b"source", b"full")
    assert run.settings["Transfer limit"].iloc[0] == 750
    assert run.result.details["Significant in direction"] == 1602
    assert len(run.result.genes) == 750 and any("750" in warning for warning in run.result.warnings)
    assert run.result.table["Adjusted P"].count() == 1602
    monkeypatch.setattr(stats, "_raw_result", lambda *args: pytest.fail("recomputed reference"))
    monkeypatch.setattr(stats, "multipletests", lambda *args, **kwargs: pytest.fail("recomputed correction"))
    with pytest.raises(ValueError, match="750"):
        apply_finder(reference, active, replace(auto, count=751), cache, b"source", b"full")
    fewer = replace(active, expression=x.iloc[:, :5000], annotations=active.annotations.iloc[:5000])
    run = apply_finder(reference, fewer, auto, cache, b"source", b"half")
    assert len(run.result.genes) == 800
    hits = apply_finder(reference, fewer, replace(auto, count=1500), cache, b"source", b"half")
    assert len(hits.result.genes) == 1500 and len(hits.result.table) == 1602


def test_categories_and_real_endpoint_only():
    data = cohort()
    for name in ("Sample ID", "Time", "Overall Survival Status", "Survival_months", "Status", "relapse_status"):
        data.annotations[name] = data.annotations.NE
    data.annotations.loc[data.expression.columns[:3], "NE"] = ["", "NA", " NaN "]
    fields = stats.clinical_fields(data)
    assert set(fields) == {"NE", "OS Status (event)"}
    assert fields["NE"].to_dict() == {"A": 9, "B": 12}
    assert stats.clinical_default(data, fields) == "NE"
    assert list(stats.clinical_fields(replace(data, cohort="TCGA"))) == ["NE"]
    data.annotations["Smoking_status"] = data.annotations.NE
    data.annotations["Somatic Status"] = data.annotations.NE
    assert set(stats.clinical_fields(replace(data, endpoint="DFI"))) == {
        "NE", "DFI Status (event)", "Smoking_status", "Somatic Status",
    }


@pytest.mark.parametrize("method", [CONTINUOUS, BINNED])
def test_scores_and_tie_order_match_train_only_select_k_best(method, monkeypatch):
    data = cohort((13, 11), n=33)
    data.expression.loc["G0"] = data.expression.loc["G1"]
    x = data.expression.T
    labels = data.annotations.NE
    train, _ = train_test_split(
        x.index, test_size=ceil(len(x) * 0.2), stratify=labels, random_state=42,
    )
    values = StandardScaler().fit_transform(x.loc[train])
    if method == BINNED:
        values = KBinsDiscretizer(n_bins=10, encode="ordinal", strategy="uniform").fit_transform(values)
    selector = SelectKBest(f_classif, k=15).fit(values, labels.loc[train])
    cache = FinderCache()
    opts = options(method, count=15)
    out = stats.clinical_result(data, opts, cache, b"source")
    assert out.genes.equals(x.columns[selector.get_support()])
    assert out.samples.equals(train)
    np.testing.assert_allclose(out.table.set_index("Gene").loc[x.columns, "Score"], selector.scores_)
    monkeypatch.setattr(stats, "f_classif", lambda *a: pytest.fail("recomputed F"))
    assert len(stats.clinical_result(data, replace(opts, count=5), cache, b"source").genes) == 5


def test_f_training_missingness_perfect_signal_and_legacy():
    data = cohort((10, 10), 4)
    opts = options(CONTINUOUS, count=4)
    train = result(data, opts).samples
    held = data.expression.columns.difference(train)
    data.expression.loc["G0"] = 1
    data.expression.loc["G1"] = [0] * 10 + [1] * 10
    data.expression.loc["G2", train[0]] = np.inf
    data.expression.loc["G3", held[0]] = np.nan
    out = result(data, opts)
    assert out.genes.tolist() == ["G1", "G3"]
    assert out.samples.equals(train)
    row = out.table.set_index("Gene").loc["G1"]
    assert row["Score"] == np.inf and row["Rank"] == 1
    legacy = result(data, replace(opts, legacy=True))
    assert len(legacy.samples) == 14
    assert len(legacy.genes) == 4


def test_mixed_ties_exact_missing_and_global_correction(monkeypatch):
    data = cohort((7, 7), 12)
    data.expression.loc["G0"] = 0
    data.expression.loc["G1", ["s0", "s1", "s2", "s3", "s4"]] = np.nan
    data.expression.loc["G2", ["s1", "s2"]] = np.inf
    data.expression.loc["G3"] = [0] * 7 + [1] * 7
    data.expression.loc["G4"] = np.arange(14)[::-1]
    opts = options(MANN, count=3000)
    out = result(data, opts)
    table = out.table.set_index("Gene")
    for gene in data.expression.index[2:]:
        row = data.expression.loc[gene]
        a, b = [v[np.isfinite(v)] for v in np.split(row.to_numpy(), 2)]
        stat, p = mannwhitneyu(a, b, alternative="two-sided")
        assert table.at[gene, "Score"] == stat
        assert table.at[gene, "P"] == pytest.approx(p)
        assert table.at[gene, "Difference"] == np.median(a) - np.median(b)
    valid = table.P.dropna()
    assert len(valid) == 10 and table.at["G1", "N · A"] == 2
    np.testing.assert_allclose(table.loc[valid.index, "Adjusted P"], multipletests(valid, method="fdr_bh")[1])
    monkeypatch.setattr(stats, "scan_block_size", lambda _: 1)
    pd.testing.assert_frame_equal(out.table, result(data, opts).table)
    rev = result(data, replace(opts, groups=("B", "A"))).table.set_index("Gene")
    np.testing.assert_allclose(rev["Difference"], -table["Difference"])
    np.testing.assert_allclose(rev["P"], table["P"])
    up = result(data, replace(opts, direction="Higher in A"))
    assert "G4" in up.genes and "G3" not in up.genes


def test_rank_cache_reuses_raw_then_adjusted_and_changes_with_labels(monkeypatch):
    data = cohort()
    opts = options(KRUSKAL)
    cache = FinderCache()
    def run(**changes):
        return stats.clinical_result(data, replace(opts, **changes), cache, b"data")
    original = run()
    with monkeypatch.context() as patch:
        patch.setattr(stats, "kruskal", lambda *a, **k: pytest.fail("repeated rank tests"))
        run(correction="holm")
        patch.setattr(stats, "multipletests", lambda *a, **k: pytest.fail("repeated correction"))
        run(alpha=0.01, direction="Higher in B", count=3)
    data.annotations.loc[["s0", "s14"], "NE"] = ["B", "A"]
    assert not original.table.equals(run().table)


def test_prefilter_scope_and_multigroup_counts():
    data = cohort((10, 10, 10), 101)
    data.expression.iloc[:, :] = np.tile(np.arange(10), 3)
    data.expression.loc["G0"] = [0] * 10 + [0.1] * 10 + [100] * 10
    kw = result(data, options(KRUSKAL, top=100))
    assert kw.genes.tolist() == ["G0"]
    u = result(data, options(MANN, top=100))
    assert not len(u.genes) and u.table.set_index("Gene").loc["G0", "Reason"]
    many = cohort((3,) * 8, 2)
    all_groups = replace(options(KRUSKAL), groups=tuple("ABCDEFGH"))
    table = result(many, all_groups).table.set_index("Gene")
    assert "Difference" not in table and table.at["G1", "N · H"] == 3
    assert table.at["G1", "Score"] == pytest.approx(kruskal(*np.split(many.expression.loc["G1"].values, 8)).statistic)
    with pytest.raises(ValueError):
        result(many, replace(all_groups, method=MANN))


def test_balancing_projection_does_not_remove_incomplete_test_genes():
    data = cohort((9, 6), 4)
    data.expression.loc["G1", "s0"] = np.nan
    opts = options(KRUSKAL, balance=True, representative="Medoid", balance_components=None)
    out = result(data, opts)
    assert len(out.samples) == 12
    assert np.isfinite(out.table.set_index("Gene").at["G1", "P"])
    assert len(data.expression.columns) == 15
    with pytest.raises(ValueError, match="Pearson"):
        result(data, replace(opts, distance="Pearson", balance_components=1))


@pytest.mark.parametrize("method,model", [(CONTINUOUS, "Nearest Centroid"), (BINNED, "Categorical Naive Bayes")])
def test_model_never_learns_from_holdout_and_rejects_missing_group(method, model):
    data = cohort((15, 15))
    opts = options(method, count=8)
    out = result(data, opts)
    held = data.expression.columns.difference(out.samples)
    metrics, matrix = stats.evaluate_model(data, opts, FinderCache(), None, model)
    assert metrics["Usable test"].sum() == 6 and matrix.shape == (2, 2)
    assert matrix.values.sum() == 6 and matrix.index.name == "Observed"
    assert metrics["Balanced accuracy"].between(0, 1).all()
    data.expression.loc[out.genes[0], held[0]] = np.inf
    reduced, _ = stats.evaluate_model(data, opts, FinderCache(), None, model)
    assert reduced["Usable test"].sum() == 5
    assert reduced["Genes"].equals(metrics["Genes"])
    assert result(data, opts).genes.equals(out.genes)
    data.expression.loc[out.genes[0], held] = np.nan
    for changes in ({}, {"legacy": True}, {"balance": True}):
        with pytest.raises(ValueError):
            stats.evaluate_model(data, replace(opts, **changes), FinderCache(), None, model)


def test_model_training_is_optional_and_cached_across_repeat_requests(monkeypatch):
    data = cohort((20, 20))
    opts = options(CONTINUOUS, count=10)
    calls = []
    original = stats.MLPClassifier.fit

    def counted(self, *args, **kwargs):
        calls.append(self.random_state)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(stats.MLPClassifier, "fit", counted)
    cache = FinderCache()
    selected = stats.clinical_result(data, opts, cache, b"source")
    assert not calls
    monkeypatch.setattr(stats, "f_classif", lambda *a: pytest.fail("recomputed F"))
    for model in ("ANN", "Nearest Centroid", "ANN"):
        metrics, _ = stats.evaluate_model(data, opts, cache, b"source", model)
        assert metrics["Genes"].iloc[0].split(",") == selected.genes.tolist()
    assert calls == [42]


# Observed rows and predicted columns A, B from the original mlp_scipy, clanc
# and catBN on this fixture. Equal F rankings must still fit different models.
@pytest.mark.parametrize("method,model,matrix", [
    ("Artificial Neural Network", "ANN", [[3, 1], [1, 3]]),
    ("Nearest Centroid", "Nearest Centroid", [[3, 1], [0, 4]]),
    ("Naive Bayes", "Categorical Naive Bayes", [[2, 2], [2, 2]]),
])
def test_original_methods_fit_reference_genes_before_active_projection(method, model, matrix):
    data = cohort((22, 18))
    target = cohort(n=3)
    opts = options(method, count=12)
    run = apply_finder(data, target, opts, FinderCache(), b"ref", b"active")
    train, test = train_test_split(data.expression.columns, test_size=0.2, random_state=42, stratify=data.annotations.NE)
    values = StandardScaler().fit_transform(data.expression[train].T)
    if method == "Naive Bayes":
        values = KBinsDiscretizer(n_bins=10, encode="ordinal", strategy="uniform").fit_transform(values)
    selector = SelectKBest(f_classif, k=12).fit(values, data.annotations.NE.loc[train])
    expected = data.expression.index[selector.get_support()]
    assert run.result.genes.equals(target.expression.index.intersection(expected, sort=False))
    metrics = run.exports()["finder_model_metrics.csv"].table
    assert metrics.Model.unique().tolist() == [model]
    assert metrics.Genes.iloc[0].split(",") == list(expected)
    assert metrics["Usable test"].sum() == len(test)
    np.testing.assert_array_equal(run.exports()["finder_confusion_matrix.csv"].table, matrix)


def test_published_models_share_rank_cache_but_use_the_actual_filtered_split(monkeypatch):
    data = cohort((31, 14))
    data.expression.loc["G0", "s32"] = np.nan
    cache = FinderCache()
    opts = options("Artificial Neural Network", count=8)

    def apply(**kwargs):
        return apply_finder(data, data, replace(opts, **kwargs), cache, b"source", b"source")

    ann = apply()
    with monkeypatch.context() as patch:
        patch.setattr(stats, "f_classif", lambda *a: pytest.fail("recomputed continuous F"))
        patch.setattr(stats.MLPClassifier, "fit", lambda *a: pytest.fail("refitted ANN"))
        other = apply(method="Nearest Centroid")
        assert other.result.genes.equals(ann.result.genes)
        assert other.exports()["finder_model_metrics.csv"].table.Model.iloc[0] == "Nearest Centroid"
        assert apply().exports()["finder_model_metrics.csv"].table.Model.iloc[0] == "ANN"
    for legacy, balance, n, held in [(True, False, 44, 9), (False, True, 28, 6), (True, True, 26, 6)]:
        run = apply(legacy=legacy, balance=balance)
        metrics = run.exports()["finder_model_metrics.csv"].table
        assert metrics["Held out"].sum() == held
        assert metrics.Training.sum() == n - held
        assert run.result.samples.intersection(run.result.held_out).empty
        if legacy:
            assert "s32" not in run.result.samples.union(run.result.held_out)
        if balance:
            assert "balanc" in metrics.Scope.iloc[0].lower()
            assert any("balanc" in notice.lower() for notice in run.result.warnings)


def test_missing_test_measurements_keep_ranked_list_without_stale_classifier_results():
    data = cohort((15, 15))
    opts = options("Nearest Centroid", count=8)
    cache = FinderCache()
    original = apply_finder(data, data, opts, cache, b"v1", b"v1")
    assert "finder_confusion_matrix.csv" in original.exports()
    data.expression.loc[:, original.result.held_out] = np.nan
    run = apply_finder(data, data, opts, cache, b"v2", b"v2")
    assert run.result.genes.equals(original.result.genes)
    assert run.result.warnings and "finder_confusion_matrix.csv" not in run.exports()
    assert "finder_model_metrics.csv" not in run.exports()
    assert run.settings["Model status"].iloc[0] != original.settings["Model status"].iloc[0]


def test_constant_rank_test_and_single_hit_have_complete_reports():
    data = cohort((8, 8), 3)
    data.expression.iloc[:, :] = 0
    opts = options(MANN)
    empty = result(data, opts)
    assert empty.genes.empty and len(empty.table) == 3 and empty.table.P.isna().all()
    assert empty.table["Reason"].ne("").all()
    data.expression.loc["G1"] = [0] * 8 + [1] * 8
    single = result(data, opts)
    assert single.genes.tolist() == ["G1"] and single.details["Tested genes"] == 1
    assert result(data, replace(opts, direction="Higher in A")).genes.empty


def test_balance_reduction_preserves_representatives(monkeypatch):
    opts = options(KRUSKAL, balance=True, balance_top=5)
    data, cache = cohort((15, 9)), FinderCache()
    full = stats.clinical_result(data, opts, cache, b"source")
    monkeypatch.setattr(stats, "_representatives", lambda *a: pytest.fail("repeated projection"))
    small = stats.clinical_result(data, replace(opts, keep_genes=8), cache, b"source")
    assert full.samples.equals(small.samples) and small.details["Tested genes"] == 8
    assert full.details["Tested genes"] == 30


def test_unmeasured_candidates_are_removed_after_the_holdout_is_fixed():
    data = cohort((20, 20))
    opts = options(CONTINUOUS, count=10)
    train = result(data, opts).samples
    held = data.expression.columns.difference(train)
    data.expression.loc[:, train[0]] = np.nan
    data.expression.loc[:, held[0]] = np.inf
    updated = result(data, opts)
    assert updated.samples.equals(train[1:])
    metrics, matrix = stats.evaluate_model(data, opts, FinderCache(), None, "Nearest Centroid")
    assert metrics["Training"].sum() == len(train) - 1
    assert metrics["Held out"].sum() == len(held)
    assert metrics["Usable test"].sum() == matrix.values.sum() == len(held) - 1
    assert metrics["Genes"].iloc[0].split(",") == updated.genes.tolist()


def test_clinical_finder_limits_transfers_without_truncating_the_screen():
    data = cohort(n=3001)
    screen = result(data, options(CONTINUOUS, count=3000))
    assert len(screen.table) == 3001 and len(screen.genes) == 3000
    with pytest.raises(ValueError, match="3000"):
        result(data, options(CONTINUOUS, count=3001))
