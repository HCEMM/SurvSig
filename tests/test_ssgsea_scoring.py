from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from survsig_remastered import numerical_cache
from survsig_remastered import ssgsea_scoring as scoring
from survsig_remastered.analysis_clustering import ClusterResults
from survsig_remastered.cohort import CohortData


@pytest.fixture
def cohort():
    expression = pd.DataFrame(
        [[2, 1, 3, 1], [2, 4, 5, 5], [5, 7, 6, 2], [7, 5, 1, 2], [3, 5, 2, 3], [5, 3, 4, 4]],
        columns=["s4", "s1", "s3", "s2"], index=list("ABCDEF"), dtype=float,
    )
    return CohortData(
        "TCGA", expression, pd.DataFrame(index=expression.columns),
        pd.DataFrame({"Time": [5, 7], "Status": [1, 0]}, index=["s2", "s4"]),
        "OS", (), cache_token="revision",
    )


SAMPLES = ["s3", "s4", "s2"]
SETS = {"01": ("B", "A"), "G2": ("D",), "All Genes": ("B", "A", "D")}


def test_cluster_labels_and_complete_signature_are_preserved(cohort):
    results = ClusterResults(
        processed=cohort.expression.loc[["D", "B", "A"], SAMPLES].T,
        genes=pd.DataFrame({"Cluster": ["01", "01", "G2"]}, index=["B", "A", "D"]),
        gene_clusters_active=True,
    )
    assert scoring.gene_sets(results) == SETS
    unclustered = replace(results, genes=results.genes.assign(Cluster="All Genes"), gene_clusters_active=False)
    assert scoring.gene_sets(unclustered) == {"All Genes": SETS["All Genes"]}
    assert scoring.gene_sets(ClusterResults()) == {}
    with pytest.raises(ValueError, match="All Genes"):
        scoring.gene_sets(replace(results, genes=results.genes.assign(Cluster=["01", "01", "All Genes"])))


@pytest.mark.parametrize(
    "parameters, expected",
    [
        ((), [
            [0.1356277604729919, -0.5, -0.1233452433232694],
            [-0.5, 0.5, -0.11206361394540659],
            [0.08271201487426222, -0.1, 0.0013423483958833562],
        ]),
        (("rank", "symrank", 0.5), [
            [0.14616944229876383, -0.5, -0.08373333173818187],
            [-0.5, 0.5, -0.041666666666666664],
            [0.17508504286947035, -0.1, 0.06608573917238487],
        ]),
        (("log", "zscore", 0.2), [
            [0.15431866464761645, -0.5, -0.18203288056574438],
            [-0.5, 0.5, -0.15829518118483335],
            [-0.0014334038374888003, -0.1, -0.05297320690450835],
        ]),
    ],
)
def test_matches_legacy_over_full_background_and_includes_samples_without_endpoint(cohort, parameters, expected):
    # Legacy start_ssgsea, GSEApy 1.1.3, full six-gene background including ties.
    original = cohort.expression.copy()
    result = scoring.score_sets(cohort, SAMPLES, SETS, 91, *parameters)
    assert result.index.tolist() == SAMPLES
    assert result.columns.tolist() == list(SETS)
    assert result.attrs["matched_genes"] == {"01": 2, "G2": 1, "All Genes": 3}
    np.testing.assert_allclose(result.to_numpy(), expected, rtol=0, atol=1e-12)
    pd.testing.assert_frame_equal(cohort.expression, original)


def test_score_key_tracks_effective_inputs_and_ignores_endpoint(cohort, monkeypatch):
    key = scoring.score_key(cohort, SAMPLES, SETS)
    assert key is not None
    assert key == scoring.score_key(replace(cohort, endpoint="DFI"), SAMPLES, SETS, 42, "None", "None", 0.25)
    assert key != scoring.score_key(replace(cohort, cache_token="changed"), SAMPLES, SETS)
    assert key != scoring.score_key(replace(cohort, expression=cohort.expression.iloc[::-1]), SAMPLES, SETS)
    assert key != scoring.score_key(replace(cohort, expression=cohort.expression.iloc[:-1]), SAMPLES, SETS)
    assert key != scoring.score_key(cohort.for_samples(pd.Index(SAMPLES)), SAMPLES, SETS)
    assert key != scoring.score_key(cohort, SAMPLES[::-1], SETS)
    assert key == scoring.score_key(cohort, SAMPLES, {**SETS, "01": ("A", "B", "A", "absent")})
    assert key != scoring.score_key(cohort, SAMPLES, {"All Genes": SETS["All Genes"]})
    assert key != scoring.score_key(cohort, SAMPLES, {**SETS, "01": ("A",)})
    for changed in (dict(seed=83), dict(sample_norm="log_rank"), dict(correl_norm="symrank"), dict(weight=0)):
        assert key != scoring.score_key(cohort, SAMPLES, SETS, **changed)
    monkeypatch.setattr(scoring, "_GSEAPY_VERSION", "other")
    assert key != scoring.score_key(cohort, SAMPLES, SETS)


def test_session_hits_skip_expression_slicing_and_expire(cohort, monkeypatch):
    now = 0
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: now)
    session = {}
    monkeypatch.setattr(scoring, "get_script_run_ctx", lambda **kwargs: object())
    monkeypatch.setattr(scoring, "st", SimpleNamespace(session_state=session))
    runs = []
    original = scoring._run

    def counted(*args, **kwargs):
        runs.append(True)
        return original(*args, **kwargs)

    monkeypatch.setattr(scoring, "_run", counted)
    first = scoring.score_sets(cohort, SAMPLES, SETS)
    original_values = first.copy()
    first.iloc[:, 0] = 100
    first.attrs["matched_genes"].clear()
    reordered = {name: genes[::-1] for name, genes in reversed(SETS.items())}
    second = scoring.score_sets(replace(cohort, endpoint="PFI"), SAMPLES, reordered)
    assert len(runs) == 1
    assert list(second.columns) == list(reordered)
    assert second.attrs["matched_genes"]["01"] == 2
    pd.testing.assert_frame_equal(original_values, second.loc[:, list(SETS)])

    now += numerical_cache.ML_CACHE_TTL_SECONDS
    scoring.score_sets(cohort, SAMPLES, SETS)
    assert len(runs) == 2
    session.clear()
    scoring.score_sets(cohort, SAMPLES, SETS)
    assert len(runs) == 3
    direct = replace(cohort, cache_token=None)
    assert scoring.score_key(direct, SAMPLES, SETS) is None
    scoring.score_sets(direct, SAMPLES, SETS)
    scoring.score_sets(direct, SAMPLES, SETS)
    assert len(runs) == 5


def test_hidden_tab_reads_pre_update_scores_without_recomputing_or_renewing_them(cohort, monkeypatch):
    now = 0
    monkeypatch.setattr(numerical_cache, "monotonic", lambda: now)
    session = {}
    monkeypatch.setattr(scoring, "get_script_run_ctx", lambda **kwargs: object())
    monkeypatch.setattr(scoring, "st", SimpleNamespace(session_state=session))
    expected = scoring.score_sets(cohort, SAMPLES, SETS)
    key = scoring.score_key(cohort, SAMPLES, SETS)
    cache = session[scoring._CACHE_SLOT]
    session[scoring._CACHE_SLOT] = SimpleNamespace(fit=cache.fit)
    monkeypatch.setattr(scoring, "_run", lambda *args: pytest.fail("Unexpected scoring on a hidden tab"))
    pd.testing.assert_frame_equal(scoring.cached_scores(key, list(SETS)), expected)
    now += numerical_cache.ML_CACHE_TTL_SECONDS
    assert scoring.cached_scores(key, list(SETS)) is None
    assert not cache.cache


def test_cache_limits_are_enforced_on_the_score_table(cohort, monkeypatch):
    session = {}
    monkeypatch.setattr(scoring, "get_script_run_ctx", lambda **kwargs: object())
    monkeypatch.setattr(scoring, "st", SimpleNamespace(session_state=session))
    for seed in range(1, 10):
        scoring.score_sets(cohort, SAMPLES, SETS, seed)
    cache = session[scoring._CACHE_SLOT]
    assert len(cache.cache) == 8
    assert scoring.score_key(cohort, SAMPLES, SETS, 1) not in cache.cache
    assert scoring.score_key(cohort, SAMPLES, SETS, 9) in cache.cache
    assert cache.size <= cache.max_bytes == 32 * 1024**2

    tiny = numerical_cache.NumericalCache(max_bytes=8)
    session[scoring._CACHE_SLOT] = tiny
    scores = scoring.score_sets(cohort, SAMPLES, SETS)
    assert scores.shape == (3, 3)
    assert not tiny.cache


def test_limits_and_unusable_scores_are_reported(cohort):
    for invalid in ([], ["missing"], ["s3", "s3"]):
        with pytest.raises(ValueError, match="sample"):
            scoring.score_sets(cohort, invalid, SETS)
    for genes in (["absent"], list(cohort.expression.index)):
        with pytest.raises(ValueError, match="All Genes"):
            scoring.score_sets(cohort, SAMPLES, {"All Genes": genes})
    constant = replace(cohort, expression=cohort.expression * 0.0, cache_token=None)
    with pytest.raises(ValueError, match="finite"):
        scoring.score_sets(constant, SAMPLES, {"All Genes": SETS["All Genes"]})


@pytest.mark.skipif(scoring._GSEAPY_VERSION != "1.3.2", reason="Block scorer validated on GSEApy 1.3.2")
@pytest.mark.parametrize("sample_norm", [None, "rank", "log", "log_rank"])
@pytest.mark.parametrize("correl_norm", [None, "rank", "symrank", "zscore"])
def test_blocked_scores_match_single_run_with_ties_missing_values_and_reordered_samples(
        cohort, monkeypatch, sample_norm, correl_norm):
    import gseapy.gse

    frame = pd.DataFrame(
        np.random.default_rng(42).integers(0, 40, size=(72, 12)).astype(float),
        index=[f"GENE{i}" for i in range(72)], columns=[f"s{i}" for i in range(12)],
    )
    frame.iloc[4, 3] = np.nan
    frame.iloc[:, 7] = 0.  # Some settings return nonfinite ES for this sample.
    frame.iloc[:12, 1] = 150.  # Include a large ES in the one-sample final block.
    original = frame.copy()
    data = replace(cohort, expression=frame, annotations=pd.DataFrame(index=frame.columns), cache_token=None)
    sets = {f"G{i}": tuple(frame.index[12*i:12*i+12]) for i in range(5)}
    sets["All Genes"] = tuple(frame.index[:60])
    samples = ["s3", "s4", "s5", "s8", "s7", "s9", "s2", "s11", "s0", "s1"]
    args = data, samples, sets, 91, sample_norm, correl_norm, .25
    expected = scoring.score_sets(*args)
    block_shapes = []
    rust = gseapy.gse.ssgsea_rs

    def observe(genes, matrix, *args):
        block_shapes.append(matrix.shape)
        return rust(genes, matrix, *args)

    monkeypatch.setattr(gseapy.gse, "ssgsea_rs", observe)
    monkeypatch.setattr(scoring, "_SCORE_BLOCK", 3)
    result = scoring.score_sets(*args)
    assert block_shapes == [(72, 3)] * 3 + [(72, 1)]
    pd.testing.assert_frame_equal(result, expected, check_exact=True)
    assert result.attrs == expected.attrs
    pd.testing.assert_frame_equal(data.expression, original)


def test_blocked_scores_preserve_zero_span_and_cache_guards(cohort, monkeypatch):
    monkeypatch.setattr(scoring, "_SCORE_BLOCK", 2)
    constant = replace(cohort, expression=cohort.expression * 0.0, cache_token=None)
    with pytest.raises(ValueError, match="finite"):
        scoring.score_sets(constant, SAMPLES, SETS)
    monkeypatch.setattr(scoring, "_GSEAPY_VERSION", "unverified")
    monkeypatch.setattr(scoring, "_blocked_scores", lambda *args: pytest.fail("unverified GSEApy scorer"))
    assert scoring.score_sets(cohort, SAMPLES, SETS).shape == (3, 3)
