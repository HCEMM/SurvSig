def test_tsne_preserves_iteration_widget_with_current_sklearn():
    from survsig_remastered.legacy_embeddings import tsne_estimator

    estimator = tsne_estimator(n_iter=700, n_components=2, perplexity=5, random_state=42)
    parameters = estimator.get_params()
    assert parameters.get("max_iter", parameters.get("n_iter")) == 700
    assert estimator.perplexity == 5
    assert estimator.random_state == 42


def test_nonmetric_mds_preserves_legacy_random_starts():
    from survsig_remastered.legacy_embeddings import mds_estimator

    estimator = mds_estimator(metric=False, n_components=2, max_iter=25, random_state=42)
    assert estimator.n_init == 4
    if hasattr(estimator, "metric_mds"):
        assert estimator.metric_mds is False
        assert estimator.metric == "euclidean"
        assert estimator.init == "random"
    else:
        assert estimator.metric is False
    assert estimator.max_iter == 25
    assert estimator.random_state == 42


def test_nmf_consensus_labels_follow_the_reordered_matrix():
    import numpy as np
    import pandas as pd

    from survsig_remastered.legacy_embeddings import (
        _LabeledNmfConsensus,
        _nmf_consensus_callback,
    )

    samples = ["s1", "s2", "s3"]
    original = np.array([[1.0, 0.1, 0.8], [0.1, 1.0, 0.2], [0.8, 0.2, 1.0]])
    model = _LabeledNmfConsensus({"sim1": pd.DataFrame([[1, 2, 3]], columns=samples)}, 2, 0.01)
    model.h = {"sim1": pd.DataFrame(columns=samples)}
    model.consensus_matrix_w = np.eye(2)
    model.consensus_matrix_h = {"sim1": original.copy()}
    legacy = model.reorder_consensus_matrix(original)
    model.calc_consensus_matrices()

    def plot(_, palette, labels, filename, panels, gene_clusters):
        return labels

    display = _nmf_consensus_callback(plot)
    ordered = display(model, (), samples, "consensus.png", (), False)
    assert ordered.tolist() != samples
    values = pd.DataFrame(original, index=samples, columns=samples)
    np.testing.assert_array_equal(model.consensus_matrix_h["sim1"], legacy)
    np.testing.assert_array_equal(model.consensus_matrix_h["sim1"], values.loc[ordered, ordered])


def test_nmf_cache_keeps_only_the_displayed_result_and_keys_it_by_input_and_session(monkeypatch):
    from types import SimpleNamespace

    import numpy as np
    import pandas as pd

    from survsig_remastered import numerical_cache
    from survsig_remastered.legacy_embeddings import _nmf_callback

    cache = numerical_cache.NumericalCache()
    monkeypatch.setattr(numerical_cache, "_session_cache", lambda: cache)
    calls = []
    session = "a"
    matrix = pd.DataFrame([[1.0, 2.0]])

    def fit(data, *arguments):
        calls.append(data["sim1"])
        return SimpleNamespace(
            consensus_matrix_h={"sim1": np.eye(2)},
            consensus_column_ids={"sim1": matrix.columns},
            unused_training_state=lambda: None,
        ), {"sim1": pd.DataFrame([[len(calls), 0]])}

    def session_id():
        return session

    callback = _nmf_callback(fit, session_id)

    def run(values):
        consensus, labels = callback({"sim1": values}, 2, 5, 1, 0.01)
        assert not hasattr(consensus, "unused_training_state")
        return labels["sim1"].iat[0, 0]

    assert run(matrix) == run(matrix.copy()) == 1
    assert run(matrix + 1) == 2
    session = "b"
    assert run(matrix) == 3
