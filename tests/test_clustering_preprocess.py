import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered.clustering_preprocess import clustering_inputs


def test_heatmap_zscore_does_not_change_raw_clustering_or_nmf_inputs():
    raw = pd.DataFrame([[2.0, 4.0, 6.0], [4.0, 8.0, 5.0]], index=["A", "B"])

    heatmap, clustering, nmf = clustering_inputs(raw, False, True)

    pd.testing.assert_frame_equal(clustering, raw)
    pd.testing.assert_frame_equal(nmf, raw)
    assert abs(heatmap.loc["A"].mean()) < 1e-12


def test_clustering_zscore_applies_to_nmf_even_if_heatmap_is_raw():
    raw = pd.DataFrame([[2.0, 4.0, 6.0], [4.0, 8.0, 5.0], [2.0, 2.0, 2.0]], index=["A", "B", "constant"])

    heatmap, clustering, nmf = clustering_inputs(raw, True, False)

    pd.testing.assert_frame_equal(heatmap, raw.loc[["A", "B"]])
    assert abs(clustering.loc["A"].mean()) < 1e-12
    pd.testing.assert_frame_equal(nmf, clustering - clustering.min().min())


def test_heatmap_zscore_reuses_active_standardized_clustering_and_estimator_results():
    app = AppTest.from_string("""
import numpy as np
import pandas as pd
import streamlit as st

from survsig_remastered.clustering_preprocess import prepare_clustering
from survsig_remastered.numerical_cache import cache_estimator

source = pd.DataFrame([[2., 4., 6., 8.], [4., 8., 5., 6.], [2., 2., 2., 2.], [1., np.nan, 3., 5.]],
                      index=["A", "B", "constant", "missing"])
prepared, seed = prepare_clustering(source, "session")

def embed(matrix):
    return matrix.to_numpy(copy=True)

def cluster(embedding):
    return np.argmax(embedding, axis=1)

st.session_state["embedding"] = cache_estimator(embed, "Embedding")(prepared.clustering.T)
st.session_state["labels"] = cache_estimator(cluster, "Clustering")(st.session_state["embedding"])
""").run()
    assert not app.exception
    before = app.session_state["_prepared_clustering"]
    embedding = app.session_state["embedding"]
    labels = app.session_state["labels"]
    assert before.clustering.index.tolist() == ["A", "B"]
    assert before.exclusions == {"constant": "Zero variance", "missing": "Incomplete expression"}
    assert before.heatmap is before.clustering

    heatmap_zscore = app.toggle(key="z_score_toggle_heatmap_heatmap")
    heatmap_zscore.set_value(False).run()
    assert not app.exception
    updated = app.session_state["_prepared_clustering"]
    assert updated.revision != before.revision
    assert updated.created == before.created
    assert updated.clustering is before.clustering
    assert updated.nmf is before.nmf
    assert updated.exclusions == before.exclusions
    pd.testing.assert_frame_equal(
        updated.heatmap, pd.DataFrame([[2., 4., 6., 8.], [4., 8., 5., 6.]], index=["A", "B"]),
    )
    np.testing.assert_array_equal(app.session_state["embedding"], embedding)
    np.testing.assert_array_equal(app.session_state["labels"], labels)
    assert app.session_state["embedding"] is embedding
    assert app.session_state["labels"] is labels

    app.toggle(key="z_score_toggle_heatmap_heatmap").set_value(True).run()
    assert not app.exception
    final = app.session_state["_prepared_clustering"]
    assert final.heatmap is final.clustering is before.clustering
    assert final.nmf is before.nmf

    app.toggle(key="z_score_toggle_heatmap_heatmap").set_value(False)
    app.toggle(key="z_score_toggle_clustering").set_value(False).run()
    assert not app.exception
    raw = app.session_state["_prepared_clustering"]
    assert raw.clustering.index.tolist() == ["A", "B", "constant"]
    assert raw.exclusions == {"missing": "Incomplete expression"}
    assert app.session_state["embedding"] is not embedding
    assert app.session_state["labels"] is not labels

    app.toggle(key="z_score_toggle_heatmap_heatmap").set_value(True).run()
    assert not app.exception
    assert app.session_state["_prepared_clustering"].exclusions == before.exclusions


def test_exclusion_report_survives_no_eligible_genes_and_cache_hits():
    app = AppTest.from_string("""
import numpy as np
import pandas as pd
from survsig_remastered.clustering_preprocess import prepare_clustering

source = pd.DataFrame([[0., 0.], [np.inf, 2.], [3., np.nan]], index=["constant", "inf", "missing"])
prepare_clustering(source, "session")
""").run()
    assert not app.exception
    prepared = app.session_state["_prepared_clustering"]
    assert prepared.clustering.shape == (0, 2)
    assert prepared.exclusions == {
        "constant": "Zero variance", "inf": "Incomplete expression", "missing": "Incomplete expression",
    }
    app.run()
    assert not app.exception
    assert app.session_state["_prepared_clustering"] is prepared


def test_complete_input_preserves_exact_standardization_when_switching_sources():
    from survsig_remastered.gene_subset import subset_expression

    values = np.random.default_rng(42).standard_normal((50, 81)).astype(np.float32)
    expression = pd.DataFrame(values)
    old = subset_expression(expression, expression.index, complete=True)
    new = subset_expression(expression, expression.index, complete=False)
    expected = clustering_inputs(old, True, True)
    for frame, baseline in zip(clustering_inputs(new, True, True), expected, strict=True):
        pd.testing.assert_frame_equal(frame, baseline, check_exact=True)


def test_shifted_input_is_lazy_and_full_export_does_not_retain_a_copy(monkeypatch):
    from io import BytesIO
    from zipfile import ZipFile

    from survsig_remastered import clustering_preprocess as inputs
    from survsig_remastered.results_export import DeferredCsvResult, build_result_zip

    calls = []
    shift = inputs.nonnegative_matrix

    def tracked(frame):
        calls.append(frame)
        return shift(frame)

    monkeypatch.setattr(inputs, "nonnegative_matrix", tracked)
    app = AppTest.from_string("""
import pandas as pd
from survsig_remastered.clustering_preprocess import prepare_clustering
prepare_clustering(pd.DataFrame([[-2., 1., 3.], [3., 1., 2.]]), "session")
""")
    app.session_state["z_score_toggle_clustering"] = False
    app.run()
    assert not app.exception
    before = app.session_state["_prepared_clustering"]
    app.toggle(key="z_score_toggle_heatmap_heatmap").set_value(False).run()
    assert app.session_state["_prepared_clustering"].clustering is before.clustering
    app.toggle(key="z_score_toggle_heatmap_heatmap").set_value(True).run()
    assert app.session_state["_prepared_clustering"].clustering is before.clustering
    assert not calls
    kwargs = dict(paths={"nmf_expression": "matrix.csv"},
                  tables={"matrix.csv": DeferredCsvResult(before.nmf_export)})
    build_result_zip(None, standard=True, **kwargs)
    assert not calls
    with ZipFile(BytesIO(build_result_zip(None, standard=False, **kwargs))) as archive:
        assert archive.read("matrix.csv") == (before.clustering + 2).to_csv().encode()
    assert len(calls) == 1
    assert before.nmf is before.nmf_export()
    assert not before.nmf.to_numpy().flags.writeable
    assert len(calls) == 2
