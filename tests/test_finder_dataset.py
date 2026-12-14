from textwrap import dedent

import numpy as np
import pandas as pd
import pytest
from sklearn.decomposition import NMF, PCA, FactorAnalysis, FastICA, TruncatedSVD
from sklearn.preprocessing import StandardScaler
from streamlit.testing.v1 import AppTest

from survsig_remastered.finder_dataset import (
    _dataset_loadings,
    _rank_loadings,
    _rankable_axis,
    select_ranked_genes,
)


@pytest.mark.parametrize(
    ("method", "estimator"),
    [
        ("PCA", PCA),
        ("ICA", FastICA),
        ("FA", FactorAnalysis),
        ("SVD", TruncatedSVD),
        ("NMF", NMF),
    ],
)
def test_finder_loadings_match_original_estimators_without_mutating_input(
    method, estimator
):
    rng = np.random.default_rng(42)
    frame = pd.DataFrame(rng.normal(size=(8, 24)))
    signature = frame.copy()
    actual = _dataset_loadings(frame, method, 2, 42)

    data = StandardScaler().fit_transform(signature.T)
    if method == "NMF":
        data -= data.min()
    original = estimator(n_components=2, random_state=42)
    original.fit_transform(data)
    expected = original.components_.T

    np.testing.assert_allclose(actual, expected)
    pd.testing.assert_frame_equal(frame, signature)
    ranking = _rank_loadings(actual, "Average Absolute")
    np.testing.assert_allclose(ranking.values, np.sort(np.abs(expected).mean(axis=1))[::-1])


def test_complete_cases_skip_unusable_genes_and_keep_source_sample_order():
    frame = pd.DataFrame(
        [[3, 5, 1, 7], [5, 5, np.inf, 5], [np.nan, np.nan, np.nan, np.nan]],
        index=["VARIABLE", "CONSTANT", "MISSING"],
        columns=["s1", "s3", "s2", "s0"],
    )
    genes, samples = _rankable_axis(frame)
    assert genes.tolist() == ["VARIABLE", "CONSTANT"]
    assert samples.tolist() == ["s1", "s3", "s0"]
    scores = _dataset_loadings(frame, "Standard Deviation", 1, 42)
    ranks = _rank_loadings(scores, "Max Absolute")
    assert ranks.index.tolist() == ["VARIABLE", "CONSTANT"]
    np.testing.assert_allclose(ranks.tolist(), [np.std([3, 5, 7]), 0])


def test_projected_gene_list_preserves_target_order_and_uses_target_variance():
    target = pd.DataFrame(
        [[3, 3, 3], [0, 0, 9], [0, 2, 4], [np.nan, np.nan, 3]],
        index=["CONSTANT", "VARIABLE", "MEDIUM", "MISSING"],
    )
    ranked = pd.Index(["UNKNOWN", "VARIABLE", "MEDIUM", "CONSTANT", "MISSING"])

    assert select_ranked_genes(ranked, target).tolist() == [
        "CONSTANT", "VARIABLE", "MEDIUM", "MISSING",
    ]
    assert select_ranked_genes(ranked, target, 50).tolist() == ["VARIABLE"]
    assert select_ranked_genes(pd.Index(["UNKNOWN"]), target, 50).empty
    assert select_ranked_genes(pd.Index(["MISSING"]), target, 50).empty


def test_finder_settings_work_when_fewer_than_ten_candidates_are_available():
    source = dedent(
        """
        import pandas as pd
        import streamlit as st
        from survsig_remastered.cohort import CohortData
        from survsig_remastered.finder_dataset import render_dataset_finder

        matrix = pd.DataFrame([[0, 3, 6], [1, 2, 3], [3, 3, 3]],
                              index=["A", "B", "C"], columns=["s1", "s2", "s3"])
        target = matrix.drop(index="A")
        pending = st.toggle("Waiting for a candidate upload", key="waiting")
        if st.toggle("One reference gene", key="one_gene"):
            matrix = matrix.loc[["A"]]
        cohort = CohortData(
            "George-SCLC", matrix, pd.DataFrame(index=matrix.columns),
            pd.DataFrame(columns=["Time", "Status"]), "OS", (),
        )
        result = None if pending else render_dataset_finder(
            cohort, target, st.expander("Advanced Settings")
        )
        st.session_state["finder_test_result"] = result
        """
    )
    app = AppTest.from_string(source).run()
    assert not app.exception
    assert not app.error
    assert app.selectbox(key="feat_selector_meth2").value == "SVD"
    app.selectbox(key="feat_selector_meth2").select("Standard Deviation")
    app.button(key="apply_dataset_finder").click().run()
    assert app.number_input(key="num_com_ni_std").max == 3
    app.number_input(key="num_com_ni_std").set_value(2)
    app.button(key="apply_dataset_finder").click().run()
    assert app.session_state.finder_test_result[0].tolist() == ["A", "B"]
    app.toggle(key="waiting").set_value(True).run()
    assert not app.selectbox
    assert app.session_state.finder_test_result is None
    app.toggle(key="waiting").set_value(False).run()
    assert app.selectbox(key="feat_selector_meth2").value == "Standard Deviation"

    app.selectbox(key="feat_selector_meth2").select("PCA")
    app.button(key="apply_dataset_finder").click().run()
    assert not app.exception
    assert app.slider(key="pca_compo_slider2").max == 3
    app.number_input(key="num_com_ni2").set_value(3)
    app.button(key="apply_dataset_finder").click().run()
    assert any("lacks 1 of 3" in note.value for note in app.caption)

    app.toggle(key="one_gene").set_value(True).run()
    assert not app.exception
    assert app.selectbox(key="dataset_finder_single_gene_method").value == "Standard Deviation"
    assert app.number_input(key="num_com_ni_std").value == 1
    assert not app.slider
    assert app.session_state.finder_test_result[0].tolist() == ["A"]
    app.toggle(key="one_gene").set_value(False).run()
    assert app.selectbox(key="feat_selector_meth2").value == "PCA"
