import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.finder_clinical import (
    _balanced_axes,
    clinical_gene_selection,
    clinical_groups,
)


def test_clinical_groups_ignore_missing_labels_and_one_sample_levels():
    values = pd.Series(["B", "A", "B", "B", "A", "A", "C", pd.NA, "NA", "NA", "NA"])

    assert clinical_groups(values).to_dict() == {"B": 3, "A": 3}


def test_balancing_caches_the_selected_sample_and_gene_axes():
    expression = pd.DataFrame({"signal": [0, 3, 5, 0, 1], "constant": 0}, index=list("abcde"))
    labels = pd.Series(list("AAABB"), index=expression.index)

    samples, genes = _balanced_axes(expression, labels, 1, None, "Centroid", "Euclidean", 42, 1)

    assert samples.tolist() == ["b", "c", "d", "e"]
    assert genes.tolist() == ["signal"]


@pytest.mark.parametrize("method", ["Artificial Neural Network", "Nearest Centroid", "Naive Bayes"])
def test_small_clinical_groups_support_a_stratified_holdout(method):
    labels = pd.Series(["A"] * 3 + ["B"] * 3 + ["C"] * 3)
    x = pd.DataFrame(np.random.default_rng(42).normal(size=(9, 6)), columns=list("ABCDEF"))

    selected = clinical_gene_selection(x, labels, method, 5, 42)

    assert len(selected) == 5
    assert selected.isin(x.columns).all()


def test_pancancer_and_one_significant_gene_are_selectable():
    app = AppTest.from_string(
        """
import pandas as pd
import streamlit as st

from survsig_remastered.cohort import CohortData
from survsig_remastered.finder_clinical import render_clinical_finder

samples = pd.Index([f'p{i}' for i in range(20)])
labels = ['LUAD'] * 10 + ['LUSC'] * 10
expression = pd.DataFrame([list(range(20)), [1]*20], columns=samples, index=['DRIVER', 'CONSTANT'])
data = CohortData('TCGA', expression, pd.DataFrame({'Cancer Type': labels}, index=samples),
                  pd.DataFrame(columns=['Time', 'Status']), 'OS', ('Cancer Type',))
if st.toggle('One selected tumour type'):
    data = data.for_samples(samples[:10])
settings = st.container()
result = render_clinical_finder(data, expression, settings)
if result:
    st.text(','.join(result[0]))
"""
    ).run()

    app.selectbox(key="meth_sele").select("Kruskal Wallis").run()

    assert not app.exception
    assert not app.error
    assert app.selectbox(key="clin_detail").value == "Cancer Type"
    assert app.multiselect(key="clinical_groups:TCGA:Cancer Type").value == ["LUAD", "LUSC"]
    assert app.text[0].value == "DRIVER"
    assert app.number_input(key="top_var").proto.form_id == "clinical_finder_settings"
    assert app.selectbox(key="clin_detail").proto.form_id == ""

    app.toggle[0].set_value(True).run()

    assert not app.exception
    assert not app.text
    assert "at least two clinical groups" in app.info[0].value

    app.toggle[0].set_value(False).run()

    assert not app.exception
    assert app.selectbox(key="meth_sele").value == "Kruskal Wallis"
    assert app.text[0].value == "DRIVER"


def test_kruskal_variance_filter_uses_complete_reference_before_compare_groups():
    app = AppTest.from_string(
        """
import pandas as pd
import streamlit as st

from survsig_remastered.cohort import CohortData
from survsig_remastered.finder_clinical import render_clinical_finder

samples = pd.Index([f'p{i}' for i in range(30)])
groups = ['A'] * 10 + ['B'] * 10 + ['C'] * 10
genes = {f'G{i}': list(range(10)) * 3 for i in range(100)}
genes['DRIVER'] = [0] * 10 + [0.1] * 10 + [100] * 10
expression = pd.DataFrame(genes, index=samples).T
data = CohortData('George-SCLC', expression, pd.DataFrame({'NE': groups}, index=samples),
                  pd.DataFrame(columns=['Time', 'Status']), 'OS', ('NE',))
result = render_clinical_finder(data, expression, st.container())
if result:
    st.text(','.join(result[0]))
"""
    )
    app.session_state["meth_sele"] = "Kruskal Wallis"
    app.run()
    app.number_input(key="top_var").set_value(100)
    next(button for button in app.button if button.label == "Apply Finder Settings").click().run()

    assert not app.exception
    assert app.multiselect(key="clinical_groups:George-SCLC:NE").value == ["A", "B"]
    assert app.text[0].value == "DRIVER"
