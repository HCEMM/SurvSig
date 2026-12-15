"""Annotation groups in clinical, single gene and ssGSEA follow-up views."""

from dataclasses import replace
from uuid import uuid4

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered.analysis_tabs import legacy_views
from survsig_remastered.cohort import CohortData
from survsig_remastered.sample_grouping import annotation_groups
from survsig_remastered.statistics_cox import _identity
from survsig_remastered.statistics_cox_model import prepare_statistics_cox
from survsig_remastered.statistics_session import AssociationSession, sample_labels


@pytest.fixture
def study():
    ids = pd.Index([f"sample-{n}" for n in range(60)], name="Samples")
    annotations = pd.DataFrame({
        "Cancer Type": ["Tumor group-A", "Tumor group B"] * 29 + [None, "NA"],
        "Gender": ["M", "F", "F", "M"] * 15,
        "ST-mRNA": ["Type 1", "Type 2", "Type 2"] * 20,
    }, index=ids)
    rng = np.random.default_rng(832)
    expression = pd.DataFrame(rng.normal(size=(3, len(ids))), columns=ids, index=["G0", "G1", "G2"])
    survival = pd.DataFrame({"Time": rng.exponential(10, len(ids)), "Status": rng.binomial(1, .7, len(ids))},
                            index=ids)
    return CohortData("TCGA", expression, annotations, survival, "OS", tuple(annotations), "revision")


def _samples(data, field):
    if not field:
        return pd.DataFrame({"Cluster": ["S1", "S2"] * 30}, index=data.annotations.index)
    samples = annotation_groups(legacy_views(data).heatmap_annotations, field).iloc[::-1].to_frame()
    samples.attrs["sample_annotation"] = field
    return samples


def test_clinical_sources_and_cache_follow_grouping_identity(study):
    labels = sample_labels(_samples(study, "ST-mRNA"), study)
    session = AssociationSession()
    base, _, raw = session.inputs(study, labels)
    assert "ST-mRNA" not in raw
    assert "ST_mRNA" not in prepare_statistics_cox(study, labels).options
    same = labels.copy()
    same.attrs.clear()
    assert session.inputs(study, same)[0] != base
    assert _identity(study, same) != _identity(study, labels)
    assert "ST_mRNA" in prepare_statistics_cox(study, same).options

    source = "Immunotherapy prior to biopsy"
    lung = replace(study, cohort="Anish-SCLC", subtype_fields=("Sex",),
                   annotations=study.annotations.rename(columns={"Gender": "Sex", "ST-mRNA": source}))
    labels = sample_labels(_samples(lung, "Immunotherapy Prior to Biopsy"), lung)
    assert source not in session.inputs(lung, labels)[2]
    assert "Immunotherapy" not in prepare_statistics_cox(lung, labels).options


def _followups():
    from types import SimpleNamespace
    import streamlit as st
    from streamlit.runtime.scriptrunner import get_script_run_ctx
    from survsig_remastered.analysis_tabs import legacy_views
    from survsig_remastered.gene_compare import render_gene_compare
    from survsig_remastered.ssgsea_compare import render_compare
    from survsig_remastered.ssgsea_plots import render_distribution
    from survsig_remastered.statistics import render_statistics

    state = st.session_state
    get_script_run_ctx().session_id = state.test_session_id
    data, samples, exports = state.study, state.samples, {}
    views = legacy_views(data)
    if state.scope == "statistics":
        render_statistics(data, SimpleNamespace(samples=samples), exports, active=state.visible)
    elif state.scope == "gene":
        render_gene_compare(data, views, samples, "G0", "rev", exports, active=state.visible)
    else:
        scores = data.expression.loc["G2"].rename("Set").to_frame()
        scores.attrs["matched_genes"] = {"Set": 1}
        render_compare(data, views, samples, {"Set": ("G2",)}, scores, "rev", exports,
                       active=state.visible, controls=st.container())
        if state.visible:
            render_distribution(scores, samples, views.heatmap_annotations)
    state.exported = exports


def _panel(study, scope):
    app = AppTest.from_function(_followups, default_timeout=15)
    state = app.session_state
    state.test_session_id = str(uuid4())
    state.study, state.scope, state.visible = study, scope, True
    state.samples = _samples(study, "Cancer Type")
    return app.run()


def test_statistics_excludes_missing_and_self_and_expires_both_exports(study):
    app = _panel(study, "statistics")
    state = app.session_state
    assert not app.exception and not app.error
    fields = next(item.options for item in app.selectbox if item.label == "Compare groups by")
    assert set(fields) == {"Gender", "ST-mRNA"}
    counts = state.exported["statistics_counts.csv"].table
    assert counts.index.name == "Cancer Type" and counts.values.sum() == 58
    assert set(counts.index) == {"Tumor group-A", "Tumor group B"}
    app.segmented_control(key="statistics_view").set_value("Cox regression").run()
    next(b for b in app.button if b.label == "Fit Cox model").click().run()
    assert not app.exception and not app.error
    samples = state.exported["statistics_cox_samples.csv"].table
    assert len(samples) == 58 and samples["Grouping annotation"].eq("Cancer Type").all()
    state.visible = False
    state.samples = _samples(study, None)
    app.run()
    assert not state.exported


@pytest.mark.parametrize("scope", ["gene", "ssgsea"])
def test_compare_follows_annotation_respects_local_choice_and_restores_defaults(study, scope):
    app = _panel(study, scope)
    state = app.session_state
    assert not app.exception and not app.error
    prefix = f"{scope}_compare"
    key = f"{prefix}_field"
    field = app.selectbox(key=key)
    assert field.value == "Cancer Type" and "Sample cluster" not in field.options
    samples = state.exported[f"{prefix}_samples.csv"].table
    assert samples.Group.eq("Missing").sum() == 2 and samples.Included.sum() == 60
    tests = state.exported[f"{prefix}_groups_x.csv"].table
    assert len(tests) == 1 and tests.N_1.iat[0] + tests.N_2.iat[0] == 58
    if scope == "ssgsea":
        assert app.selectbox(key="ssgsea_surv_color_by").value == "Cancer Type"
    state.visible = False
    app.run()
    assert f"{prefix}_groups_x.csv" in state.exported
    state.visible = True
    app.run()
    field = app.selectbox(key=key)
    field.select("ST-mRNA").run()
    assert app.selectbox(key=key).value == "ST-mRNA"
    state.samples = _samples(study, "Gender")
    app.run()
    assert app.selectbox(key=key).value == "Gender"
    state.samples = _samples(study, None)
    state.visible = False
    app.run()
    assert f"{prefix}_groups_x.csv" not in state.exported
    assert "Group" not in state.exported[f"{prefix}_samples.csv"].table
    state.visible = True
    app.run()
    assert not app.exception and not app.error
    assert app.selectbox(key=key).value == "ST-mRNA"
    if scope == "ssgsea":
        assert app.selectbox(key="ssgsea_surv_color_by").value == "Gene set"
