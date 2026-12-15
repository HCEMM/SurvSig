"""Portable sample grouping settings use trusted, current cohort annotations."""

from io import BytesIO

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import cluster_session, selection, session_data, session_file, session_ui
from survsig_remastered.analysis_clustering import AxisSettings
from survsig_remastered.clustering_record import settings_table
from survsig_remastered.cohort import CohortData
from survsig_remastered.embedding_parameters import embedding_defaults


def _settings():
    return AxisSettings("PCA", 2, None, None, embedding_defaults("PCA", (9, 4), 2), {}, annotation="Subtype")


@pytest.fixture
def annotated(monkeypatch):
    ids = pd.Index([f"Case{i}" for i in range(10)])
    genes = [f"G{i}" for i in range(4)]
    matrix = pd.DataFrame(np.arange(40.).reshape(4, 10), index=genes, columns=ids)
    matrix["Case3"] = np.nan
    data = CohortData(
        "George-SCLC", matrix,
        pd.DataFrame({"Subtype": ["Group A", "Group B"] * 5,
                      "First Pathologic Diagnosis Biospecimen Acquisition Method Type":
                          ["Biopsy", "Resection", None, "Resection", "Biopsy"] * 2}, index=ids),
        pd.DataFrame({"Time": np.arange(10), "Status": [0, 1] * 5}, index=ids),
        "OS", ("Subtype",), "v1",
    )
    monkeypatch.setattr(selection, "cached_cohort", lambda *args: data)
    monkeypatch.setattr(session_ui, "cohort_revision", lambda *args: data.cache_token)
    samples = ids.drop("Case3")
    labels = data.annotations.loc[samples[::-1]].rename(columns={"Subtype": "Cluster"})
    snapshot = cluster_session._serialize(dict(
        seed=42, z_clustering=True, z_heatmap=True, uploaded=False, cluster_genes=False,
        samples=(samples, _settings(), labels), genes=(genes, None, None),
    ))
    selected = {"source": "manual", "genes": genes, "groups": {},
                "mapping": [[i, "Manual", i + 1, g, ""] for i, g in enumerate(genes)]}
    encoded = session_file.encode(session_data.capture_cohort(data, {}, None, genes), selected, snapshot)
    upload = BytesIO(encoded)
    upload.name = "annotation.json"
    return data, session_file.decode(upload)


@pytest.mark.parametrize("failure", [None, "embedding"])
def test_annotation_provenance_has_no_estimator_parameters(failure):
    settings = settings_table({}, seed=42, z_clustering=True, z_heatmap=True,
                              shape=(9, 4), sample=_settings(), gene=None, uploaded=False, sample_failure=failure)
    table = settings.set_index(["Section", "Parameter"]).Value
    assert table["Sample embedding", "method"] == "PCA"
    assert table["Sample clustering"].to_dict() == {"method": "Annotation", "annotation": "Subtype"}


@pytest.mark.parametrize("edit", [
    {"annotation": None}, {"annotation": " "}, {"annotation": {"session_id": "untrusted"}},
    {"cluster_method": "K-means"}, {"cluster_count": 2}, {"cluster_parameters": {"metric": "cosine"}},
    {"reduction": "NMF Clustering"}, {"injected_widget": "forged"},
])
def test_reject_inconsistent_annotation_settings(annotated, edit):
    _, document = annotated
    payload = document["clustering"]
    payload["samples"]["settings"].update(edit)
    with pytest.raises(ValueError):
        cluster_session.validate(payload)


def test_check_saved_groups_against_current_annotation_before_restore(annotated, tmp_path):
    data, document = annotated
    assert session_data.preview(document, tmp_path).matches
    axis = document["clustering"]["samples"]
    axis["assignments"][0][1] = "forged"
    with pytest.raises(ValueError, match="disagree"):
        session_data.preview(document, tmp_path)
    data.annotations.iloc[0, 0] = "Group C"
    assert not session_data.preview(document, tmp_path).matches
    axis["settings"]["annotation"] = "Unknown"
    with pytest.raises(ValueError):
        session_data.preview(document, tmp_path)


def test_annotation_preview_uses_display_alias_and_missing_group(annotated, tmp_path):
    _, document = annotated
    axis = document["clustering"]["samples"]
    axis["settings"]["annotation"] = "Biospecimen Acquisition Method"
    values = ["Biopsy", "Resection", "(Missing)", "Resection", "Biopsy"] * 2
    axis["assignments"] = [[f"Case{i}", group] for i, group in enumerate(values) if i != 3]
    assert session_data.preview(document, tmp_path).matches


@pytest.mark.parametrize("changed", [False, True])
def test_restore_loads_grouping_controls_but_never_pins_annotation_labels(annotated, tmp_path, changed):
    from survsig_remastered.sample_grouping import ANNOTATION_KEY, ANNOTATION_MODE, GROUP_MODE_KEY

    data, document = annotated
    if changed:
        data.annotations.iloc[0, 0] = "Group C"
    app = AppTest.from_string("""
from pathlib import Path
import streamlit as st
from survsig_remastered import selection, session_ui, cluster_session
from survsig_remastered.analysis_clustering import AxisSettings
from survsig_remastered.sample_grouping import grouping_controls
session_ui.apply_pending(Path("."))
if "_session_cluster_controls" in st.session_state:
    cohort = selection.cached_cohort(Path("."), "George-SCLC", "OS", False, ())
    _, field, groups = grouping_controls(st.sidebar, cohort.annotations)
    payload = st.session_state["_session_cluster_controls"][2]
    axis = AxisSettings(**payload["samples"]["settings"])
    st.session_state["pinned"] = cluster_session.assignments("samples", axis)
    st.session_state["first_group"] = groups.iloc[0]
""")
    app.session_state["_session_confirmed"] = session_data.preview(document, tmp_path)
    app.session_state["_sample_mode_settings"] = {"old": True}
    app.run()
    assert not app.exception
    assert app.session_state[GROUP_MODE_KEY] == ANNOTATION_MODE
    assert app.session_state[ANNOTATION_KEY] == "Subtype"
    assert "_sample_mode_settings" not in app.session_state
    assert app.session_state["opt_dm"] == "PCA"
    assert app.session_state["pinned"] is None
    assert app.session_state["first_group"] == ("Group C" if changed else "Group A")

    # Loading a saved list with no applied clustering should start with default controls.
    document["clustering"] = None
    app.session_state["_session_confirmed"] = session_data.preview(document, tmp_path)
    app.run()
    assert not app.exception
    assert GROUP_MODE_KEY not in app.session_state and ANNOTATION_KEY not in app.session_state


@pytest.fixture
def fitted_session(annotated):
    _, document = annotated
    payload = document["clustering"]
    sample = payload["samples"]
    sample["settings"].pop("annotation")
    sample["settings"].update(cluster_method="K-means", cluster_count=2, cluster_parameters={
        "init": "random", "tol": 1e-4, "max_iter": 230, "algorithm": "lloyd", "n_init": 5,
    })
    sample["assignments"] = [[name, f"S{i%2+1}"] for i, name in enumerate(sample["ids"])]
    return payload


def test_v1_session_keeps_saved_fit_across_an_annotation_detour(fitted_session):
    from survsig_remastered.sample_grouping import ANNOTATION_KEY, ANNOTATION_MODE, CLUSTER_MODE, GROUP_MODE_KEY

    payload = fitted_session
    app = AppTest.from_string("""
from dataclasses import replace
import streamlit as st
from survsig_remastered import cluster_session
from survsig_remastered.analysis_clustering import AxisSettings
data = st.session_state["payload"]
cluster_session.restore(data, reuse=True)
fitted = AxisSettings(**data["samples"]["settings"])
annotated = replace(fitted, annotation="Subtype", cluster_method=None, cluster_count=None, cluster_parameters={})
st.session_state["controls"] = cluster_session.sample_controls(annotated, (9, 4))
st.session_state["labels"] = cluster_session.assignments("samples", annotated)
st.session_state["original"] = cluster_session.assignments("samples", fitted)
""")
    app.session_state["payload"] = payload
    app.session_state[GROUP_MODE_KEY] = ANNOTATION_MODE
    app.session_state[ANNOTATION_KEY] = "Subtype"
    app.run()
    assert not app.exception
    assert app.session_state[GROUP_MODE_KEY] == CLUSTER_MODE
    assert ANNOTATION_KEY not in app.session_state
    assert app.session_state["controls"]["opt_dm"] == "PCA"
    assert "pot_clust" not in app.session_state["controls"]
    assert app.session_state["labels"] is None
    assert app.session_state["original"].values.tolist() == payload["samples"]["assignments"]


def _restored_app():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered import cluster_session
    from survsig_remastered.analysis_clustering import AxisSettings, _axis_settings
    from survsig_remastered.clustering_preprocess import prepare_clustering
    from survsig_remastered.sample_grouping import grouping_controls, remember_settings

    state = st.session_state
    payload = state["payload"]
    if state.pop("load", False):
        cluster_session.restore(payload, reuse=True)
    samples, genes = payload["samples"]["ids"], payload["genes"]["ids"]
    change = state.get("change")
    state["_clustering_input"] = "new cohort revision" if change == "data" else "original"
    if change == "samples":
        samples = samples[::-1]
    if change == "genes":
        genes = genes[::-1]
    matrix = pd.DataFrame(np.arange(81.).reshape(9, 9), columns=samples, index=genes)
    annotations = pd.DataFrame({"Subtype": ["A"] * 5 + ["B"] * 4}, index=samples)
    prepared, seed = prepare_clustering(matrix, "demo")
    cluster_session.begin(prepared.revision, samples, genes, None, seed)
    panel = st.sidebar.expander("Sample clustering")
    _, field, _ = grouping_controls(panel, annotations)
    settings = _axis_settings(panel, matrix.T.shape, annotation=field)
    remember_settings(settings, matrix.T.shape)
    gene_settings = AxisSettings(**payload["genes"]["settings"])
    state["pinned_samples"] = cluster_session.assignments("samples", settings)
    state["pinned_genes"] = cluster_session.assignments("genes", gene_settings)


@pytest.mark.parametrize("change", ["seed", "scaling", "samples", "genes", "data"])
def test_annotation_controls_suspend_saved_fits_only_for_unchanged_input(fitted_session, change):
    from survsig_remastered.sample_grouping import ANNOTATION_MODE, CLUSTER_MODE, GROUP_MODE_KEY

    payload = fitted_session
    gene_ids = [f"G{i}" for i in range(9)]
    payload["cluster_genes"] = True
    payload["genes"] = dict(ids=gene_ids, settings=payload["samples"]["settings"],
                            assignments=[[name, f"G{i%2+1}"] for i, name in enumerate(gene_ids)])
    app = AppTest.from_function(_restored_app, default_timeout=15)
    app.session_state["payload"] = payload
    app.session_state["load"] = True
    app.run()
    assert not app.exception
    assert app.session_state["pinned_samples"] is not None and app.session_state["pinned_genes"] is not None
    app.segmented_control(key=GROUP_MODE_KEY).set_value(ANNOTATION_MODE).run()
    if change == "scaling":
        app.toggle(key="z_score_toggle_clustering").set_value(False).run()
    else:
        app.number_input(key="clustering_seed").set_value(99).run()
    assert not app.exception
    assert app.session_state["pinned_samples"] is None and app.session_state["pinned_genes"] is None
    if change in ("samples", "genes", "data"):
        app.session_state["change"] = change
        app.run()
        assert not app.exception
        app.session_state["change"] = None
    app.segmented_control(key=GROUP_MODE_KEY).set_value(CLUSTER_MODE).run()
    assert not app.exception
    assert app.number_input(key="clustering_seed").value == payload["seed"]
    assert app.toggle(key="z_score_toggle_clustering").value == payload["z_clustering"]
    for axis in ("samples", "genes"):
        labels = app.session_state[f"pinned_{axis}"]
        if change in ("seed", "scaling"):
            assert labels is not None and labels.values.tolist() == payload[axis]["assignments"]
        else:
            assert labels is None
