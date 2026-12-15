"""Grouping labels and the sample table use the same eligibility rules."""

import pandas as pd
import pytest

from survsig_remastered.export_tables import _cluster_samples
from survsig_remastered.sample_grouping import MISSING_GROUP, annotation_groups


def test_groups_keep_aligned_identifiers_and_separate_missing_observations():
    annotations = pd.DataFrame(
        {"Stage": [" 02", "2 ", None, "NA_Stage", " Unknown ", "[Not Available]", ""]},
        index=["a", "c", "b", "e", "d", "g", "f"],
    )
    labels = annotation_groups(annotations, "Stage")
    assert labels.index.equals(annotations.index)
    assert labels.tolist() == ["02", "2"] + [MISSING_GROUP] * 5
    with pytest.raises(ValueError, match="two observed"):
        annotation_groups(annotations.drop("a"), "Stage")
    for field in ("Cluster", "Time", "Status", "Samples", "bcr_patient_barcode"):
        with pytest.raises(ValueError, match="unavailable"):
            annotation_groups(annotations.rename(columns={"Stage": field}), field)


def test_missing_group_is_plotted_but_never_counted_for_survival_or_lost_on_export():
    index = pd.Index(["S2", "S1", "S4", "S3"], name="Samples")
    groups = annotation_groups(pd.DataFrame({"Stage": ["A", "B", None, "B"]}, index=index), "Stage")
    clinical = pd.DataFrame({"Time": [10, 11, 12, None], "Status": [0, 1, 0, 1]}, index=index)
    clinical["Cluster"] = groups.mask(groups == MISSING_GROUP)
    frames = {
        "sample_clusters": groups.to_frame(),
        "cluster_survival": clinical,
        "annotations": groups.to_frame(),
        "clustering_settings": pd.DataFrame(
            [["Sample clustering", "annotation", "Stage"]], columns=["Section", "Parameter", "Value"],
        ),
    }
    out = _cluster_samples(frames, index).table
    assert out.index.tolist() == list(index)
    assert out["Grouped by"].eq("Stage").all()
    assert out["Annotation Stage"].equals(out.Cluster)
    assert out["Survival eligible"].tolist() == [True, True, False, False]
    assert out.loc["S4", "Survival exclusion"] == "Missing annotation: Stage"
    assert "survival time" in out.loc["S3", "Survival exclusion"]


def _missing_dataset():
    import numpy as np
    import pandas as pd
    import streamlit as st

    from survsig_remastered.analysis_clustering import render_clustering
    from survsig_remastered.analysis_tabs import legacy_views
    from survsig_remastered.cohort import CohortData
    from survsig_remastered.export_tables import _cluster_samples
    from survsig_remastered.session_artifacts import session_paths

    index = pd.Index([f"Case{i}" for i in range(24)])
    matrix = pd.DataFrame(np.random.default_rng(42).normal(size=(7, len(index))),
                          index=[f"G{i}" for i in range(7)], columns=index)
    n = st.session_state["levels"]
    annotations = pd.DataFrame({"Subtype": ["NA_Subtype"] + [f"T{i % n}" for i in range(23)]}, index=index)
    survival = pd.DataFrame({"Time": np.arange(1, 25), "Status": [0, 1] * 12}, index=index)
    data = CohortData("George-SCLC", matrix, annotations, survival, "OS", ("Subtype",))
    user, paths = session_paths()
    exports = {}
    render_clustering(data.cohort, user, paths, matrix, legacy_views(data), None, exports,
                      context={"endpoint": "OS"}, active=True)
    frames = {name: exports[paths[name]].table for name in ("sample_clusters", "annotations", "cluster_survival")}
    frames["clustering_settings"] = exports["clustering_settings.csv"].table
    st.session_state["samples"] = _cluster_samples(frames, index).table


@pytest.mark.parametrize("levels", [3, 20])
def test_export_retains_source_codes_with_or_without_heatmap(tmp_path, monkeypatch, levels):
    from streamlit.testing.v1 import AppTest

    from survsig_remastered.sample_grouping import ANNOTATION_MODE, GROUP_MODE_KEY

    monkeypatch.chdir(tmp_path)
    app = AppTest.from_function(_missing_dataset, default_timeout=20)
    app.session_state["levels"] = levels
    app.session_state["opt_dm"] = "PCA"
    app.session_state[GROUP_MODE_KEY] = ANNOTATION_MODE
    app.run()
    assert not app.exception and not app.error
    row = app.session_state["samples"].loc["Case0"]
    assert row["Cluster"] == MISSING_GROUP
    assert row["Annotation Subtype"] == "NA_Subtype"
    assert row["Survival exclusion"] == "Missing annotation: Subtype"
    assert app.session_state["samples"]["Survival eligible"].sum() == 23
    assert any(h.value == "Samples by Subtype" for h in app.subheader)
    assert any(p.label == "Survival summary" for p in app.expander)
    assert any(h.value == "Expression heatmap" for h in app.subheader) == (levels == 3)
