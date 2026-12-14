"""Transport, semantic validation and portable data identity for saved sessions."""

from dataclasses import replace
from io import BytesIO
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
import pandas as pd
import pytest

from survsig_remastered import selection, session_data, session_file
from survsig_remastered.clustering_controls import CONSENSUS_NMF
from survsig_remastered.cohort import CohortData, select_subtypes
from survsig_remastered.embedding_parameters import embedding_defaults
from survsig_remastered.results_export import build_result_zip


def _upload(content, name="example.json"):
    file = BytesIO(content)
    file.name = name
    return file


@pytest.fixture
def cohort(monkeypatch):
    samples = [f"Case{i}" for i in range(10)]
    matrix = pd.DataFrame(np.arange(60, dtype=float).reshape(6, 10),
                          index=[f"G{i}" for i in range(6)], columns=samples)
    matrix.loc["G4", "Case2"] = np.nan  # In the list but not in clustering.
    matrix.loc["G5"] = 1  # Not eligible when Z-scoring.
    matrix["Case3"] = np.nan  # Not represented by any gene.
    data = CohortData(
        "George-SCLC", matrix,
        pd.DataFrame({"Subtype": ["A", None, "B", "A", "A"] * 2, "Stage": ["I", "II"] * 5}, index=samples),
        pd.DataFrame({"Time": np.arange(1, 10), "Status": [1, 1, 0] * 3}, index=samples[:-1]),
        "OS", ("Subtype", "Stage"), "different-installation",
    )
    monkeypatch.setattr(selection, "cached_cohort", lambda *args: data)
    return data


def _payload(data):
    genes = data.expression.index.tolist()
    selection = {"genes": genes, "source": "upload", "groups": dict.fromkeys(genes, "GROUP"),
                 "mapping": [[i, "Upload", i + 1, g, "Group"] for i, g in enumerate(genes)]}
    cohort = session_data.capture_cohort(data, {}, None, genes)
    ids = list(data.expression.dropna(axis=1, how="all"))
    axis = dict(reduction=CONSENSUS_NMF, dimensions=2, cluster_method=None, cluster_count=2,
                reduction_parameters=embedding_defaults(CONSENSUS_NMF, (len(ids), 4), 2), cluster_parameters={})
    clustering = dict(
        uploaded=True, cluster_genes=True, z_clustering=True, z_heatmap=False, seed=13,
        samples=dict(ids=ids, settings=axis, assignments=[[s, f"S{i%2+1}"] for i, s in enumerate(ids[::-1])]),
        genes=dict(ids=genes[:4], settings=None, assignments=[[g, "GROUP"] for g in genes[:4]]),
    )
    return cohort, selection, clustering


def test_standalone_and_results_zip_have_same_session(cohort, tmp_path):
    raw = session_file.encode(*_payload(cohort))
    file = _upload(raw)
    doc = session_file.decode(file)
    assert file.tell() == 0
    assert session_data.preview(doc, tmp_path).matches
    assert set(doc) == {"application", "schema_version", "software", "created_utc", "selection", "cohort", "clustering"}
    assert b"Case3" not in raw and b"Time" not in raw and b"Status" not in raw
    assert b"different-installation" not in raw
    for mode in (True, False):
        blob = build_result_zip(None, standard=mode, paths={}, session_file=lambda: raw)
        assert session_file.decode(_upload(blob, "archive.ZIP")) == doc


@pytest.mark.parametrize("combine", ["AND", "OR"])
def test_unclustered_selection_with_subtypes_and_missing_values(cohort, tmp_path, combine):
    _, genes, _ = _payload(cohort)
    filters = {"Subtype": [None, "A"], "Stage": ["II"]}
    filtered = select_subtypes(cohort, filters, mode=combine)
    saved = session_data.capture_cohort(filtered, {
        "combine_fields": combine, **{f"filter: {key}": values for key, values in filters.items()}
    }, None, genes["genes"])
    doc = session_file.decode(_upload(session_file.encode(saved, genes, None)))
    assert session_data.preview(doc, tmp_path).matches
    assert saved["sample_count"] == len(filtered.expression.columns)
    assert saved["subtypes"] == filters
    assert session_data.cohort_widgets(saved)["subtype:('George-SCLC', (), False):Subtype"] == [None, "A"]
    doc["cohort"]["subtypes"]["Subtype"] = ["removed"]
    with pytest.raises(ValueError, match="option"):
        session_data.preview(doc, tmp_path)


@pytest.mark.parametrize("attr", ["expression", "survival", "annotations"])
def test_changed_data_disables_saved_labels_even_if_names_match(cohort, attr, tmp_path):
    doc = session_file.decode(_upload(session_file.encode(*_payload(cohort))))
    getattr(cohort, attr).iloc[0, 0] = "C" if attr == "annotations" else 7
    assert not session_data.preview(doc, tmp_path).matches


def test_portable_data_identity_and_changed_loaded_tumors(cohort, monkeypatch, tmp_path):
    from streamlit.testing.v1 import AppTest

    from survsig_remastered import tcga

    data = replace(cohort, cohort="TCGA")
    monkeypatch.setattr(selection, "available_tcga_types", lambda _: ("A", "B", "C"))
    monkeypatch.setattr(selection, "cached_cohort", lambda *args: data)
    monkeypatch.setattr(tcga, "tcga_available_endpoints", lambda d: ("OS", "PFI"))
    monkeypatch.setattr(tcga, "tcga_with_endpoint", lambda d, ep: replace(d, endpoint=ep))
    _, genes, clusters = _payload(cohort)
    saved = session_data.capture_cohort(replace(data, endpoint="PFI", cache_token="old-revision"),
                                        {"tumor_types": ("A", "C")}, "PanCancer", genes["genes"])
    doc = session_file.decode(_upload(session_file.encode(saved, genes, clusters)))
    assert session_data.preview(doc, tmp_path).matches
    widgets = session_data.cohort_widgets(saved)
    assert widgets["tcga_endpoint"] == "PFI" and widgets["tcga_loaded_types:PanCancer"] == ["A", "C"]
    app = AppTest.from_string("""
from survsig_remastered.selection import render_tumor_types
render_tumor_types(("A", "B", "C"))
""")
    for key, value in widgets.items():
        app.session_state[key] = value
    app.run()
    assert not app.exception
    assert app.sidebar.selectbox[0].value == "PanCancer"
    assert app.sidebar.multiselect[0].value == ["A", "C"]
    monkeypatch.setattr(selection, "available_tcga_types", lambda _: ("A", "B"))
    with pytest.raises(ValueError, match="tumor types"):
        session_data.preview(doc, tmp_path)


def test_forged_positions_or_group_names_rejected_even_with_new_checksum(cohort, tmp_path):
    saved, selected, groups = _payload(cohort)
    groups["samples"]["ids"].reverse()
    file = _upload(session_file.encode(saved, selected, groups))
    with pytest.raises(ValueError, match="sample order"):
        session_data.preview(session_file.decode(file), tmp_path)
    groups["genes"]["assignments"][0][1] = "OTHER"
    with pytest.raises(ValueError, match="disagree"):
        session_file.decode(_upload(session_file.encode(saved, selected, groups)))
    groups["uploaded"] = False
    groups["cluster_genes"] = False
    groups["genes"]["assignments"] = []
    with pytest.raises(ValueError, match="saved selection"):
        session_file.decode(_upload(session_file.encode(saved, selected, groups)))


def test_version_corruption_and_injected_data(cohort):
    values = _payload(cohort)
    raw = session_file.encode(*values)
    for content in [raw.replace(b'"seed":13', b'"seed":12'), b'{"a":1,"a":2}', b'{"x":NaN}',
                    b'\x80\x04', b'[]', b'null', b'{', raw.replace(b'"schema_version":1', b'"schema_version":2')]:
        with pytest.raises(ValueError):
            session_file.decode(_upload(content))
    values[0]["widget"] = "unexpected"
    with pytest.raises(ValueError, match="cohort"):
        session_file.decode(_upload(session_file.encode(*values)))


def test_zip_only_reads_one_root_session_and_checks_size(cohort, monkeypatch):
    raw = session_file.encode(*_payload(cohort))
    stream = _upload(b"", "input.zip")
    with ZipFile(stream, "w", ZIP_DEFLATED) as archive:
        archive.writestr("../outside", b"not extracted")
        archive.writestr("nested/SurvSig_session.json", b"unrelated")
    with pytest.raises(ValueError, match="root"):
        session_file.decode(stream)
    with ZipFile(stream, "a", ZIP_DEFLATED) as archive:
        archive.writestr(session_file.SESSION_FILE, raw)
    assert session_file.decode(stream) == session_file.decode(_upload(raw))
    monkeypatch.setattr(session_file, "MAX_JSON", len(raw) - 1)
    with pytest.raises(ValueError, match="oversized"):
        session_file.decode(stream)
    with pytest.raises(ValueError, match="JSON"):
        session_file.decode(_upload(raw))
    with ZipFile(stream, "a") as archive, pytest.warns(UserWarning, match="Duplicate"):
        archive.writestr(session_file.SESSION_FILE, raw)
    with pytest.raises(ValueError, match="root"):
        session_file.decode(stream)


def test_resave_keeps_original_software_per_restored_axis(cohort):
    from survsig_remastered.clustering_record import _software

    versions = {**_software(), "numpy": "1.25.0"}
    raw = session_file.encode(*_payload(cohort), origins={"samples": versions})
    doc = session_file.decode(_upload(raw))
    assert session_file.assignment_versions(doc["software"], "samples") == versions
    assert session_file.assignment_versions(doc["software"], "genes") == _software()
    assert doc["software"]["numpy"] == _software()["numpy"]


def test_saved_session_uses_actual_selection_limit_before_clustering_exclusions(cohort, tmp_path, monkeypatch):
    doc = session_file.decode(_upload(session_file.encode(*_payload(cohort))))
    monkeypatch.setenv("SURVSIG_MAX_SAMPLES", "9")
    with pytest.raises(ValueError, match="selects 10 samples"):
        session_data.preview(doc, tmp_path)
    monkeypatch.setenv("SURVSIG_MAX_SAMPLES", "10")
    assert session_data.preview(doc, tmp_path).matches


def test_pancancer_session_checks_filtered_matrix_before_loading_expression(cohort, monkeypatch, tmp_path):
    from survsig_remastered import tcga

    samples = pd.Index([f"S{i}" for i in range(5001)])
    data = CohortData(
        "TCGA", pd.DataFrame(columns=samples),
        pd.DataFrame({"Subtype": ["A"] * 5000 + ["B"]}, index=samples),
        pd.DataFrame({"Time": [4], "Status": [1]}, index=samples[:1]), "OS", ("Subtype",),
    )
    saved, _, _ = _payload(cohort)
    saved.update(collection="TCGA", dataset="TCGA", cancer_type="PanCancer", tumor_types=["A", "B"])
    symbols = [f"G{i}" for i in range(1500)]
    selected = {"source": "manual", "genes": symbols, "groups": {},
                "mapping": [[i, "Manual", i + 1, g, ""] for i, g in enumerate(symbols)]}
    selected["mapping"].append([0, "Manual", 1501, "G0_ALIAS", ""])
    document = session_file.decode(_upload(session_file.encode(saved, selected, None)))
    monkeypatch.setattr(selection, "available_tcga_types", lambda _: ("A", "B"))
    monkeypatch.setattr(selection, "tcga_for_filters", lambda *args: data)
    monkeypatch.setattr(tcga, "tcga_available_endpoints", lambda d: ("OS",))
    monkeypatch.setattr(tcga, "tcga_with_endpoint", lambda d, ep: d)
    calls = []

    def admit(root, cohort, tumors, ids, *, preview):
        calls.append((len(ids), preview))
        values = np.broadcast_to(1., (len(symbols), len(ids)))
        return replace(cohort.for_samples(ids), expression=pd.DataFrame(values, index=symbols, columns=ids))

    monkeypatch.setattr(selection, "admitted_tcga", admit)
    monkeypatch.setattr(session_data, "_fingerprint", lambda *args: ("changed", 1500))
    with pytest.raises(ValueError, match="1,499"):
        session_data.preview(document, tmp_path)
    assert not calls
    document["cohort"]["subtypes"] = {"Subtype": ["A"]}
    assert session_data.preview(document, tmp_path).samples == 5000
    assert calls == [(5000, True)]


def test_session_limits_user_and_finder_gene_lists():
    from survsig_remastered.session_genes import validate
    for source in ("finder", "upload"):
        key = "finder" if source == "finder" else "mapping"
        payload = {"source": source, "genes": [f"G{i}" for i in range(3001)], "groups": {}, key: []}
        with pytest.raises(ValueError, match="3,000"):
            validate(payload)
