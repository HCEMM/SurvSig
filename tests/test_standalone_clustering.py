"""The active clustering methods must work without the previous application."""

import builtins
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest


@pytest.fixture(autouse=True)
def forbid_original_scripts(monkeypatch):
    original = builtins.__import__

    def checked(name, *args, **kwargs):
        if name.split(".")[0] == "Scripts":
            pytest.fail(f"Active clustering imported {name}")
        return original(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", checked)


@pytest.mark.parametrize("subject,n,size", [("sample", 150, 15), ("gene", 151, 12.5),
                                            ("sample", 500, 15), ("gene", 501, 10)])
def test_standalone_scatter_preserves_coordinates_and_marker_defaults(monkeypatch, subject, n, size):
    from survsig_remastered import analysis_clustering as clustering

    captures = []
    monkeypatch.setattr(clustering.st, "session_state", {})
    monkeypatch.setattr(clustering, "_show_scatter", lambda scatter, *args, **kw: captures.append(scatter))
    from contextlib import nullcontext

    coords = np.arange(n * 2).reshape(n, 2)
    names = [f"ID{i}" for i in range(n)]
    labels = [f"S{i % 5}" for i in range(n)]
    clustering._show_cluster_scatter(nullcontext(), coords, labels, names, subject, {}, "figure.pdf")
    (figure, marker_size), = captures
    assert marker_size == size
    assert [trace.name for trace in figure.data] == sorted(set(labels))
    for trace in figure.data:
        assert trace.type == "scatter"
        for x, y, name in zip(trace.x, trace.y, trace.hovertext, strict=True):
            i = int(name[2:])
            assert tuple(coords[i]) == (x, y)
            assert trace.name == labels[i]


def test_standalone_correlation_and_nmf_fitting_and_display():
    from bignmf.models.jnmf.integrative import IntegrativeJnmf
    from survsig_remastered.legacy_embeddings import consensus_preview, fit_nmf_consensus, reduce_embedding

    frame = pd.DataFrame(np.random.default_rng(42).uniform(.1, 5, size=(8, 12)),
                         columns=[f"ID{i}" for i in range(12)])
    result = reduce_embedding("Correlation", frame.T, None, 2, 42, {"method": "Spearman"})
    pd.testing.assert_frame_equal(result, frame.corr(method="spearman"))
    # Match the starting state for this test alone. Production retains the
    # library's own random initialization.
    state = np.random.get_state()
    try:
        np.random.seed(42)
        reference = IntegrativeJnmf({"sim1": frame}, 2, .01)
        reference.run(2, 5)
        reference.cluster_data()
        reference.calc_consensus_matrices()
        np.random.seed(42)
        model, labels = fit_nmf_consensus(frame, 2, {"trials": 2, "max_iter": 5})
    finally:
        np.random.set_state(state)
    pd.testing.assert_frame_equal(labels["sim1"], reference.h_cluster["sim1"], check_exact=True)
    np.testing.assert_array_equal(model.consensus_matrix_h["sim1"], reference.consensus_matrix_h["sim1"])
    assert sorted(labels["sim1"].columns) == sorted(frame.columns)
    assert model.consensus_matrix_h["sim1"].shape == (12, 12)
    captured = []
    panel = SimpleNamespace(plotly_chart=lambda figure, **kw: captured.append(figure))
    consensus_preview(model, ("#0000FF", "#FFFFFF", "#FF0000"), frame.columns, "matrix.pdf", (panel,), True)
    trace = captured[0].data[0]
    np.testing.assert_array_equal(trace.z, model.consensus_matrix_h["sim1"])
    np.testing.assert_array_equal(trace.x, model.consensus_column_ids["sim1"])
    np.testing.assert_array_equal(trace.y, trace.x)
