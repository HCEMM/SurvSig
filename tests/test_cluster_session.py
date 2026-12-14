"""Round-trip tests for the portable clustering component of a saved session."""

import json
from itertools import zip_longest

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from survsig_remastered import analysis_clustering as clustering, cluster_session, legacy_clustering, legacy_embeddings
from survsig_remastered.clustering_controls import CONSENSUS_NMF, clustering_methods
from survsig_remastered.embedding_parameters import embedding_defaults, embedding_method_options


def _axis(prefix, n, *, reduction="PCA", method="K-means", features=10):
    ids = [f"{prefix}{i}" for i in range(n)]
    settings = None
    if reduction:
        params = dict(init="random", tol=1e-4, max_iter=230, algorithm="lloyd", n_init=5) if method else {}
        settings = dict(reduction=reduction, dimensions=2, cluster_method=method,
                        cluster_count=3 if method or reduction == CONSENSUS_NMF else None,
                        reduction_parameters=embedding_defaults(reduction, (n, features), 2), cluster_parameters=params)
    return dict(ids=ids, settings=settings, assignments=[[i, prefix + str(j % 3 + 1)] for j, i in enumerate(ids[::-1])])


def _session():
    return dict(samples=_axis("S", 12), genes=_axis("G", 10, reduction="UMAP", features=12),
                seed=75, z_clustering=False, z_heatmap=True, uploaded=False, cluster_genes=True)


@pytest.mark.parametrize("reduction,method", [
    (reduction, method if reduction != CONSENSUS_NMF else None)
    for reduction, method in zip_longest(
        embedding_method_options((24, 24)), ("K-means", *clustering_methods("UMAP", 24)[0]), fillvalue="HDBSCAN",
    )
])
def test_all_reducer_defaults_round_trip_through_widget_parameters(reduction, method):
    script = f"""
import streamlit as st
from survsig_remastered import analysis_clustering as clustering, cluster_session
st.session_state["opt_dm"] = {reduction!r}
if {method!r}:
    st.session_state["pot_clust"] = {method!r}
axis = clustering._axis_settings(st.container(), (24,24))
ids = list(range(24))
cluster_session.record(seed=42,z_clustering=True,z_heatmap=True,uploaded=False,cluster_genes=False,
                       samples=(ids,axis,None),genes=(ids,None,None))
st.session_state["snapshot"] = cluster_session.prepare_capture()
cluster_session.clear()
"""
    app = AppTest.from_string(script).run()
    assert not app.exception
    data = json.loads(json.dumps(app.session_state["snapshot"]()))
    assert data["samples"]["settings"]["cluster_method"] == method
    cluster_session.validate(data)


@pytest.mark.parametrize("edit", [
    lambda d: d.update(seed=True),
    lambda d: d["samples"]["ids"].__setitem__(0, "S1"),
    lambda d: d["genes"]["assignments"].pop(),
    lambda d: d["genes"]["assignments"].__setitem__(0, ["G9", "bad"]),
    lambda d: d["genes"]["settings"]["reduction_parameters"].update(n_neighbors=11),
    lambda d: d["genes"]["settings"]["reduction_parameters"].update(min_dist=float("nan")),
    lambda d: d["genes"]["settings"]["reduction_parameters"].update(min_dist=0.9, spread=0.2),
    lambda d: d["genes"]["assignments"].__setitem__(0, ["G9", "G4"]),
    lambda d: d["genes"]["settings"]["cluster_parameters"].update(max_iter=2**1200),
    lambda d: d["genes"]["settings"]["cluster_parameters"].update(init="bad"),
    lambda d: d["samples"]["settings"].update(cluster_count=1),
    lambda d: d["samples"]["settings"].update(cluster_method=None),
    lambda d: d["samples"]["settings"].update(widget_keys={"name": "unknown"}),
    lambda d: d["samples"]["settings"].update(dimensions=4),
])
def test_untrusted_settings_rejected(edit):
    data = _session()
    edit(data)
    with pytest.raises(ValueError):
        cluster_session.validate(data)


_APP = """
import streamlit as st
from types import SimpleNamespace
import pandas as pd
import numpy as np
from collections import defaultdict
from survsig_remastered import analysis_clustering as clustering, cluster_session
data = st.session_state["payload"]
if st.session_state.pop("load", False):
    cluster_session.restore(data, reuse=st.session_state["reuse"])
samples = data["samples"]["ids"]
genes = data["genes"]["ids"][:st.session_state["limit"]]
if st.session_state.get("reverse"):
    samples = samples[::-1]
matrix = pd.DataFrame(np.arange(len(samples)*len(genes)).reshape(len(genes),-1), index=genes,columns=samples)
views = SimpleNamespace(annotations=pd.DataFrame(index=samples), heatmap_annotations=pd.DataFrame(index=samples),
                        clinical=pd.DataFrame({"Time":2,"Status":1},index=samples),cancer_type=None)
uploaded = pd.Series(dict(data["genes"]["assignments"]), name="Cluster") if data["uploaded"] else None
exports = {}
clustering.render_clustering("cohort", "user", defaultdict(lambda: "path"), matrix, views, uploaded,
                             exports, context={}, active=False)
st.session_state["current"] = cluster_session.capture()
"""


@pytest.fixture
def run_clustering(monkeypatch):
    fits = []

    def reduce_embedding(method, matrix, nmf, dimensions, *args, **kwargs):
        return np.ones((len(matrix), dimensions))

    def fit(method, embedding, *args, gene, **kwargs):
        fits.append("genes" if gene else "samples")
        return np.zeros(len(embedding), dtype=int)

    def consensus(settings, matrix, ids):
        fits.append("consensus")
        return None, pd.DataFrame({"Samples": ids, "Cluster": "S1"})

    monkeypatch.setattr(legacy_embeddings, "reduce_embedding", reduce_embedding)
    monkeypatch.setattr(legacy_clustering, "fit_clustering", fit)
    monkeypatch.setattr(clustering, "_fit_consensus", consensus)
    for name in ("_show_side_plot", "_prune_side_outputs", "_show_cluster_plots"):
        monkeypatch.setattr(clustering, name, lambda *args, **kwargs: None)

    def run(data, *, reuse=True, reverse=False, limit=None):
        app = AppTest.from_string(_APP)
        for key, value in dict(payload=data, load=True, reuse=reuse, reverse=reverse, limit=limit).items():
            app.session_state[key] = value
        app.run()
        assert not app.exception
        return app, fits
    return run


def test_reuse_labels_in_row_order_until_explicit_recalculation_or_axis_changed(run_clustering):
    data = _session()
    app, fits = run_clustering(data)
    assert app.session_state["current"] == data
    assert fits == []
    app.select_slider(key="lust_num").set_value(4).run()
    assert fits == ["samples"]
    app.select_slider(key="lust_num").set_value(3).run()
    assert fits == ["samples"] * 2
    app.button(key="recalculate_clusters").click().run()
    assert fits[-2:] == ["genes", "samples"]
    assert app.session_state["current"]["genes"]["assignments"] != data["genes"]["assignments"]


def test_reuse_consensus_without_refit_until_recalculated(run_clustering):
    data = _session()
    data["samples"] = _axis("S", 12, reduction=CONSENSUS_NMF, method=None)
    data["genes"].update(settings=None, assignments=[])
    data["cluster_genes"] = False
    app, fits = run_clustering(data)
    assert app.session_state["current"] == data
    assert not fits
    app.toggle(key="z_score_toggle_heatmap_heatmap").set_value(False).run()
    assert app.session_state["current"]["samples"] == data["samples"]
    assert not fits
    app.button(key="recalculate_clusters").click().run()
    assert fits == ["consensus"]


def test_heatmap_toggle_drops_saved_assignments_when_gene_eligibility_changes():
    data = _session()
    app = AppTest.from_string("""
import streamlit as st
from survsig_remastered import cluster_session
payload = st.session_state["payload"]
if st.session_state.pop("load", False):
    cluster_session.restore(payload, reuse=True)
sample_ids = payload["samples"]["ids"]
gene_ids = payload["genes"]["ids"]
changed = st.checkbox("Include constant gene")
revision = ("user", tuple(gene_ids), tuple(sample_ids), False, not changed)
cluster_session.begin(revision, sample_ids, gene_ids + (["constant"] if changed else []), None, payload["seed"])
""")
    app.session_state["payload"] = data
    app.session_state["load"] = True
    app.run()
    assert not app.exception
    assert "_session_cluster_assignments" in app.session_state
    app.checkbox[0].check().run()
    assert not app.exception
    assert "_session_cluster_assignments" not in app.session_state


def test_uploaded_small_gene_set_and_seed_change(run_clustering):
    data = _session()
    data["uploaded"] = True
    data["genes"] = _axis("G", 5, reduction=None, method=None)
    data["genes"]["assignments"][0][1] = "Uploaded A"
    app, fits = run_clustering(data)
    assert app.session_state["current"] == data
    assert fits == []
    app.number_input(key="clustering_seed").set_value(19).run()
    assert fits == ["samples"]
    assert dict(app.session_state["current"]["genes"]["assignments"]) == dict(data["genes"]["assignments"])


@pytest.mark.parametrize("rate", ["auto", 100])
def test_uploaded_groups_and_nondefault_embedding_parameters(run_clustering, rate):
    data = _session()
    data["uploaded"] = True
    data["genes"] = _axis("G", 10, reduction="t-SNE", method=None, features=12)
    data["genes"]["settings"]["reduction_parameters"].update(learning_rate=rate)
    data["samples"]["settings"]["reduction_parameters"].update(whiten=True)
    app, fits = run_clustering(data)
    assert app.session_state["current"] == data
    assert fits == []


@pytest.mark.parametrize("reuse,reverse", [(True, True), (False, False)])
def test_different_input_uses_controls_but_never_labels(run_clustering, reuse, reverse):
    data = _session()
    app, fits = run_clustering(data, reuse=reuse, reverse=reverse)
    assert fits == ["genes", "samples"]
    assert app.session_state["current"]["samples"]["settings"] == data["samples"]["settings"]


def test_changed_matrix_drops_only_incompatible_controls(run_clustering):
    data = _session()
    app, fits = run_clustering(data, reuse=False, limit=9)
    assert fits == ["genes", "samples"]
    current = app.session_state["current"]
    assert current["samples"]["settings"] == data["samples"]["settings"]
    assert current["genes"]["settings"]["reduction_parameters"]["n_neighbors"] == 8
    cluster_session.validate(current)
