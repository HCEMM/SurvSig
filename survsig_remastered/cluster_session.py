"""Portable records of applied clustering controls and ordered memberships.

Only local control definitions may supply Streamlit keys. The JSON carries
model parameters and assignment rows, never widget keys or fitted estimators.
"""

from __future__ import annotations

import math
import re
from functools import partial
from typing import Callable

import pandas as pd
import streamlit as st

from .clustering_controls import CONSENSUS_NMF, cluster_counts, clustering_methods, consensus_cluster_counts
from .clustering_parameters import render_clustering_parameters
from .embedding_parameters import embedding_method_options, render_embedding_parameters

_SNAPSHOT = "_session_cluster_snapshot"
_RESTORED = "_session_cluster_assignments"
_PENDING = "_session_cluster_controls"
_SETTINGS = ("reduction", "dimensions", "cluster_method", "cluster_count", "reduction_parameters", "cluster_parameters")
_FLAGS = ("z_clustering", "z_heatmap", "uploaded", "cluster_genes")


def _check(condition: bool, message="Invalid clustering settings in this session.") -> None:
    if not condition:
        raise ValueError(message)


def _settings(axis):
    if axis is None:
        return None
    settings = {key: getattr(axis, key) for key in _SETTINGS}
    # Keep ordinary sample and gene axes byte-compatible with existing v1 records.
    if getattr(axis, "annotation", None) is not None:
        settings["annotation"] = axis.annotation
    return settings


def record(*, seed, z_clustering, z_heatmap, uploaded, cluster_genes, samples, genes):
    """Retain the two small label tables by reference until a session is requested."""
    st.session_state[_SNAPSHOT] = dict(seed=seed, z_clustering=z_clustering, z_heatmap=z_heatmap,
                                       uploaded=uploaded, cluster_genes=cluster_genes, samples=samples, genes=genes)


def capture() -> dict | None:
    return prepare_capture()()


def prepare_capture() -> Callable[[], dict | None]:
    """Freeze the current references on the app thread, then defer serialization."""
    return partial(_serialize, st.session_state.get(_SNAPSHOT))


def _serialize(snapshot) -> dict | None:
    if snapshot is None:
        return None
    data = snapshot.copy()
    for name in ("samples", "genes"):
        ids, settings, labels = data[name]
        rows = [] if labels is None else [[str(i), str(label)] for i, label in labels["Cluster"].items()]
        data[name] = {"ids": list(map(str, ids)), "settings": _settings(settings), "assignments": rows}
    return data


class _Fields:
    """Read values through the actual forms, checking their current bounds and choices."""

    def __init__(self, parameters, controls):
        _check(type(parameters) is dict)
        self.parameters = parameters.copy()
        self.controls = controls

    def __call__(self, name):
        _check(name in self.parameters)
        self.value = self.parameters[name]
        return self

    def selectbox(self, label, options, *, key, **_):
        _check(any(type(self.value) is type(v) and self.value == v for v in options),
               f"Invalid saved choice for {label}.")
        self.controls[key] = self.value
        return self.value

    select_slider = selectbox

    def toggle(self, label, **kwargs):
        return self.selectbox(label, (True, False), **kwargs)

    def number_input(self, label, min_value, max_value=None, value=None, *, key, **_):
        number = self.value
        valid = (type(number) is type(value) and (type(number) is int or math.isfinite(number)) and number >= min_value
                 and (max_value is None or number <= max_value))
        _check(valid, f"Invalid saved value for {label}.")
        self.controls[key] = number
        return number

    slider = number_input


def _axis_controls(settings, shape, *, gene, uploaded, assigned, seed):
    _check(isinstance(settings, dict))
    annotated = "annotation" in settings
    expected = set(_SETTINGS)
    if annotated:
        expected.add("annotation")
        field = settings["annotation"]
        _check(not gene and isinstance(field, str) and field.strip() and field.isprintable(),
               "Invalid sample grouping annotation.")
    _check(settings.keys() == expected)
    reduction, dimensions, method, count, reduction_params, params = (settings[k] for k in _SETTINGS)
    _check(reduction in embedding_method_options(shape, gene=gene))
    _check(not annotated or reduction != CONSENSUS_NMF)
    _check(type(dimensions) is int and dimensions in (2, 3))
    controls = {"opt_dm_genes" if gene else "opt_dm": reduction}
    if reduction in ("Correlation", CONSENSUS_NMF):
        _check(dimensions == 2)
    else:
        controls["3d_chb_gene" if gene else "3d_chb"] = dimensions == 3

    fields = _Fields(reduction_params, controls)
    # Convert the three automatic estimator values back to their UI representations.
    if reduction == "UMAP":
        if reduction_params.get("n_epochs") is None:
            fields.parameters["n_epochs"] = 0
        key = "umap_gene_neigh" if gene else "umap_neigh"
        controls[f"_embedding_umap_defaults_v2:{key}"] = True
    elif reduction == "PHATE" and reduction_params.get("t") == "auto":
        fields.parameters["t"] = 0
    elif reduction == "t-SNE":
        auto = reduction_params.get("learning_rate") == "auto"
        fields.parameters["automatic_rate"] = auto
        if auto:
            fields.parameters["learning_rate"] = 50
    restored = render_embedding_parameters(None, reduction, shape, dimensions, gene=gene, replay=fields)
    _check(restored == reduction_params)
    if annotated or uploaded or reduction == CONSENSUS_NMF:
        _check(method is None and params == {})
        if annotated or uploaded:
            _check(count is None)
        else:
            _check(type(count) is int and count in consensus_cluster_counts(shape))
            controls["nmf_num_clust"] = count
        return controls

    _check(method in clustering_methods(reduction, shape[0])[0])
    key = "pot_clust_genes" if gene else "pot_clust"
    correlation = reduction == "Correlation"
    controls[key] = method
    controls[f"_{key}_family"] = correlation
    controls[f"_{key}_choices"] = {correlation: method}
    if counts := cluster_counts(method, shape[0]):
        _check(type(count) is int and count in counts)
        controls["genes_clust_num" if gene else "lust_num"] = count
    else:
        _check(count is None)
    restored = render_clustering_parameters(None, method, shape[0], gene=gene, replay=_Fields(params, controls))
    _check(restored == params)
    if assigned:
        # A saved *successful* fit must also obey joint estimator constraints,
        # for example UMAP spread >= minimum distance or 2D haversine.
        from .legacy_clustering import effective_clustering
        from .legacy_embeddings import effective_embedding

        _, actual, _, _ = effective_embedding(reduction, shape, dimensions, seed, reduction_params)
        effective_clustering(method, actual or shape[0], count, seed, params)
    return controls


def sample_controls(settings, shape):
    """Replay the applied sample controls when switching between grouping modes."""
    return _axis_controls(_settings(settings), shape, gene=False, uploaded=False, assigned=False, seed=42)


def _validate_axis(axis, *, gene, active, uploaded):
    _check(type(axis) is dict and axis.keys() == {"ids", "settings", "assignments"})
    ids, rows = axis["ids"], axis["assignments"]
    _check(isinstance(ids, list) and len(ids) >= (1 if gene else 8))
    _check(all(isinstance(i, str) and i.strip() for i in ids) and len(set(ids)) == len(ids),
           "Invalid or duplicate clustering IDs.")
    _check(isinstance(rows, list))
    if not active:
        _check(not rows and axis["settings"] is None)
        return
    if gene and len(ids) < 8:
        _check(uploaded and axis["settings"] is None)
    else:
        _check(isinstance(axis["settings"], dict))
    if not rows:
        _check(not uploaded)
        return
    _check(len(rows) == len(ids), "Incomplete saved cluster assignments.")
    annotated = not gene and "annotation" in axis["settings"]
    for row in rows:
        _check(type(row) is list and len(row) == 2 and all(type(x) is str and x.strip() for x in row),
               "Invalid saved cluster label.")
        if not uploaded and not annotated:
            pattern = r"G(?:0|[1-9][0-9]{0,8})" if gene else r"S(?:0|[1-9][0-9]{0,8})"
            _check(re.fullmatch(pattern, row[1]) and int(row[1][1:]) <= len(ids), "Invalid saved cluster label.")
    _check({row[0] for row in rows} == set(ids), "Saved labels do not match clustering IDs.")


def _controls(data):
    _check(type(data) is dict and data.keys() == {"samples", "genes", "seed", *_FLAGS})
    _check(all(type(data[key]) is bool for key in _FLAGS))
    _check(type(data["seed"]) is int and 1 <= data["seed"] < 2**32)
    _validate_axis(data["samples"], gene=False, active=True, uploaded=False)
    _validate_axis(data["genes"], gene=True, active=data["cluster_genes"], uploaded=data["uploaded"])
    shape = len(data["samples"]["ids"]), len(data["genes"]["ids"])
    axes = {}
    for name, gene in (("samples", False), ("genes", True)):
        settings = data[name]["settings"]
        if settings is not None:
            rows = data[name]["assignments"]
            axes[name] = _axis_controls(settings, shape[::-1] if gene else shape,
                                        gene=gene, uploaded=gene and data["uploaded"],
                                        assigned=bool(rows), seed=data["seed"])
            if settings["cluster_count"] is not None:
                _check(all(1 <= int(label[1:]) <= settings["cluster_count"] for _, label in rows),
                       "Saved label outside the selected cluster count.")
    return shape, axes


def validate(payload: dict) -> None:
    """Validate an untrusted clustering record without reading or changing the running app."""
    _controls(payload)


def clear() -> None:
    for key in (_SNAPSHOT, _RESTORED, _PENDING):
        st.session_state.pop(key, None)
    cache = st.session_state.get("_numerical_clustering_cache")
    if cache is not None:
        cache.active_consensus = None


def restore(payload: dict, *, reuse: bool) -> None:
    """Install applied controls before widgets, staging labels for a second input check."""
    from .sample_grouping import ANNOTATION_KEY, ANNOTATION_MODE, CLUSTER_MODE, GROUP_MODE_KEY

    shape, axes = _controls(payload)
    clear()
    field = payload["samples"]["settings"].get("annotation")
    st.session_state.pop("_sample_mode_settings", None)
    st.session_state[GROUP_MODE_KEY] = ANNOTATION_MODE if field else CLUSTER_MODE
    if field:
        st.session_state[ANNOTATION_KEY] = field
    else:
        st.session_state.pop(ANNOTATION_KEY, None)
    st.session_state.update({
        "clustering_seed": payload["seed"], "z_score_toggle_clustering": payload["z_clustering"],
        "z_score_toggle_heatmap_heatmap": payload["z_heatmap"], "gene_clust_chb": payload["cluster_genes"],
        "_using_uploaded_gene_clusters": payload["uploaded"],
    })
    for controls in axes.values():
        st.session_state.update(controls)
    st.session_state[_PENDING] = (shape, axes, payload)
    if reuse:
        st.session_state[_RESTORED] = {"payload": payload, "revision": None}


def begin(revision, sample_ids, gene_ids, uploaded_groups, seed):
    """Bind the saved records to exactly this input. Any subsequent input edit drops the binding."""
    from .sample_grouping import ANNOTATION_MODE, GROUP_MODE_KEY

    state = st.session_state
    pending = state.pop(_PENDING, None)
    if pending:
        shape, axes, payload = pending
        current = len(sample_ids), len(gene_ids)
        uploaded = uploaded_groups is not None
        if shape != current or payload["uploaded"] != uploaded:
            # Keep controls that remain valid. Perplexity and k, for example,
            # may no longer fit the matrix after an update to the cohort.
            state.pop(_RESTORED, None)
            for name, controls in axes.items():
                gene = name == "genes"
                try:
                    _check(not gene or (current[1] >= 8 and payload["uploaded"] == uploaded))
                    _axis_controls(payload[name]["settings"], current[::-1] if gene else current,
                                   gene=gene, uploaded=gene and uploaded, assigned=False, seed=seed)
                except ValueError:
                    for key in controls:
                        state.pop(key, None)
                    st.warning(f"Saved settings no longer fit the available {name}. Using defaults for this axis.")
    saved = state.get(_RESTORED)
    if not saved:
        return
    data = saved["payload"]
    # Heatmap scaling only matters if it changes eligibility (e.g. constant
    # rows). Keep the actual input axes, including their order, in the binding.
    binding = (revision[:-2], tuple(sample_ids), tuple(gene_ids), state.get("_clustering_input"),
               bool(state.get("_restored_genes")))
    if saved["revision"] is None:
        valid = (data["seed"] == seed and (data["z_clustering"], data["z_heatmap"]) == revision[-2:]
                 and data["samples"]["ids"] == list(map(str, sample_ids))
                 and data["genes"]["ids"] == list(map(str, gene_ids)))
        if valid and data["uploaded"] and data["cluster_genes"]:
            expected = dict(data["genes"]["assignments"])
            valid = all(expected[str(i)] == str(label) for i, label in uploaded_groups.loc[gene_ids].items())
        if not valid:
            state.pop(_RESTORED)
            st.warning("The prepared input or settings changed. Recalculating cluster assignments.")
            return
        saved["revision"] = binding
    if saved["revision"] != binding or data["uploaded"] != (uploaded_groups is not None):
        state.pop(_RESTORED)
        return

    # Each grouping mode remembers its own seed and scaling. Never reuse labels
    # under different fit settings, but allow a return to the original mode.
    saved["paused"] = data["seed"] != seed or data["z_clustering"] != revision[-2]
    saved_annotation = "annotation" in data["samples"]["settings"]
    current_annotation = state.get(GROUP_MODE_KEY) == ANNOTATION_MODE
    if saved["paused"] and saved_annotation == current_annotation:
        state.pop(_RESTORED)


def assignments(name, settings, *, active=True):
    """Keep independent restored axes until the user edits that axis or recalculates."""
    saved = st.session_state.get(_RESTORED)
    if not saved:
        return None
    axis = saved["payload"][name]
    # Annotation memberships always come from the current cohort, never an upload.
    if name == "samples" and (getattr(settings, "annotation", None) or "annotation" in axis["settings"]):
        return None
    if not axis["assignments"] or name in saved.get("changed", ()):
        return None
    if not active or _settings(settings) != axis["settings"]:
        saved.setdefault("changed", set()).add(name)
        return None
    if saved.get("paused"):
        return None
    # The assignment order is significant for heatmaps, colors and downstream displays.
    if name not in saved:
        saved[name] = pd.DataFrame(axis["assignments"], columns=["Samples", "Cluster"])
    return saved[name]
