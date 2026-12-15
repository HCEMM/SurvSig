"""Sidebar controls shared by sample and gene clustering."""

import streamlit as st

from .embedding_parameters import embedding_method_options

CONSENSUS_NMF = "NMF Clustering"
_FIXED_COUNT = (
    "K-means", "Gaussian Mixture Model", "Agglomerative Clustering", "Self-Organizing Map",
)


def consensus_cluster_counts(shape: tuple[int, int]) -> tuple[int, ...]:
    return tuple(range(2, min(15, *shape) + 1))


def reduction_controls(panel, shape: tuple[int, int], *, gene: bool = False, annotation=False) -> tuple[str, int]:
    options = embedding_method_options(shape, gene=gene)
    if annotation:
        options = tuple(option for option in options if option != CONSENSUS_NMF)
    key = "opt_dm_genes" if gene else "opt_dm"
    if key in st.session_state and st.session_state[key] not in options:
        del st.session_state[key]
    dimension_toggle = panel.empty()
    method = panel.selectbox(
        "Reduction", options, index=options.index("UMAP") if "UMAP" in options else 0,
        key=key,
    )
    if method in ("Correlation", CONSENSUS_NMF):
        return method, 2
    in_3d = dimension_toggle.toggle(
        "Analyse in 3D", value=True, key="3d_chb_gene" if gene else "3d_chb",
    )
    return method, 3 if in_3d else 2


def clustering_methods(reduction: str, size: int) -> tuple[tuple[str, ...], str]:
    correlation = reduction == "Correlation"
    if correlation:
        choices = (*_FIXED_COUNT[:3], "DynamicTreeCut", "HDBSCAN", "OPTICS")
        default = "DynamicTreeCut"
    else:
        tree_cut = ("DynamicTreeCut",) if size >= 20 else ()
        choices = (*_FIXED_COUNT, *tree_cut, "HDBSCAN", "OPTICS")
        default = tree_cut[0] if tree_cut else "K-means"
    return choices, default


def cluster_counts(method: str, size: int) -> range:
    if method not in _FIXED_COUNT:
        return range(0)
    maximum = size if size < 30 else 15
    return range(2, maximum + 1)


def clustering_controls(panel, reduction: str, size: int, *, gene: bool = False) -> tuple[str, int | None]:
    correlation = reduction == "Correlation"
    choices, default = clustering_methods(reduction, size)
    key = "pot_clust_genes" if gene else "pot_clust"
    family_key = f"_{key}_family"
    selection_key = f"_{key}_choices"
    selections = st.session_state.get(selection_key, {})
    previous_family = st.session_state.get(family_key)
    restoring = previous_family is not None and (correlation != previous_family or key not in st.session_state)
    selected = selections.get(correlation, default) if restoring else st.session_state.get(key, default)
    if selected not in choices:
        selected = default
    index = choices.index(default)
    if restoring or (key in st.session_state and st.session_state[key] != selected):
        st.session_state[key] = selected
        index = None
    method = panel.selectbox(
        "Method", choices, index=index,
        key=key,
    )
    st.session_state[family_key] = correlation
    st.session_state[selection_key] = {**selections, correlation: method}
    count = None
    if counts := cluster_counts(method, size):
        count = panel.select_slider(
            "Number of clusters", tuple(counts),
            value=2, key="genes_clust_num" if gene else "lust_num",
        )
    return method, count
