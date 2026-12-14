"""Compatibility API for callers of the original standalone clinical controls."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import streamlit as st

from .finder_core import BINNED, CONTINUOUS, KRUSKAL, FinderCache, FinderOptions
from .finder_stats import (
    _balance,
    _clinical_labels,
    _rank_f,
    _rank_tests,
    _split,
    _statistics,
    clinical_default,
    clinical_fields,
    clinical_groups,
    clinical_result,
)
from .large_data import gene_limit

if TYPE_CHECKING:
    from streamlit.delta_generator import DeltaGenerator

    from .cohort import CohortData

__all__ = ["clinical_gene_selection", "clinical_groups", "render_clinical_finder"]

_METHODS = ("Kruskal Wallis", "Artificial Neural Network", "Nearest Centroid", "Naive Bayes")


def _complete_expression(expression: pd.DataFrame, samples: pd.Index) -> pd.DataFrame:
    values = expression if expression.columns.equals(samples) else expression.loc[:, samples]
    complete = np.isfinite(values.to_numpy()).all(axis=0)
    return values.T if complete.all() else values.loc[:, complete].T


def _method(name):
    if name not in _METHODS:
        raise ValueError(f"Unknown clinical classifier: {name}.")
    if name == "Kruskal Wallis":
        return KRUSKAL
    return BINNED if name == "Naive Bayes" else CONTINUOUS


def clinical_gene_selection(
    expression: pd.DataFrame, labels: pd.Series, method: str, count: int, seed: int,
) -> pd.Index:
    labels = _clinical_labels(labels.reindex(expression.index))
    opts = FinderOptions(method=_method(method), groups=tuple(labels.unique()), count=count, legacy=True)
    train, _ = _split(labels, seed)
    table = _statistics(expression.T, expression.columns, labels.loc[train], opts)
    return _rank_f(table, expression.columns, opts, {})[1]


def _kruskal_genes(
    expression: pd.DataFrame, labels: pd.Series, correction: str, alpha: float,
) -> pd.DataFrame:
    labels = _clinical_labels(labels.reindex(expression.index))
    opts = FinderOptions(method=KRUSKAL, groups=tuple(labels.unique()), correction=correction, alpha=alpha)
    table = _statistics(expression.T, expression.columns, labels, opts)
    ordered, _ = _rank_tests(table, opts, FinderCache(), None, {})
    results = table.loc[ordered].rename_axis("Gene").reset_index()
    return results.loc[results.Significant, ["Gene", "Score", "P", "Adjusted P", "Significant"]].rename(
        columns={"Score": "Statistic", "P": "P-Value", "Adjusted P": "Adjusted P-Value"},
    )


def _balanced_axes(
    expression: pd.DataFrame, labels: pd.Series, top_genes: int, components: int | None,
    representative: str, distance: str, seed: int, keep_genes: int | None,
) -> tuple[pd.Index, pd.Index]:
    opts = FinderOptions(
        balance=True, balance_top=top_genes, balance_components=components,
        representative=representative, distance=distance, seed=seed,
    )
    samples, variance, _ = _balance(expression.T, labels, expression.columns, opts)
    return samples, expression.columns if keep_genes is None else variance.nlargest(keep_genes).index


def _balance_options(expression: pd.DataFrame, settings: DeltaGenerator) -> dict:
    controls = settings.expander("Balance settings")
    top = controls.select_slider(
        "Top variable genes used in balancing", options=(1000, 2000, 3000, 4000, 5000, 10000),
        value=5000, key="clinical_balance_top",
    )
    use_pca = controls.toggle("Use PCA", value=True, key="clinical_balance_pca")
    maximum = min(len(expression), expression.shape[1], top, 10)
    components = 1 if maximum == 1 else controls.slider(
        "PCA components", min_value=1, max_value=maximum,
        value=2, key="clinical_balance_components", help="Used when PCA is enabled.",
    )
    representative = controls.selectbox(
        "Representative method", ("Centroid", "Medoid"), key="clinical_balance_representative",
    )
    distance = controls.selectbox(
        "Distance metric", ("Euclidean", "Pearson"), key="clinical_balance_metric",
    )
    reduce = controls.toggle("Reduce the number of genes by variance", key="clinical_balance_reduce")
    keep = controls.number_input(
        "Genes after variance reduction", min_value=2500, max_value=20000,
        value=5000, key="clinical_balance_gene_count",
    )
    return {
        "balance_top": top,
        "balance_components": components if use_pca else None,
        "representative": representative,
        "distance": distance,
        "keep_genes": keep if reduce else None,
    }


def render_clinical_finder(
    source: CohortData, target_expression: pd.DataFrame, settings: DeltaGenerator,
) -> tuple[pd.Index, str] | None:
    group_counts = clinical_fields(source)
    if not group_counts or source.expression.empty:
        settings.info("Choose a scope with at least two clinical groups of three samples each.")
        return None

    fields = list(group_counts)
    field = settings.selectbox(
        "Clinical detail", fields, index=fields.index(clinical_default(source, fields)),
        key="clin_detail",
    )
    counts = group_counts[field]
    options = counts.index.tolist()
    selected = settings.multiselect(
        "Clinical groups", options, default=options[:2], max_selections=8,
        format_func=lambda label: f"{label} ({counts[label]:,} samples)",
        key=f"clinical_groups:{source.cohort}:{field}",
    )
    if len(selected) < 2:
        settings.info("Select at least two clinical groups.")
        return None

    saved_method = st.session_state.get("_finder_clinical_method")
    default_method = _METHODS.index(saved_method) if saved_method in _METHODS else 1
    method = settings.selectbox(
        "Clinical selection method", _METHODS, index=default_method, key="meth_sele",
    )
    st.session_state["_finder_clinical_method"] = method

    expression = source.expression.T
    max_genes = gene_limit(target_expression.shape[1])
    count, top, correction, alpha = None, None, "fdr_bh", 0.05
    balance = settings.toggle("Balance the dataset", key="clinical_balance")
    advanced = settings.form("clinical_finder_settings", border=False, enter_to_submit=False)
    seed = advanced.number_input(
        "Random state", min_value=1, max_value=2**32 - 1, value=42,
        key="random_state_gene_sign_clinic",
    )
    if method == "Kruskal Wallis":
        maximum = min(10000, expression.shape[1])
        top = advanced.number_input(
            "Top variable genes", min_value=min(100, maximum), max_value=maximum,
            value=min(5000, maximum), key="top_var",
        )
        correction = advanced.selectbox(
            "P-value correction", ("fdr_bh", "fdr_by", "bonferroni", "holm"),
            key="p_correction_kruskal",
        )
        alpha = advanced.select_slider(
            "Alpha", options=(0.001, 0.01, 0.05), value=0.05, key="kruskal_alpha",
        )

    balance_options = _balance_options(expression, advanced) if balance else {}
    if method != "Kruskal Wallis":
        maximum = min(max_genes, expression.shape[1], balance_options.get("keep_genes") or max_genes)
        minimum = min(5, maximum)
        default = 1000 if expression.shape[1] >= 2500 else maximum // 2
        count = advanced.number_input(
            "Number of genes", min_value=minimum, max_value=maximum,
            value=min(maximum, max(minimum, default)), key="n_genes_nir",
        )
    advanced.form_submit_button("Apply Finder Settings")

    options = FinderOptions(
        method=_method(method), field=field, groups=tuple(selected), seed=seed, legacy=True,
        top=top, count=count, correction=correction, alpha=alpha, balance=balance, **balance_options,
    )
    try:
        result = clinical_result(source, options, FinderCache(), None, max_genes=max_genes)
    except ValueError as error:
        settings.warning(f"Clinical gene selection could not run. {error}")
        return None
    genes = result.genes
    if options.method == KRUSKAL:
        maximum = min(result.details["Significant in direction"], max_genes)
        if not maximum:
            settings.info("No genes met the adjusted p-value threshold.")
            return None
        count = settings.number_input(
            "Number of significant genes", min_value=1, max_value=maximum,
            value=len(genes), key="clinical_significant_count",
        )
        results = result.table.loc[result.table.Significant].head(count)
        settings.dataframe(results, hide_index=True)
        genes = pd.Index(results.Gene)
    groups = ", ".join(f"{g} ({counts[g]:,})" for g in selected)
    return genes, f"{method} by {field} with {groups}."
