"""Summarize the same survival rows used by the Clustering plot."""

import warnings
from itertools import combinations

import numpy as np
import pandas as pd
import streamlit as st
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.exceptions import ConvergenceError, ConvergenceWarning
from lifelines.statistics import logrank_test

from .analysis_data_cache import cache_analysis_data

PAIRWISE_COLUMNS = ["Comparison", "p-value", "HR", "HR_CI_Lower", "HR_CI_Upper"]


def _hazard_ratio(rows: pd.DataFrame, first_cluster: str) -> tuple[float, float, float]:
    if not rows["Status"].any():
        return (np.nan, np.nan, np.nan)

    model_data = rows[["Time", "Status"]].assign(
        group=rows["Cluster"].eq(first_cluster).astype(int)
    )
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", ConvergenceWarning)
            cox = CoxPHFitter().fit(model_data, duration_col="Time", event_col="Status")
    except (ConvergenceError, ConvergenceWarning, ValueError, ArithmeticError, np.linalg.LinAlgError):
        return (np.nan, np.nan, np.nan)

    coefficient = cox.params_["group"]
    margin = 1.96 * cox.standard_errors_["group"]
    return tuple(np.exp([coefficient, coefficient - margin, coefficient + margin]))


@cache_analysis_data(max_entries=16)
def survival_tables(rows: pd.DataFrame, *, pairwise=True) -> tuple[pd.DataFrame, pd.DataFrame]:
    groups = list(rows.groupby("Cluster", sort=False, observed=True))
    summary = pd.DataFrame(
        [
            (name, len(group), KaplanMeierFitter().fit(group.Time, group.Status).median_survival_time_)
            for name, group in groups
        ],
        columns=["Cluster_ID", "Cluster_Size", "Median_Survival_Time"],
    )
    return summary, pairwise_comparisons(groups) if pairwise else pd.DataFrame(columns=PAIRWISE_COLUMNS)


def pairwise_comparisons(groups: list[tuple[str, pd.DataFrame]]) -> pd.DataFrame:
    """Keep the original group order and the first group as HR numerator."""
    comparisons = []
    for (first, left), (second, right) in combinations(groups, 2):
        p_value = logrank_test(left.Time, right.Time, left.Status, right.Status).p_value
        estimates = _hazard_ratio(pd.concat([left, right]), first)
        comparisons.append((f"{first} vs {second}", p_value, *estimates))
    return pd.DataFrame(comparisons, columns=PAIRWISE_COLUMNS)


@st.fragment
def render_survival_summary_rows(reports, *, annotation=None):
    """Leave the pairwise Cox models to the first open or download, whichever happens first."""
    with st.expander("Survival summary", key="cluster_summary_panel", on_change="rerun") as panel:
        if not panel.open:
            return
        summary, pairwise = reports()
        grid = st.grid(2, min_column_width=340)
        sizes, comparisons = grid.cell(), grid.cell()
        if annotation:
            summary = summary.rename(columns={"Cluster_ID": annotation, "Cluster_Size": "Samples"})
        sizes.subheader(f"Survival by {annotation}" if annotation else "Survival by cluster", anchor=False)
        sizes.dataframe(summary, width="stretch", height=200, hide_index=True)
        comparisons.subheader("Pairwise comparisons", anchor=False)
        if pairwise.empty:
            comparisons.caption("Enable pairwise survival tests above to display and export the comparisons.")
            return
        comparisons.dataframe(pairwise, width="stretch", height=200, hide_index=True)
        if pairwise["HR"].isna().any():
            comparisons.caption("HR is shown for comparisons with an estimable Cox model.")


def register_survival_tables(paths, exports, rows, note="", *, pairwise=True):
    """Register both CSVs before any draw. Fit once, on display or first download."""
    from functools import partial
    from threading import Lock
    from time import monotonic

    from .cache_policy import ML_CACHE_TTL_SECONDS
    from .results_export import DeferredCsvResult

    from streamlit.runtime.scriptrunner import get_script_run_ctx
    from .heatmap_settings import _table_revision

    cache_key = "_active_survival_report"
    in_app = get_script_run_ctx(suppress_warning=True) is not None
    if in_app:
        identity = _table_revision(rows), note, pairwise
        previous = st.session_state.get(cache_key)
        if previous and previous[0] == identity and monotonic() - previous[1] < ML_CACHE_TTL_SECONDS:
            for name, item in previous[2].items():
                exports[paths[name]] = item
            return previous[3]
    lock = Lock()
    result = None
    created = 0.0

    def get():
        nonlocal result, created
        with lock:
            if result is None or monotonic() - created >= ML_CACHE_TTL_SECONDS:
                result = survival_tables(rows, pairwise=pairwise)
                created = monotonic()
            return result

    def table(index):
        frame = get()[index]
        return frame.assign(Interpretation=note) if note else frame

    names = ("survival_summary", "survival_pairwise") if pairwise else ("survival_summary",)
    entries = {name: DeferredCsvResult(partial(table, i)) for i, name in enumerate(names)}
    for name, item in entries.items():
        exports[paths[name]] = item
    if in_app:
        st.session_state[cache_key] = identity, monotonic(), entries, get
    return get
