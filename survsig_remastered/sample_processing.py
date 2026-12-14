"""On-demand sample counts, exclusion records and feature selection provenance."""

from functools import partial

import numpy as np
import streamlit as st

from .analysis_ui import summary_metrics
from .results_export import CsvResult


@st.fragment
def sample_summary(scope: str, counts: dict[str, int], samples, *, caption="", hide_index=False, column_config=None):
    """Build the table only when visible and serialize it only on download."""
    key = f"{scope}_sample_processing"
    with st.expander("Sample processing summary", key=key, on_change="rerun") as panel:
        if not panel.open:
            return
        summary_metrics(f"{key}_counts", counts, minimum=150)
        if caption:
            st.caption(caption)
        table = samples() if callable(samples) else samples
        st.dataframe(table, width="stretch", hide_index=hide_index, column_config=column_config)
        st.download_button("Download sample table", data=partial(table.to_csv, index=not hide_index),
                           file_name=f"{scope}_samples.csv", mime="text/csv", on_click="ignore",
                           key=f"{key}_download", icon=":material/download:")


def add_cox_membership(membership, complete):
    """Keep assignment and model inclusion separate, including excluded Intermediate rows."""
    if complete is not None:
        membership["Cox included"] = membership.index.isin(complete)
        membership["Cox exclusion"] = np.where(
            membership.Included & ~membership["Cox included"],
            "Missing or filtered covariates", membership.Exclusion,
        )


def restore_survival_tables(scope, tables, data, annotations):
    """Remove obsolete model data from both the model and the sample table."""
    from .numerical_cache import _content_key
    from .ssgsea_cox import clear_cox, cox_is_current

    model = f"{scope}_cox.csv"
    groups = f"{scope}_groups.csv"
    if model in tables and (not cox_is_current(scope=scope) or annotations != _content_key(data.annotations)):
        clear_cox(scope=scope)
        tables.pop(model)
        membership = tables[groups].table.drop(columns=["Cox included", "Cox exclusion"], errors="ignore")
        tables[groups] = CsvResult(membership)
    return tables


def finder_note(exports, cohort: str, outcome: str) -> str:
    """Only call a result exploratory for a matching reference and clinical outcome."""
    if not outcome or "finder_settings.csv" not in exports:
        return ""
    from .statistics_session import EXPLORATORY, finder_field

    if finder_field(exports, cohort) != outcome:
        return ""
    if exports["finder_settings.csv"].table.iloc[0].get("Restored list", False):
        return (f"{EXPLORATORY}. The restored Finder list used the same cohort. "
                "Samples may overlap. Independent validation is recommended.")
    return (f"{EXPLORATORY}. Gene Set Finder ranked genes on overlapping samples. "
            "Independent validation is recommended.")
