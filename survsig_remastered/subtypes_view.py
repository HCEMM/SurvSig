"""Display subtype annotations for the globally selected samples."""

import pandas as pd
import streamlit as st

from .cohort import CohortData


def _subtype_counts(data: CohortData) -> pd.DataFrame:
    rows = []
    for field in data.subtype_fields:
        values = data.annotations[field]
        counts = values.astype(object).value_counts(sort=False)
        rows.extend((field, str(value), count) for value, count in counts.items())
        if missing := values.isna().sum():
            rows.append((field, "(Missing)", missing))
    return pd.DataFrame(rows, columns=["Annotation", "Value", "Samples"])


def render_subtypes(data: CohortData, *, total_samples: int) -> None:
    st.caption(
        f"{data.expression.shape[1]:,} of {total_samples:,} samples selected. "
        f"{len(data.survival):,} with a complete {data.endpoint} endpoint."
    )
    if data.annotations.empty:
        return

    st.dataframe(_subtype_counts(data), hide_index=True, width="stretch")
    if data.cohort == "TCGA" or not st.toggle(
        ":red[Display Annotations]", key="hm_preview", value=True
    ):
        return

    from Scripts.plotly_plots import plotly_heatmap
    from Scripts.user_interaction import get_session_id, naming

    path = naming(get_session_id())[17]
    try:
        plotly_heatmap(data.annotations.copy(), data.expression.columns, data.cohort, path)
    except (RuntimeError, ValueError, KeyError, OSError) as exc:
        st.warning(f"Annotation preview is unavailable: {exc}")
