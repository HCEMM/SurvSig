"""Shared presentation for analysis context, counts and per-view downloads."""

from functools import partial

import streamlit as st


def analysis_heading(title, context, *, actions=False):
    """Reserve room for actions that can only be built after computing results."""
    if actions:
        row = st.container(horizontal=True, vertical_alignment="center")
        heading = row.container(gap=9)
        tools = row.container(width="content")
    else:
        heading = st.container(gap=9)
        tools = None
    heading.title(title, anchor=False)
    if context:
        heading.caption(context)
    return tools


def summary_metrics(key, counts, *, minimum=126):
    row = st.grid(len(counts), min_column_width=minimum, key=key)
    for label, count in counts.items():
        row.cell().metric(label, "–" if count is None else f"{count:,}")


def _csv_content(csv):
    return csv.table.to_csv(index=csv.index, header=csv.header)


@st.fragment
def download_tables(scope, tables):
    """Only register buttons in the open menu. Build a single CSV on click."""
    with st.popover("Download tables", icon=":material/download:", key=f"{scope}_tables",
                    on_change="rerun") as menu:
        if not menu.open:
            return
        for label, name, csv in tables:
            st.download_button(label, data=partial(_csv_content, csv),
                               file_name=name, mime="text/csv", on_click="ignore",
                               key=f"{scope}_download:{name}", width="stretch")
