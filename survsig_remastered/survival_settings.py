"""Shared Kaplan–Meier controls with independent state for each analysis."""

from dataclasses import replace
from typing import Literal

import streamlit as st

from .cluster_survival import DEFAULT_CENSOR_SIZE, ClusterSurvivalPlot
from .plot_download import plot_settings

_CORNERS = ("Top right", "Top left", "Bottom right", "Bottom left")
SurvivalScope = Literal["ssgsea", "gene"]


def _sync_censor_visibility(prefix: str) -> None:
    size_key = f"{prefix}_censor_size"
    visible = st.session_state[size_key] > 0
    if not visible:
        # Disabling the input in this same rerun would discard the submitted zero.
        st.session_state[size_key] = 0.
    st.session_state[f"{prefix}_censors"] = visible


def survival_plot_settings(
    plot: ClusterSurvivalPlot, *, scope: Literal["cluster"] | SurvivalScope,
) -> ClusterSurvivalPlot:
    """Apply display choices to the fitted curves, keeping the original for reset."""
    prefix = f"{scope}_km"
    width_key = "cluster_km_width" if scope == "cluster" else f"{prefix}_curve_width"
    size_key = f"{prefix}_censor_size"
    defaults = {
        f"{prefix}_censors": True, f"{prefix}_ticks": True, width_key: plot.curve_width,
        size_key: DEFAULT_CENSOR_SIZE,
        f"{prefix}_p_position": _CORNERS[0], f"{prefix}_hr_position": _CORNERS[0],
    }
    with plot_settings(f"{scope}_plot_settings:survival"):
        visible = st.session_state.get(size_key, DEFAULT_CENSOR_SIZE) > 0
        censors = st.toggle("Show censor marks (+)", value=visible, key=f"{prefix}_censors", persist_state="page")
        ticks = st.toggle("Show axis ticks", value=True, key=f"{prefix}_ticks", persist_state="page")
        width = st.number_input("Curve width (pt)", .5, 6., plot.curve_width, .1, format="%.1f",
                                key=width_key, persist_state="page")
        if censors and not visible:
            # Turning marks back on after a manual zero needs a visible size.
            st.session_state[size_key] = DEFAULT_CENSOR_SIZE
        size = st.number_input("Censor mark size (pt)", 0., 16., DEFAULT_CENSOR_SIZE, .5, format="%.1f",
                               key=size_key, persist_state="page", on_change=_sync_censor_visibility,
                               args=(prefix,), disabled=not censors)
        p = st.selectbox("p-value position", _CORNERS, key=f"{prefix}_p_position", persist_state="page")
        hr = _CORNERS[0]
        if len(plot.groups) == 2:
            hr = st.selectbox("HR position", _CORNERS, key=f"{prefix}_hr_position", persist_state="page")
        st.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                  key=f"{prefix}_reset", on_click=st.session_state.update, args=(defaults,))

    if not censors:
        size = 0.
    if size == plot.censor_size and ticks and width == plot.curve_width and p == hr == _CORNERS[0]:
        return plot
    return replace(plot, censor_size=size, show_axis_ticks=ticks, curve_width=width, p_position=p, hr_position=hr)
