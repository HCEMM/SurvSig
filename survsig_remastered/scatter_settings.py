"""Editable marker styling for the shared preview and scatter exports."""

from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING

import streamlit as st

from .plot_download import plot_settings

if TYPE_CHECKING:
    from plotly.graph_objects import Figure


@dataclass(frozen=True)
class ScatterStyle:
    marker_size: float | None = None
    outline: bool = True
    outline_width: float = 2.0
    outline_color: str = "#000000"
    opacity: float = 1.0
    hover_ids: bool = False
    azimuth: int = 45
    elevation: int = 19


def render_scatter_settings(panel, *, gene: bool = False, static_dimensions: int = 0) -> ScatterStyle:
    """Keep the original automatic sizes and separate sample and gene controls."""
    subject = "gene" if gene else "sample"
    size = panel.number_input(
        "Marker size (px)", 0., 50., 0., .5, format="%.1f",
        key=f"scatter_marker_size:{subject}", persist_state="page",
    )
    panel.caption("Size 0 uses automatic sizing.")
    outline = panel.toggle("Marker outline", value=True, key=f"scatter_outline:{subject}", persist_state="page")
    width = panel.number_input(
        "Border width (px)", 0., 8., .5 if static_dimensions else 2., .25,
        key=f"scatter_outline_width:{subject}", disabled=not outline, persist_state="page",
    )
    color = panel.color_picker(
        "Border color", value="#000000", key=f"scatter_outline_color:{subject}",
        disabled=not outline, persist_state="page",
    )
    opacity = panel.slider(
        "Marker opacity", min_value=0.1, max_value=1.0, value=1.0, step=0.05,
        key=f"scatter_opacity:{subject}", persist_state="page",
    )
    hover_ids = not static_dimensions and panel.toggle(
        f"Show {subject} IDs on hover", key=f"scatter_hover:{subject}", persist_state="page",
    )
    azimuth, elevation = ScatterStyle.azimuth, ScatterStyle.elevation
    if static_dimensions == 3:
        azimuth = panel.slider("Azimuth (°)", -180, 180, azimuth,
                               key=f"scatter_azimuth:{subject}", persist_state="page")
        elevation = panel.slider("Elevation (°)", -90, 90, elevation,
                                 key=f"scatter_elevation:{subject}", persist_state="page")
    return ScatterStyle(
        marker_size=size or None, outline=outline, outline_width=width, outline_color=color,
        opacity=opacity, hover_ids=hover_ids, azimuth=azimuth, elevation=elevation,
    )


def scatter_menu(subject: str, *, static_dimensions: int = 0) -> ScatterStyle:
    with plot_settings(f"cluster_plot_settings:{subject}"):
        style = render_scatter_settings(st, gene=subject == "gene", static_dimensions=static_dimensions)
        defaults = ScatterStyle(outline_width=.5 if static_dimensions else 2.)
        reset = {
            f"scatter_marker_size:{subject}": 0.,
            f"scatter_outline:{subject}": defaults.outline,
            f"scatter_outline_width:{subject}": defaults.outline_width,
            f"scatter_outline_color:{subject}": defaults.outline_color,
            f"scatter_opacity:{subject}": defaults.opacity,
            f"scatter_hover:{subject}": defaults.hover_ids,
        }
        if static_dimensions == 3:
            reset[f"scatter_azimuth:{subject}"] = defaults.azimuth
            reset[f"scatter_elevation:{subject}"] = defaults.elevation
        st.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                  key=f"scatter_reset:{subject}", on_click=st.session_state.update, args=(reset,))
    return style


def marker_traces(figure: "Figure"):
    """Skip lines, violins and other layers that have their own styling."""
    for trace in figure.data:
        if (
            trace.type in ("scatter", "scattergl", "scatter3d")
            and "markers" in (trace.mode or "").split("+")
        ):
            yield trace


def style_scatter(figure: "Figure", effective_colors: Mapping[str, str], style: ScatterStyle) -> None:
    """Modify the marks while keeping the legacy plot geometry and animation."""
    hover = "closest" if style.hover_ids else False
    figure.layout.hovermode = hover
    if any(trace.type == "scatter3d" for trace in figure.data):
        figure.update_scenes(hovermode=hover)
    for trace in marker_traces(figure):
        # Plotly Express keeps hover_name aligned to the sorted points in each cluster.
        trace.hoverinfo = "text+name" if style.hover_ids else "skip"
        trace.hovertemplate = "%{hovertext}<extra>%{fullData.name}</extra>" if style.hover_ids else None
        marker = trace.marker
        if style.marker_size is not None:
            marker.size = style.marker_size
        color = effective_colors.get(trace.name)
        if color is not None:
            marker.color = color
        marker.opacity = style.opacity
        marker.line.width = style.outline_width if style.outline else 0
        marker.line.color = style.outline_color
