"""Independent, on-demand figure controls for the Statistics clinical view."""

from collections.abc import Callable
from dataclasses import fields, is_dataclass
from functools import partial

import pandas as pd
import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS
from .finder_core import fingerprint
from .large_plots import DensePlot, render_image, show_preview
from .plot_download import plot_settings, render_plot_downloads
from .ssgsea_plots import annotation_colors, group_color_settings, panels
from .statistics_associations import AssociationDetail
from .statistics_session import _revision
from .statistics_plots_figures import (
    DIVERGING,
    METRICS,
    PlotStyle,
    annotation_plot,
    association_heatmap,
    composition_plot,
    differences_plot,
    distribution_plot,
)


def _settings(key: str, *, height=420, legend=False, markers=False, values=False, palettes=(), extra=None):
    """Style changes stay local to the figure, including resets and export callbacks."""
    reset = {}

    def control(widget, name, label, default, **kwargs):
        item = f"{key}:{name}"
        reset[item] = default
        if "options" not in kwargs:
            kwargs["value"] = default
        return widget(label, key=item, persist_state="page", **kwargs)

    with plot_settings(f"{key}:settings"):
        options = dict(
            height=control(st.number_input, "height", "Height (px)", height, min_value=240, max_value=1600, step=20),
            font=control(st.number_input, "font", "Font size (px)", 13, min_value=9, max_value=24),
        )
        if legend:
            options["legend"] = control(st.selectbox, "legend", "Legend position", "Below",
                                        options=("Below", "Right", "Hidden"))
        if values:
            options["show_values"] = control(st.toggle, "values", "Show values", True)
        if palettes:
            options["palette"] = control(st.selectbox, "palette", "Color palette", palettes[0], options=palettes)
        if markers:
            options.update(
                marker=control(st.number_input, "marker", "Marker size (px)", 0., min_value=0., max_value=50.,
                               step=.5, help="Use 0 for automatic sizing."),
                opacity=control(st.slider, "opacity", "Marker opacity", .85, min_value=.1, max_value=1., step=.05),
                width=control(st.number_input, "width", "Border width (px)", .7, min_value=0., max_value=8., step=.1),
                color=control(st.color_picker, "color", "Border color", "#FFFFFF"),
            )
        if extra is not None:
            extra(control)
        st.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                  key=f"{key}:reset", on_click=st.session_state.update, args=(reset,))
    return PlotStyle(**options)


@st.cache_resource(scope="session", max_entries=8, ttl=ML_CACHE_TTL_SECONDS, show_spinner=False)
def _figure_snapshot(identity, _create):
    # Both the preview and the download callback only read the completed figure.
    return _create()


def _plot_key(value):
    # Equal pandas objects can have different underlying blocks on a cache hit.
    if isinstance(value, pd.Series):
        return _revision(value.to_frame())
    if isinstance(value, pd.DataFrame):
        return _revision(value)
    # An open fragment can outlive a Streamlit module reload. Never pickle
    # class instances from that fragment. Preserve field and palette order.
    if is_dataclass(value):
        return tuple((f.name, _plot_key(getattr(value, f.name))) for f in fields(value))
    if isinstance(value, dict):
        return tuple((key, _plot_key(item)) for key, item in value.items())
    return value


def _figure(builder, *args, **kwargs):
    # Hash full inputs, including the selected page, track order and color maps.
    identity = fingerprint(builder.__name__, tuple(map(_plot_key, args)), _plot_key(kwargs))
    return _figure_snapshot(identity, partial(builder, *args, **kwargs))


def _preview(container, fig, key: str, *, csv=None):
    formats = {f"Download {fmt.upper()}": f"{key}.{fmt}" for fmt in ("png", "pdf")}
    if isinstance(fig, DensePlot):
        callbacks = {f"Download {fmt.upper()}": partial(render_image, fig, fmt) for fmt in ("png", "pdf")}
    else:
        callbacks = {f"Download {fmt.upper()}": partial(
            fig.to_image, format=fmt, width=1000, height=fig.layout.height, scale=2 if fmt == "png" else 1,
        ) for fmt in ("png", "pdf")}
    for label, create in (csv or {}).items():
        formats[f"Download {label} CSV"] = f"{key}_{label.lower()}.csv"
        callbacks[f"Download {label} CSV"] = create
    render_plot_downloads(
        formats, key=key, render_on_download=callbacks,
    )
    if isinstance(fig, DensePlot):
        show_preview(container, fig)
    else:
        container.plotly_chart(fig, key=f"{key}:plot", theme=None, width="stretch",
                               config={"displaylogo": False, "scrollZoom": False, "displayModeBar": True})


def _toolbar():
    return st.container(horizontal=True, vertical_alignment="center")


@st.fragment
def _composition(counts: pd.DataFrame, field: str, noun="cluster"):
    key = "statistics_composition"
    scale = st.selectbox("Composition scale", ["Percentage", "Count"], key=f"{key}:scale", persist_state="page")
    preview = st.container()
    with _toolbar():
        style = _settings(key, legend=True, values=True)
        colors = annotation_colors(field, counts.columns.to_series().astype(str))
        colors = group_color_settings(colors, field, scope=key)
        fig = _figure(composition_plot, counts, field, colors, percent=scale == "Percentage", style=style, noun=noun)
        _preview(preview, fig, key)
    st.caption("Each bar includes only samples with a recorded value for this field.")


@st.fragment
def _heatmap(detail: "AssociationDetail", field: str, noun="cluster"):
    key = "statistics_heatmap"
    metric = st.selectbox("Heatmap metric", METRICS, key=f"{key}:metric", persist_state="page")
    residual = metric == METRICS[0]
    preview = st.container()
    with _toolbar():
        mode = "residuals" if residual else "pairwise"
        rows = len(detail.counts.columns) if residual else len(detail.counts)
        style = _settings(f"{key}_{mode}", height=max(420, rows * 24 + 100), values=True,
                          palettes=tuple(DIVERGING) if residual else ("Blues", "Purples", "Greens", "Oranges"))
        _preview(preview, _figure(association_heatmap, detail, field, metric, style=style), key)
    if residual:
        st.caption("White marks the expected count. Negative values mean fewer samples than expected, "
                   "positive values mean more. These are descriptive residuals.")
    else:
        st.caption(f"Each {noun} pair appears once. NA marks an unavailable estimate. "
                   "BH adjustment uses all evaluable comparisons for this field.")


@st.fragment
def _distribution(labels, values, palette):
    key = "statistics_distribution"
    shape = st.selectbox("Distribution style", ["Violin and box", "Box"], key=f"{key}:shape", persist_state="page")
    preview = st.container()
    with _toolbar():
        style = _settings(key, markers=True)
        colors = group_color_settings(palette, labels.attrs.get("sample_annotation") or "Sample cluster", scope=key)
        fig = _figure(distribution_plot, labels, values, colors, style=style, violin=shape == "Violin and box")
        _preview(preview, fig, key)
    st.caption("Boxes show the median and interquartile range. Each dot represents one observed sample.")


def _page(total, length, name, key):
    if total <= length:
        return slice(None)
    start = st.selectbox(
        name, range(0, total, length), format_func=lambda i: f"{i + 1}–{min(i + length, total)} of {total}",
        key=f"{key}:page:{total}", persist_state="page",
    )
    return slice(start, start + length)


@st.fragment
def _differences(pairs, field, noun="cluster"):
    key = "statistics_differences"
    if pairs.empty:
        st.info(f"No {noun} pairs are available for this field.")
        return
    order = st.selectbox("Order comparisons", [f"{noun.capitalize()} pair", "BH-adjusted p", "Absolute effect"],
                         key=f"{key}:order", persist_state="page")
    if order == "BH-adjusted p":
        pairs = pairs.sort_values("BH p", kind="stable")
    elif order == "Absolute effect":
        pairs = pairs.sort_values("Effect size", key=abs, ascending=False, kind="stable")
    page = _page(len(pairs), 12, "Pairs to display and download", key)
    preview = st.container()
    with _toolbar():
        style = _settings(key, markers=True)
        color = group_color_settings({"Estimate": "#056EA8"}, "Effect", scope=key)["Estimate"]
        _preview(preview, _figure(differences_plot, pairs.iloc[page], field, style=style, point_color=color), key)
    st.caption(f"A positive effect means the first {noun} tends to have higher values. "
               "Lines show available 95% confidence intervals. BH p covers all evaluable pairs for this field.")


def render_association_plots(labels: pd.Series, values: pd.Series, detail: "AssociationDetail", palette: dict):
    """Use the analysis result once and rerun only the figure whose controls changed."""
    field = str(values.name)
    noun = "group" if labels.attrs.get("sample_annotation") else "cluster"
    left, right = panels(minimum=390)
    if not detail.counts.empty:
        with left:
            _composition(detail.counts, field, noun)
        with right:
            _heatmap(detail, field, noun)
    else:
        with left:
            _distribution(labels, values, palette)
        with right:
            _differences(detail.pairwise, field, noun)


@st.fragment
def render_annotation_overview(
    labels: pd.Series | None, features: pd.DataFrame | Callable[[], pd.DataFrame], palette: dict,
):
    """Postpone track alignment, palette lookup and figure generation until opened."""
    key = "statistics_annotations"
    with st.expander("Annotation overview", key=key, on_change="rerun") as panel:
        if not panel.open:
            return
        if callable(features):
            features = features()
        fields = [c for c in features if c != "Cluster" and 0 < features[c].nunique() <= 40]
        if not fields:
            st.info("No categorical annotations with at most 40 levels are available.")
            return
        track_key = f"{key}:tracks"
        previous = st.session_state.get(track_key)
        if previous and set(previous).isdisjoint(fields):
            st.session_state.pop(track_key)
        selected = st.multiselect("Annotation tracks", fields, default=fields[:4], max_selections=8,
                                  key=track_key, persist_state="page")
        if not selected:
            st.info("Select at least one annotation track.")
            return
        # Preserve sidebar order until real clusters provide a heatmap order.
        index = features.index if labels is None else labels.index
        page = _page(len(index), 1500, "Samples to display and download", key)
        tracks = features.reindex(index=index[page], columns=selected)
        colors = {}
        annotation = labels.attrs.get("sample_annotation") if labels is not None else None
        if labels is not None:
            cluster = labels.iloc[page]
            tracks.insert(0, annotation or "Cluster", cluster)
            colors[annotation or "Cluster"] = {group: palette[group] for group in cluster.unique()}
        colors.update({field: annotation_colors(field, features[field].dropna().astype(str)) for field in selected})
        left, right = panels(minimum=220)
        active = left.selectbox("Edit colors for", list(tracks), key=f"{key}:active")
        all_tracks = sum(map(len, colors.values())) <= 30
        legends = ([None] if all_tracks else []) + [k for k, v in colors.items() if len(v) <= 40]
        focus = right.selectbox("Show legend for", legends, format_func=lambda s: s or "All tracks",
                                key=f"{key}:legend_field")
        preview = st.container()
        with _toolbar():
            style = _settings(key, height=max(340, 40 * len(tracks.columns) + 180), legend=True)
            for field in colors:
                colors[field] = group_color_settings(colors[field], field, scope=key, show=field == active)
            _preview(preview, _figure(annotation_plot, tracks, colors, style=style, legend_field=focus), key)
        population = "selected" if labels is None else "grouped" if annotation else "clustered"
        st.caption(f"Each column represents one {population} sample. Hover over a cell to see its value. "
                   "Gray marks missing observations.")
