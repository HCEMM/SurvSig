"""Paired Ontology plots with session-local styling and on-demand exports."""

from dataclasses import asdict
from functools import partial

import pandas as pd
import streamlit as st
from plotly import colors

from .cluster_colors import cluster_palette
from .ontology_figures import (
    GROUP_SCALES,
    PAGE_SIZE,
    POSITIONS,
    SCALES,
    BarStyle,
    PlotStyle,
    bar_colors,
    barplot,
    dotplot,
    plot_page,
)
from .plot_download import plot_settings, render_plot_downloads

_COLUMNS = ("Cluster", "Ontology", "ID", "Description", "Count", "n", "M", "N",
            "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "passes_filters")


def select_terms(table, *, clusters: tuple[str, ...], top: int, order: str) -> tuple[str, ...]:
    """Take the top hits by significance before ordering the union for display."""
    if table.empty:
        return ()
    keep = table["passes_filters"]
    if clusters:
        keep = keep & table.Cluster.isin(clusters)
    hits = table.loc[keep, ["Cluster", "ID", "p.adjust", "pvalue", "GeneRatio", "BgRatio", "qvalue", "Count"]]
    hits = hits.sort_values(["p.adjust", "pvalue", "ID"])
    if clusters:
        selected = hits.groupby("Cluster", sort=False).head(top)
        # Compare the strongest passing value per term across all visible groups.
        hits = hits[hits.ID.isin(selected.ID)]
    else:
        hits = hits.head(top)
    ascending = order in ("pvalue", "p.adjust", "qvalue")
    return tuple(hits.sort_values(order, ascending=ascending, kind="stable").ID.unique())


def _palette_preview(style, clusters, defaults):
    if clusters:
        swatches = bar_colors(clusters, defaults, style)
        stops = [f"{color} {i / len(swatches):.2%} {(i + 1) / len(swatches):.2%}"
                 for i, color in enumerate(swatches)]
    else:
        stops = [color for _, color in colors.get_colorscale(style.palette)]
        if style.reverse:
            stops.reverse()
    gradient = ", ".join(stops)
    st.html(f'<div style="background:linear-gradient(to right,{gradient});height:12px;border-radius:4px"></div>')


def _settings(key, *, bars=False, clusters=(), palette=None, gene_sets=False):
    categorical = bars and bool(clusters)
    defaults = BarStyle(palette=GROUP_SCALES[0] if categorical else SCALES[0]) if bars else PlotStyle()
    if gene_sets:
        defaults = PlotStyle(title="Enriched Gene Sets")
    values = asdict(defaults)
    with plot_settings(f"{key}:settings"):
        values["title"] = st.text_input("Plot title", defaults.title, key=f"{key}:title", persist_state="page")
        values["palette"] = st.selectbox("Color palette", GROUP_SCALES if categorical else SCALES,
                                         key=f"{key}:palette", persist_state="page")
        values["reverse"] = st.toggle("Reverse palette", key=f"{key}:reverse", persist_state="page")
        style = type(defaults)(**values)
        _palette_preview(style, clusters if categorical else (), palette)
        values["legend"] = st.selectbox("Legend position", POSITIONS, key=f"{key}:legend",
                                         persist_state="page")
        if bars:
            values["count"] = st.selectbox("Count position", ("Outside", "Inside", "Hidden"),
                                            key=f"{key}:count", persist_state="page")
            values["thickness"] = st.slider("Bar thickness", .3, 1., defaults.thickness, .05,
                                            key=f"{key}:thickness", persist_state="page")
        else:
            values["count"] = st.selectbox("Count position", POSITIONS, index=1, key=f"{key}:count",
                                            persist_state="page")
            values["scale"] = st.number_input("Relative marker size", .5, 2., defaults.scale, .1,
                                              key=f"{key}:scale", persist_state="page")
        values["width"] = st.number_input("Border width (px)", .5 if categorical else 0., 4., defaults.width, .1,
                                          key=f"{key}:width", persist_state="page")
        if not categorical:
            values["color"] = st.color_picker("Border color", defaults.color, key=f"{key}:color",
                                               persist_state="page")
        values["labels"] = st.number_input("Label size (px)", 10, 22, defaults.labels, key=f"{key}:labels",
                                           persist_state="page")
        reset = {f"{key}:{field}": value for field, value in asdict(defaults).items()}
        st.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                  key=f"{key}:reset", on_click=st.session_state.update, args=(reset,))
    return type(defaults)(**values)


def _group_colors(key, defaults):
    # Local edits follow changes to the Clustering defaults without mutating them.
    fields = {group: f"{key}:group:{group!r}:{color}" for group, color in defaults.items()}
    with st.expander("Group coloring"):
        st.caption("Label and bar colors start with the Clustering palette. Choose Group colors on the bar plot to use these colors.")
        groups = list(fields)
        if len(groups) > 8:
            groups = [st.selectbox("Group", groups, key=f"{key}:group", persist_state="page")]
        columns = st.columns(min(len(groups), 4))
        for i, group in enumerate(groups):
            columns[i % len(columns)].color_picker(group, defaults[group], key=fields[group], persist_state="page")
        reset = {field: defaults[group] for group, field in fields.items()}
        st.button("Reset group colors", icon=":material/restart_alt:", type="tertiary",
                  key=f"{key}:reset_groups", on_click=st.session_state.update, args=(reset,))
    return {group: st.session_state.get(field, defaults[group]) for group, field in fields.items()}


def _draw(preview, controls, fig, key, suffix, width):
    preview.plotly_chart(fig, key=f"{key}:plot", theme=None, width="stretch",
                         config={"displaylogo": False, "scrollZoom": False, "displayModeBar": "hover"})
    with controls:
        render_plot_downloads(
            {f"Download {fmt.upper()}": f"{key}{suffix}.{fmt}" for fmt in ("png", "pdf")},
            key=key, render_on_download={
                f"Download {fmt.upper()}": partial(fig.to_image, format=fmt, width=width,
                                                   height=fig.layout.height, scale=2 if fmt == "png" else 1)
                for fmt in ("png", "pdf")
            },
        )


@st.fragment
def _show_plot(table, ids, clusters, method, key):
    page, suffix = 0, ""
    if len(ids) > PAGE_SIZE:
        pages = range((len(ids) + PAGE_SIZE - 1) // PAGE_SIZE)
        if st.session_state.get(f"{key}:page", 0) not in pages:
            st.session_state.pop(f"{key}:page", None)
        page = st.selectbox(
            "Plot page", pages, key=f"{key}:page", width=250,
            format_func=lambda i: f"Terms {i * PAGE_SIZE + 1}–{min((i + 1) * PAGE_SIZE, len(ids))} of {len(ids)}",
        )
        suffix = f"_page_{page + 1}"
        st.caption("Both plots show the same page. Size, count and color scales stay fixed across pages.")
    grid = st.grid(2, min_column_width=364, vertical_alignment="top")
    left, right = grid.cell(), grid.cell()
    bar_key = f"{key}_bar"
    left_preview = left.container(key=f"ontology-chart-{key}")
    left_controls = left.container(horizontal=True, vertical_alignment="center")
    right_preview = right.container(key=f"ontology-chart-{bar_key}")
    right_controls = right.container(horizontal=True, vertical_alignment="center")
    palette = {}
    if clusters:
        defaults = table.attrs.get("cluster_palette") or cluster_palette(pd.Series(clusters), axis="gene")
        palette = _group_colors(key, {label: defaults[label] for label in clusters})
    with left_controls:
        dots = _settings(key, gene_sets=table.Ontology.iat[0] in ("MEDICUS", "CUSTOM"))
    with right_controls:
        bars = _settings(bar_key, bars=True, clusters=clusters, palette=palette)
    layout = plot_page(table, ids, clusters, page, dots=dots, bars=bars)
    options = {"ids": ids, "clusters": clusters, "method": method, "page": page,
               "palette": palette, "layout": layout}
    _draw(left_preview, left_controls, dotplot(table, style=dots, **options),
          key, suffix, max(1200, 550 + 64 * len(clusters)))
    _draw(right_preview, right_controls, barplot(table, style=bars, **options),
          bar_key, suffix, 1200)


def render_plots(table, *, ids: tuple[str, ...], clusters: tuple[str, ...], method: str, key: str) -> None:
    """Pass the same compact set of rows to the dot plot and its companion count chart."""
    if ids:
        _show_plot(table.loc[table.ID.isin(ids), list(_COLUMNS)], ids, clusters, method, key)
