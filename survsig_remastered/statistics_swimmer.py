"""Observed follow-up for complete cases in the current cluster Cox analysis."""

import numpy as np
import streamlit as st

from .ssgsea_plots import annotation_colors, group_color_settings, panels
from .statistics_plots import _figure, _page, _preview, _settings, _toolbar
from .statistics_plots_figures import MISSING, PlotStyle, _plot, _text
from .statistics_session import _MISSING_LABELS

_KEY = "statistics_cox_swimmer"
_DEFAULT_STYLE = PlotStyle(height=650)


def _ordered_samples(samples, palette):
    rows = samples.loc[samples.Included, ["Sample", "Cluster", "Time", "Status"]].set_index("Sample")
    # Keep the application palette's order, even for numeric labels such as 2 and 10.
    order = {label: i for i, label in enumerate(palette)}
    return rows.sort_values(
        ["Cluster", "Time"], ascending=[True, False], kind="stable",
        key=lambda s: s.map(order) if s.name == "Cluster" else s,
    )


def _levels(values):
    values = values.astype("string").str.strip()
    return values.mask(values.str.casefold().isin(_MISSING_LABELS) | values.str.startswith("NA_"))


def _tracks(annotations, index, fields):
    aligned = annotations.reindex(index=index, columns=fields)
    for field in fields:
        aligned[field] = _levels(aligned[field])
    return aligned


def _track_plot(fig, y, tracks, colors, style):
    """Use a separate x domain and the same numeric y coordinates as the bars."""
    lookup = {MISSING: 0}
    codes = np.zeros(tracks.shape, dtype=np.uint16)
    names = []
    for i, (field, values) in enumerate(tracks.items()):
        names.append(_text(field))
        palette = colors[field]
        for color in palette.values():
            lookup.setdefault(color, len(lookup))
        codes[:, i] = values.map({k: lookup[v] for k, v in palette.items()}).fillna(0).to_numpy()
    scale = [[b / len(lookup), c] for c, code in lookup.items() for b in (code, code + 1)]
    start = 1 - len(tracks.columns) * .075
    fig.update_xaxes(domain=[0, start - .025])
    fig.update_layout(xaxis2={
        "domain": [start, 1], "anchor": "y", "type": "category", "showgrid": False, "automargin": True,
        "tickmode": "array", "tickvals": list(range(len(names))), "tickangle": -35,
        "ticktext": [_text(s if len(s) <= 11 else s[:10] + "…") for s in tracks],
    })
    fig.add_heatmap(
        x=names, xaxis="x2", y=y, z=codes, colorscale=scale, showscale=False,
        zmin=-.5, zmax=len(lookup) - .5, xgap=3, ygap=2,
        text=tracks.fillna("Missing").map(_text).to_numpy(),
        customdata=np.repeat(np.array(list(map(_text, tracks.index)))[:, None], len(names), axis=1),
        hovertemplate="<b>%{customdata}</b><br>%{x} · %{text}<extra></extra>",
    )
    if style.legend == "Hidden":
        return
    for field, values in tracks.items():
        present = set(values.dropna())
        for level, color in colors[field].items():
            if level in present:
                fig.add_scatter(
                    x=[None], y=[None], mode="markers", marker={"color": color, "symbol": "square", "size": 11},
                    legendgroup=_text(field), legendgrouptitle_text=_text(field), name=_text(level),
                    hoverinfo="skip", showlegend=True,
                )
    if tracks.isna().any().any():
        fig.add_scatter(x=[None], y=[None], mode="markers", name="Missing", showlegend=True, hoverinfo="skip",
                        marker={"color": MISSING, "symbol": "square", "size": 11})


def swimmer_plot(rows, tracks, colors, max_time, *, style=_DEFAULT_STYLE):
    """One bar and endpoint per sample. Keep the time scale fixed across pages."""
    fig = _plot("Sample follow-up", f"n = {len(rows)}", style)
    fig.update_layout(margin_t=90)
    y = np.arange(len(rows))
    stops = np.flatnonzero(rows.Cluster.ne(rows.Cluster.shift()).fillna(True))
    ends = np.r_[stops[1:], len(rows)]
    positions = (stops + ends - 1) / 2
    groups = [_text(g) for g in rows.Cluster.iloc[stops]]
    bar_colors = [colors["Cluster"][group] for group in rows.Cluster]
    samples = list(map(_text, rows.index))
    statuses = np.where(rows.Status.eq(1), "Event", "Censored")
    hover = "<b>%{text}</b> · %{customdata[0]}<br>%{x:.5g} months · %{customdata[1]}<extra></extra>"
    details = list(zip(map(_text, rows.Cluster), statuses, strict=True))
    # Avoid an oversized bar on a short final page.
    thickness = min(.52, 10 * len(rows) / max(100, style.height - 200))
    fig.add_bar(
        x=rows.Time, y=y, orientation="h", width=thickness, marker_color=bar_colors, opacity=.55,
        text=samples, textposition="none", customdata=details, hovertemplate=hover, showlegend=False,
    )
    for event, label in ((True, "Event"), (False, "Censored")):
        ix = np.flatnonzero(statuses == label)
        if not len(ix):
            continue
        shade = [bar_colors[i] for i in ix]
        # A white centre covers the bar underneath, including at a time of zero.
        border = {"color": style.color, "width": style.width} if event else {
            "color": shade, "width": max(1.6, style.width),
        }
        fig.add_scatter(
            x=rows.Time.iloc[ix], y=ix, mode="markers", name=label, showlegend=False,
            text=[samples[i] for i in ix], customdata=[details[i] for i in ix], hovertemplate=hover,
            marker={"size": style.marker or 9, "line": border, "color": shade if event else "white",
                    "opacity": style.opacity},
        )
        if style.legend != "Hidden":
            fig.add_scatter(
                x=[None], y=[None], mode="markers", name=label, legendgroup="Status", showlegend=True,
                marker={"color": "#163752", "size": 10, "symbol": "circle" if event else "circle-open",
                        "line_width": 1.6}, hoverinfo="skip",
            )
    fig.update_layout(shapes=[
        {"type": "line", "xref": "x domain", "yref": "y", "x0": 0, "x1": 1, "y0": stop - .5, "y1": stop - .5,
         "line": {"color": "#D7E3ED", "width": 1}, "layer": "below"} for stop in stops[1:]
    ])
    limit = max_time if max_time > 0 else 1.
    fig.update_xaxes(title="Follow-up (months)", range=[-.025 * limit, 1.04 * limit], showgrid=True,
                     gridcolor="#E2E9F2", zeroline=True, zerolinecolor="#B7C7DA")
    fig.update_yaxes(tickvals=positions, ticktext=[f"<b>{g}</b>" for g in groups], range=[len(rows) - .5, -.5],
                     showgrid=False, zeroline=False)
    if not tracks.empty:
        _track_plot(fig, y, tracks, colors, style)
    # Leave space for the month axis and angled track labels on compact panels.
    bottom = min(.45, 90 / max(200, style.height - 200))
    fig.update_layout(legend={
        "itemclick": False, "itemdoubleclick": False, "traceorder": "grouped", "tracegroupgap": 8,
        "y": -bottom if style.legend == "Below" else 1,
    })
    return fig


@st.fragment
def _sample_view(rows, annotations, palette, levels, annotation=None):
    options = list(rows.Cluster.unique())
    clusters, columns, length = panels(3, minimum=210)
    noun = "group" if annotation else "cluster"
    selected = clusters.multiselect(f"Show {noun}s", options, placeholder=f"All {noun}s",
                                    key=f"{_KEY}:clusters", persist_state="page")
    chosen = columns.multiselect("Annotation tracks", list(levels), max_selections=3, placeholder="None",
                                 key=f"{_KEY}:tracks", persist_state="page",
                                 help="Choose up to three categorical annotations with at most 12 levels each.")
    limit = length.selectbox("Samples per page", [12, 25, 50], index=1,
                             key=f"{_KEY}:length", persist_state="page")
    if selected:
        rows = rows[rows.Cluster.isin(selected)]
    if rows.empty:
        st.info(f"No complete cases match these {noun}s.")
        return
    page = _page(len(rows), limit, "Samples to display and download", f"{_KEY}:{limit}")
    displayed = rows.iloc[page]
    tracks = _tracks(annotations, displayed.index, chosen)
    colors = {"Cluster": {group: palette[group] for group in displayed.Cluster.unique()}}
    for field in chosen:
        colors[field] = annotation_colors(field, levels[field])
    active = st.selectbox("Edit colors for", list(colors), key=f"{_KEY}:active",
                          format_func=lambda f: annotation if f == "Cluster" and annotation else f) if chosen else "Cluster"
    preview = st.container()
    with _toolbar():
        style = _settings(f"{_KEY}:{limit}", height=max(520, 200 + limit * 18), markers=True, legend=True)
        for field, mapping in colors.items():
            colors[field] = group_color_settings(mapping, field, scope=_KEY, show=field == active)
        fig = _figure(swimmer_plot, displayed, tracks, colors, float(rows.Time.max()), style=style)
        _preview(preview, fig, _KEY)
    st.caption(f"Showing {len(displayed):,} of {len(rows):,} selected complete cases. "
               f"One line per sample, longest follow-up first within each {noun}. "
               "Filled circles mark events and open circles mark censoring. "
               "Filters and downloads apply to this view only." +
               (" Gray annotation cells indicate missing values." if chosen else ""))


@st.fragment
def render_swimmer(samples, annotations, palette, *, annotation=None):
    with st.expander("Follow-up by sample · Swimmer plot", expanded=True, key=_KEY, on_change="rerun") as panel:
        if not panel.open:
            return
        rows = _ordered_samples(samples, palette)
        if rows.empty:
            st.info("No complete cases are available for this model.")
            return
        # Sorting and scanning full columns happen only on open. The inner fragment
        # works from a single page and the same small color maps on every page.
        levels = {}
        for field in annotations:
            if field == "Cluster":
                continue
            observed = _levels(annotations[field].drop_duplicates()).dropna().drop_duplicates()
            if 0 < len(observed) <= 12:
                levels[field] = observed
        _sample_view(rows, annotations, palette, levels, annotation)
