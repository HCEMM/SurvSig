"""Shared ssGSEA and gene expression plots with on-demand image exports."""

from dataclasses import replace
from functools import partial

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.colors import qualitative

from .cluster_colors import cluster_palette
from .heatmap_annotation_presets import CATEGORY_COLORS, DEFAULT_CATEGORY_COLORS
from .large_data import use_static, use_webgl
from .large_plots import DensePlot, density, render_image, show_preview
from .plot_download import plot_settings, render_plot_downloads
from .scatter_settings import marker_traces


def annotation_colors(field: str, values: pd.Series) -> dict[str, str]:
    known = CATEGORY_COLORS.get(field, {})
    palette = {}
    for i, label in enumerate(sorted(values.unique())):
        color = DEFAULT_CATEGORY_COLORS[i % len(DEFAULT_CATEGORY_COLORS)]
        if label.lower() in ("nan", "unknown", "missing", "[not available]"):
            color = "#A9A9AB"
        key = f"heatmap_annotation_color:{field!r}:{label!r}"
        palette[label] = st.session_state.get(key, known.get(label, color))
    return palette


def _figure(y_label="Normalized enrichment score (NES)") -> go.Figure:
    fig = go.Figure()
    fig.update_layout(
        template="plotly_white", height=410, font={"family": "Arial", "size": 14, "color": "#263852"},
        margin={"l": 12, "r": 16, "b": 14, "t": 36}, legend={"orientation": "h", "y": -0.24, "yanchor": "top"},
        yaxis_title=y_label, hoverlabel={"namelength": -1},
    )
    fig.update_yaxes(gridcolor="#E2E9F2", zerolinecolor="#B7C7DA", automargin=True)
    fig.update_xaxes(automargin=True, showgrid=False, zeroline=False)
    return fig


def distribution_plot(scores: pd.DataFrame, labels=None, palette=None) -> go.Figure | DensePlot:
    """Draw one violin and box per set, keeping the points aligned by sample ID."""
    scheme = qualitative.Set1 if scores.shape[1] <= 9 else qualitative.Light24
    names = list(scores)
    if use_static(scores.size):
        sets = tuple((name, scheme[i % len(scheme)]) for i, name in enumerate(names))
        groups = ()
        if labels is not None:
            aligned = labels.reindex(scores.index)
            groups = tuple((name, palette[name], rows)
                           for name, rows in aligned.groupby(aligned, sort=False).indices.items())
        return DensePlot("scores", scores.to_numpy(dtype=float, copy=True),
                         "Normalized enrichment score (NES)", groups, sets=sets)
    fig = _figure()
    webgl = use_webgl(scores.size)
    points = go.Scattergl if webgl else go.Scatter
    stride = max(1, (len(names) + 23) // 24)
    size = 6 if len(scores) > 250 else 8
    if webgl:
        size = 3 if len(scores) > 2500 or stride > 1 else 4
    for position, name in enumerate(names):
        color = scheme[position % len(scheme)]
        # A single x0 locates the whole violin. The individual points retain their jittered x.
        axis = {"x0": position} if webgl else {"x": np.full(len(scores), position)}
        fig.add_trace(go.Violin(
            name=name, **axis, y=scores[name], points=False,
            line_color=color, width=0.76, spanmode="hard", box_visible=True, opacity=0.62,
            hoverinfo="skip", showlegend=False,
        ))
    # A stable horizontal offset keeps a sample in place when its color changes.
    offsets = np.random.default_rng(42).uniform(-0.15, 0.15, len(scores))
    if labels is not None:
        labels = labels.reindex(scores.index)
    for i, name in enumerate(names if labels is None else dict.fromkeys(labels)):
        if labels is None:
            x, y, ids, color = i + offsets, scores[name], scores.index, scheme[i % len(scheme)]
        else:
            mask = labels.eq(name).to_numpy(dtype=bool)
            x = (np.arange(len(names))[:, None] + offsets[mask]).ravel()
            y = scores.loc[mask].to_numpy().T.ravel()
            ids = np.tile(scores.index[mask], len(names))
            color = palette[name]
        # A color legend can replace set names with group names. Keep the hidden
        # tick labels available by hovering over each point in wide figures.
        sets = np.repeat(np.asarray(names, dtype=object), mask.sum()) if labels is not None and stride > 1 else None
        set_label = "%{customdata}<br>" if sets is not None else ""
        fig.add_trace(points(
            name=name, x=x, y=y, text=ids, mode="markers", showlegend=labels is not None,
            marker={"size": size, "opacity": 0.8, "color": color,
                    "line": {"width": 0.6, "color": "#ffffff"}},
            customdata=sets, hovertemplate=set_label + "%{text}<br>NES %{y:.5g}<extra>%{fullData.name}</extra>",
        ))
    fig.update_xaxes(tickmode="array", tickvals=list(range(0, len(names), stride)), ticktext=names[::stride],
                     range=[-0.55, len(names) - 0.45])
    return fig


def square_axes(fig, x_range, y_range):
    """Keep the data area square at any panel width, with independent axis units."""
    fig.update_xaxes(range=x_range, constrain="domain")
    fig.update_yaxes(range=y_range, constrain="domain", scaleanchor="x",
                     scaleratio=np.ptp(x_range) / np.ptp(y_range))


def export_profile(figure, fmt):
    """Leave equal space for axis labels and legend outside the square data area."""
    if isinstance(figure, DensePlot):
        return render_image(figure, fmt)
    export = go.Figure(figure)
    export.update_layout(margin={"l": 90, "r": 36, "t": 18, "b": 108})
    return export.to_image(format=fmt, width=800, height=800, scale=2 if fmt == "png" else 1)


def _measurement(profile):
    return "Expression" if "Expression" in profile else "NES"


def profile_plot(profile, thresholds, colors, exclude, *, elbow=False) -> go.Figure | DensePlot:
    unit = _measurement(profile)
    ordered = profile.sort_values(unit, kind="stable")
    fig = _profile_points(ordered, np.arange(1, len(ordered) + 1), colors, exclude, jitter=False)
    points = ()
    if elbow:
        # Ring the first sample in the higher interval while preserving the original hover and group.
        ranks = ordered[unit].to_numpy().searchsorted(thresholds, side="left") + 1
        points = tuple(zip(ranks.tolist(), thresholds, strict=True))
    if isinstance(fig, DensePlot):
        return replace(fig, thresholds=tuple(thresholds), x_label=f"Samples ordered by {unit}", elbow_points=points)
    for threshold in thresholds:
        fig.add_hline(y=threshold, line_color="#42566E", line_dash="dash", line_width=1.5,
                      layer="below" if elbow else "above")
    if points:
        trace = go.Scattergl if use_webgl(len(ordered)) else go.Scatter
        fig.add_trace(trace(
            x=ranks, y=thresholds, name="Elbow", mode="markers", showlegend=False, hoverinfo="skip",
            marker={"symbol": "circle-open", "color": "#163A5F", "size": fig.data[0].marker.size + 8,
                    "line": {"width": 2.5}},
        ))
    fig.update_xaxes(title=f"Samples ordered by {unit}")
    return fig


def _violin_offsets(profile: pd.DataFrame) -> np.ndarray:
    """Spread adjacent scores within one density envelope for all groups."""
    n = len(profile)
    values = profile[_measurement(profile)].to_numpy()
    order = np.lexsort((profile.index.astype(str), values))
    # A golden-ratio step separates adjacent points, including exact ties.
    phase = (np.arange(n) - (n - 1) / 2) * ((np.sqrt(5) - 1) / 2)
    offsets = np.empty(n)
    offsets[order] = (phase + 0.5) % 1 - 0.5
    span = np.ptp(values)
    if span == 0:
        return offsets

    # Match Plotly's violin bandwidth and quartiles. A binned Gaussian KDE
    # avoids building a sample-by-sample distance matrix.
    grid, position, curve = density(values, order)
    width = np.interp(position, grid, curve)
    return offsets * (width / width.max())


def jitter_plot(profile, thresholds, colors, exclude) -> go.Figure | DensePlot:
    """Show the applied distribution as a single overlaid strip."""
    fig = _profile_points(profile, _violin_offsets(profile), colors, exclude, jitter=True)
    if isinstance(fig, DensePlot):
        return replace(fig, thresholds=tuple(thresholds))
    line_colors = ("green", "red") if len(thresholds) == 2 else ("red",)
    for threshold, color in zip(thresholds, line_colors, strict=True):
        fig.add_hline(y=threshold, line_color=color, line_dash="dash", line_width=2)
    fig.update_xaxes(visible=False)
    fig.update_layout(legend_traceorder="reversed", legend_title_text="Group")
    return fig


def _profile_points(profile, x, colors, exclude, *, jitter) -> go.Figure | DensePlot:
    """Use the assigned clusters, including any ties and excluded samples."""
    unit = _measurement(profile)
    low, high = profile[unit].min(), profile[unit].max()
    n = len(profile)
    padding = (high - low) * .08 if high > low else max(abs(low) * .08, .5)
    inset = max(.5, (n - 1) * .08)
    x_range = [-.7, .7] if jitter else [1 - inset, n + inset]
    if use_static(n):
        members = profile.groupby("Cluster", sort=False).indices
        groups = tuple((name, color, members[name]) for name, color in colors.items() if name in members)
        return DensePlot("jitter" if jitter else "ordered", profile[unit].to_numpy(dtype=float, copy=True),
                         "Normalized enrichment score (NES)" if unit == "NES" else unit, groups, x=x,
                         limits=(x_range, (low-padding, high+padding)), excluded=exclude,
                         width=.5 if jitter else 0., color="#000000")
    fig = _figure() if unit == "NES" else _figure(unit)
    square_axes(fig, x_range, [low - padding, high + padding])
    fig.update_layout(
        height=570, margin={"l": 72, "r": 16, "t": 18, "b": 108},
        legend={"x": .5, "xanchor": "center", "yref": "container", "y": .015, "yanchor": "bottom"},
    )
    size = 7 if n > 150 else 10
    points = go.Scattergl if use_webgl(n) else go.Scatter
    if jitter:
        size = 10 if n > 500 else 12.5 if n > 150 else 15
    for group, color in colors.items():
        subset = profile.Cluster.eq(group)
        if not subset.any():
            continue
        omitted = exclude and group == "Intermediate"
        status = "excluded" if omitted else "included"
        details = None
        if "Included" in profile and "Exclusion" in profile:
            details = np.where(profile.loc[subset, "Included"], "included", profile.loc[subset, "Exclusion"])
            status = "%{customdata}"
        fig.add_trace(points(
            x=x[subset], y=profile.loc[subset, unit], text=profile.index[subset], customdata=details,
            name=f"{group} (excluded)" if omitted else group, mode="markers",
            marker={"color": color, "size": size, "line": {"color": "black", "width": 1} if jitter else None,
                        "symbol": "circle-open" if omitted else "circle"},
            hovertemplate=f"%{{text}}<br>{unit} %{{y:.6g}}<br>{group} · {status}<extra></extra>",
        ))
    return fig


def scan_plot(table: pd.DataFrame, *, unit="NES") -> go.Figure:
    """Display the applied tests without recomputing them or changing exported zeros."""
    fig = _figure("p-value")
    grid = table["Threshold_Percentage"]
    details = table.reindex(columns=["Threshold_Value", "P_Value", "P_Value_FDR"]).to_numpy(dtype=float)
    hover = ("Percentile %{x}%<br>" + unit + " cutoff %{customdata[0]:.6g}<br>"
             "Raw p %{customdata[1]:.5g}<br>BH-adjusted p %{customdata[2]:.5g}<extra></extra>")
    values = details[:, 1:]
    # One decade below the smallest positive p or the reference, whichever is lower.
    floor = max(float(values[values > 0].min(initial=0.05)) / 10, np.nextafter(0., 1.))
    display = np.where(values == 0, floor, values)
    size = 5 if len(table) >= 50 else 10
    for i, (label, color) in enumerate((("Raw log-rank p", "blue"), ("BH-adjusted p", "red"))):
        fig.add_trace(go.Scatter(
            x=grid, y=display[:, i], mode="lines+markers", name=label,
            line_color=color, marker={"size": size, "line": {"width": 0.7, "color": "black"}},
            customdata=details, hovertemplate=hover,
        ))
    for left, right in ((0, grid.min()), (grid.max(), 100)):
        fig.add_vrect(x0=left, x1=right, fillcolor="lightgrey", opacity=0.5, layer="below", line_width=0)
    fig.add_hline(y=0.05, line_color="#526178", line_dash="dash", line_width=1.5)
    fig.update_xaxes(title="Percentile", range=[0, 100], ticksuffix="%")
    # Keep the 0.05 reference inside the frame even when every p is larger.
    # Explicit labels avoid Plotly's ambiguous single-digit log subdivisions.
    depth = -np.log10(display.min(initial=0.05))
    fig.update_yaxes(type="log", range=[-1.07 * depth, 0.07 * depth])
    if depth <= 3:
        ticks = [1, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001]
        fig.update_yaxes(tickvals=ticks, ticktext=[str(v) for v in ticks])
    else:
        fig.update_yaxes(dtick=np.ceil(depth / 6), exponentformat="power")
        fig.add_annotation(text="0.05", showarrow=False, xref="paper", x=0.01, xanchor="left",
                           y=np.log10(0.05), yanchor="bottom", font_size=12)
    summary = []
    if "Threshold_Value" in table:
        best = int(table.P_Value.argmin())
        percentile = grid.iloc[best]
        cutoff, raw, adjusted = details[best]
        fig.add_trace(go.Scatter(
            x=[percentile], y=[display[best, 0]], mode="markers", showlegend=False,
            marker={"color": "yellow", "size": size + 6, "line": {"color": "black", "width": 2}},
            customdata=details[[best]], hovertemplate=hover,
        ))
        summary.extend([f"<b>Minimum at {percentile:g}%</b> · {unit} {cutoff:.6g}",
                        f"Raw p {raw:.5g} · BH-adjusted p {adjusted:.5g}"])
    if (values == 0).any():
        summary.append(f"Numerical zeros shown at {floor:.4g}")
    if summary:
        fig.update_layout(height=460, margin_t=42 + 19 * len(summary))
        fig.add_annotation(text="<br>".join(summary), showarrow=False, xref="paper", yref="paper",
                           x=0.5, y=1, yanchor="bottom", yshift=10)
    return fig


def panels(count=2, *, minimum=340, alignment="top"):
    """Stack plots when a sidebar or a small screen leaves too little room."""
    grid = st.grid(count, min_column_width=minimum, vertical_alignment=alignment)
    return [grid.cell() for _ in range(count)]


def sample_track(samples, ids):
    """Align the applied labels and exclude unassigned samples from group tests."""
    if samples is None or "Cluster" not in samples:
        return None
    labels = samples["Cluster"].reindex(ids)
    if annotation := samples.attrs.get("sample_annotation"):
        from .sample_grouping import MISSING_GROUP

        return labels.mask(labels.eq(MISSING_GROUP)).rename(annotation)
    return labels.rename("Sample cluster")


def sample_tracks(annotations, samples, ids):
    """Offer the active grouping once, using its measured name for annotation splits."""
    tracks = annotations.reindex(ids)
    labels = sample_track(samples, ids)
    if labels is not None:
        if annotation := samples.attrs.get("sample_annotation"):
            tracks.attrs["sample_annotation"] = annotation
        tracks[labels.name] = labels
    return tracks


def follow_annotation(key, tracks):
    """Follow a changed sidebar split once, respecting later choices in each view."""
    previous_key = f"_{key}:annotation"
    previous = st.session_state.get(previous_key)
    field = tracks.attrs.get("sample_annotation")
    if previous != field:
        if field or st.session_state.get(key) == previous:
            st.session_state.pop(key, None)
        st.session_state[previous_key] = field
    return field


def group_labels(values: pd.Series) -> pd.Series:
    """Keep missing annotations visible without treating them as tested groups."""
    labels = values.astype("string").str.strip()
    missing = (
        "", "NA", "nan", "NaN", "Missing", "unknown", "NA_UICC", "NA_EC", "NA_Sex",
        "NA_Smoke", "NA_Smoker", "NA_Race", "NA_Smoking", "NA_Mol_ST", "[Not Available]",
        "[Unknown]", "[Not Evaluated]", "[Not Applicable]", "[Discrepancy]",
    )
    return labels.mask(labels.isin(missing))


def group_palette(field: str, values: pd.Series) -> dict[str, str]:
    # A missing category must not shift the assigned colors of the other levels.
    known = values.dropna()
    if field == "Sample cluster" or field == values.attrs.get("sample_annotation"):
        palette = cluster_palette(known, axis="sample")
    else:
        palette = annotation_colors(field, known)
    palette["Missing"] = "#A9A9AB"
    return palette


def _styled_points(figure, key, *, size=0., width=None, color=None):
    """Keep the original fragment input intact for subsequent edits and resets."""
    if not size and width is None and color is None:
        return figure
    if isinstance(figure, DensePlot):
        return replace(figure, size=size, width=figure.width if width is None else width,
                       color=color or figure.color)
    styled = go.Figure(figure)
    for trace in marker_traces(styled):
        marker = trace.marker
        if key == "profile" and trace.name == "Elbow":
            if size:
                marker.size = size + 8
            continue
        if size:
            # Keep the yellow minimum larger than the raw and adjusted p markers.
            extra = marker.size - figure.data[0].marker.size if key == "threshold_scan" else 0
            marker.size = size + extra
        if width is not None:
            marker.line.width = width
        if color is not None:
            marker.line.color = color
            # Plotly strokes hollow symbols with the marker color itself.
            if marker.symbol == "circle-open":
                marker.color = color
    return styled


def group_color_settings(palette, field=None, *, show=True, scope="ssgsea"):
    """Use one palette across related plots, keeping the Clustering defaults intact."""
    keys = {}
    for name, color in palette.items():
        if name == "Missing":
            continue
        if field is None:
            keys[name] = f"{scope}_surv_color_{name}"
        elif field == "Monochrome":
            keys[name] = f"{scope}_compare_color"
        else:
            # Follow Clustering if its source color changes.
            keys[name] = f"{scope}_color:{field!r}:{name!r}:{color}"
    if show and keys:
        with st.popover("Group colors", icon=":material/palette:", key=f"{scope}_group_colors:{field}"):
            names = list(keys)
            if len(names) > 8:
                names = [st.selectbox("Group", names, key=f"{scope}_color_select:{field}", persist_state="page")]
            for name in names:
                label = "Point color" if field == "Monochrome" else name
                st.color_picker(label, palette[name], key=keys[name], persist_state="page")
            defaults = {key: palette[name] for name, key in keys.items()}
            st.button("Reset group colors", icon=":material/restart_alt:", type="tertiary",
                      key=f"{scope}_color_reset:{field}", on_click=st.session_state.update, args=(defaults,))
    return {**palette, **{name: st.session_state.get(key, palette[name]) for name, key in keys.items()}}


def _marker_settings(figure, key, *, scope="ssgsea"):
    if isinstance(figure, DensePlot):
        default_width, default_color = figure.width, figure.color
        sizes = [figure.automatic_size]
    else:
        points = list(marker_traces(figure))
        if not points:
            return figure
        line = points[0].marker.line
        default_width = float(line.width or 0)
        default_color = "#000000" if line.color in (None, "black") else line.color
        ordinary = points[:1] if key in ("profile", "threshold_scan") else points
        sizes = sorted({t.marker.size for t in ordinary})
    automatic = " or ".join(f"{size:g}" for size in sizes)
    size_key = f"{scope}_marker_size:{key}"
    width_key = f"{scope}_border_width:{key}"
    color_key = f"{scope}_border_color:{key}"
    defaults = {size_key: 0., width_key: default_width, color_key: default_color}
    with plot_settings(f"{scope}_plot_settings:{key}"):
        size = st.number_input("Marker size (px)", 0., 50., 0., .5, format="%.1f",
                               key=size_key, persist_state="page")
        st.caption(f"Size 0 uses automatic sizing ({automatic} px).")
        width = st.number_input("Border width (px)", 0., 8., default_width, .1, format="%.1f",
                                key=width_key, persist_state="page")
        color = st.color_picker("Border color", default_color, key=color_key, persist_state="page")
        if not width:
            st.caption("Increase border width to show the outline on filled markers.")
        st.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                  key=f"{scope}_marker_reset:{key}", on_click=st.session_state.update, args=(defaults,))
    return _styled_points(figure, key, size=size, width=width if width != default_width else None,
                          color=color if color.lower() != default_color.lower() else None)


@st.fragment
def show_plot(figure, key: str, *, exporter=None, scope="ssgsea") -> None:
    """Marker edits update just this preview and its two lazy image downloads."""
    preview = st.container()
    with st.container(horizontal=True, vertical_alignment="center"):
        figure = _marker_settings(figure, key, scope=scope)
        if isinstance(figure, DensePlot):
            exporter = render_image
        render_plot_downloads(
            {f"Download {fmt.upper()}": f"{scope}_{key}.{fmt}" for fmt in ("png", "pdf")},
            key=f"{scope}_{key}",
            render_on_download={
                f"Download {fmt.upper()}": (
                    partial(exporter, figure, fmt) if exporter is not None else
                    partial(figure.to_image, format=fmt, width=1000, height=520, scale=2 if fmt == "png" else 1)
                )
                for fmt in ("png", "pdf")
            },
        )
    if isinstance(figure, DensePlot):
        show_preview(preview, figure)
        return
    preview.plotly_chart(figure, key=f"{scope}_plot_{key}", theme=None, width="stretch",
                         config={"displaylogo": False, "scrollZoom": False, "displayModeBar": True})


def render_distribution(scores, samples, annotations) -> None:
    names = list(scores)
    tracks = sample_tracks(annotations, samples, scores.index)
    key = "ssgsea_surv_color_by"
    annotation = follow_annotation(key, tracks)
    options = ["Gene set"]
    if "Sample cluster" in tracks:
        options.append("Sample cluster")
    options.extend(c for c in tracks if c not in options and tracks[c].notna().any())
    left, right = panels(minimum=230)
    if len(names) > 1:
        shown = left.multiselect("Show scored sets", names, default=names, persist_state="page", key="ssgsea_surv_shown")
    else:
        left.write(f"**{names[0]}** · {scores.attrs['matched_genes'][names[0]]} genes")
        shown = names
    color = right.selectbox("Color by", options, index=options.index(annotation) if annotation in options else 0,
                            persist_state="page", key=key)
    if not shown:
        st.info("Select a scored gene set to show its distribution.")
        return
    if len(shown) > 1:
        with st.popover("Set order", icon=":material/sort:", key="ssgsea_set_order"):
            method = st.radio("Order by", ["Median", "Standard Deviation", "Custom"],
                              persist_state="page", key="ssgsea_surv_order", horizontal=True)
            if method == "Custom":
                first = st.multiselect("Select sets in display order", shown, persist_state="page", key="ssgsea_surv_custom_order")
                shown = first + [name for name in shown if name not in first]
            else:
                direction = st.radio("Sort order", ["Ascending", "Descending"], horizontal=True,
                                     persist_state="page", key="ssgsea_surv_direction")
                metric = scores[shown].median() if method == "Median" else scores[shown].std()
                shown = list(metric.sort_values(ascending=direction == "Ascending", kind="stable").index)
    labels = palette = None
    if color != "Gene set":
        labels = group_labels(tracks[color])
        palette = group_color_settings(group_palette(color, labels), color, show=False)
        labels = labels.fillna("Missing")
    show_plot(distribution_plot(scores[shown], labels, palette), "distributions")
