"""Clinical association figures from the selected field's analysis, without refitting."""

from dataclasses import dataclass
from html import escape

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from .ssgsea_plots import _figure, _violin_offsets
from .large_data import use_static, use_webgl
from .large_plots import DensePlot

METRICS = ("Standardized residual", "Raw p", "BH-adjusted p", "−log₁₀ BH-adjusted p", "Cramér’s V")
DIVERGING = {
    "Blue to red": ["#205CA6", "#FFFFFF", "#C6273E"],
    "Teal to purple": ["#007F7B", "#FFFFFF", "#8F3283"],
    "Navy to orange": ["#19386A", "#FFFFFF", "#CC5B0A"],
}
MISSING = "#A9A9AB"


@dataclass(frozen=True)
class PlotStyle:
    font: int = 13
    height: int = 420
    legend: str = "Below"
    show_values: bool = True
    palette: str = "Blue to red"
    marker: float = 0.
    opacity: float = .85
    width: float = .7
    color: str = "#FFFFFF"


def _text(value):
    return escape(str(value), quote=False)


def _plot(title: str, field: str, style: PlotStyle, *, ytitle=None) -> go.Figure:
    fig = _figure(ytitle)
    label = _text(field) if len(field) <= 38 else _text(field[:37]) + "…"
    multiline = (len(title) + len(field) + 3) * (style.font + 3) > 650
    separator = "<br>" if multiline else " · "
    fig.update_layout(
        height=style.height, font_size=style.font,
        margin=dict(t=55 + (style.font + 12 if multiline else 0), b=24, l=12, r=16),
        title=dict(text=f"<b>{title}</b>{separator}{label}", x=.02, xanchor="left",
                   font_size=style.font + 3),
        showlegend=style.legend != "Hidden",
        legend=dict(orientation="h", x=0, y=-.2, yanchor="top", traceorder="normal")
        if style.legend == "Below" else dict(orientation="v", x=1.02, y=1, yanchor="top"),
    )
    return fig


def _cluster_ticks(fig, groups, sizes):
    fig.update_xaxes(
        tickmode="array", tickvals=list(range(len(groups))),
        ticktext=[f"<b>{_text(group)}</b><br>n = {n}" for group, n in zip(groups, sizes, strict=True)],
        range=[-.5, len(groups) - .5],
    )


def _bar_label(value, percent):
    if not value:
        return ""
    if not percent:
        return str(int(value))
    return f"{value:.0f}%" if value >= 1 else "<1%"


def composition_plot(counts: pd.DataFrame, field: str, colors, *, percent=True, style=PlotStyle(), noun="cluster"):
    """The denominator is the number of observed samples *in each cluster*."""
    fig = _plot("Composition", field, style, ytitle=f"Within {noun} (%)" if percent else "Samples")
    totals = counts.sum(axis=1)
    shares = counts.div(totals.replace(0, np.nan), axis=0).mul(100)
    for name in counts:
        height = shares[name] if percent else counts[name]
        fig.add_bar(
            name=_text(name), x=np.arange(len(counts)), y=height, marker_color=colors[str(name)],
            marker_line=dict(width=.8, color="white"), textposition="inside", insidetextanchor="middle",
            text=[_bar_label(x, percent) for x in height.fillna(0)] if style.show_values else None,
            customdata=list(zip(map(_text, counts.index), counts[name], totals, shares[name], strict=True)),
            hovertemplate=("<b>%{customdata[0]}</b> · %{fullData.name}<br>"
                           "%{customdata[1]} / %{customdata[2]} samples (%{customdata[3]:.1f}%)<extra></extra>"),
        )
    _cluster_ticks(fig, counts.index, totals)
    fig.update_layout(barmode="stack", bargap=.3, uniformtext=dict(mode="hide", minsize=style.font - 1))
    fig.update_yaxes(range=[0, 100] if percent else None, rangemode="tozero")
    return fig


def _format(number, precision=3):
    return f"{number:.{precision}g}" if pd.notna(number) and np.isfinite(number) else "NA"


def association_heatmap(detail, field: str, metric=METRICS[0], *, style=PlotStyle()):
    """One residual per observed table cell, or one test per unordered cluster pair."""
    groups = list(detail.counts.index)
    residual = metric == METRICS[0]
    axis = list(detail.counts) if residual else groups
    if residual:
        title = "Observed vs expected"
        z = detail.residuals.loc[groups, axis].T.to_numpy(dtype=float)
        max_abs = np.nanmax(np.abs(z), initial=1.)
        lower, upper = -max_abs, max_abs
        colors = DIVERGING[style.palette]
        observed = detail.counts.loc[groups, axis]
        frequencies = observed.div(observed.sum(axis=1).replace(0, np.nan), axis=0).mul(100)
        data = np.stack((observed.T, detail.expected.loc[groups, axis].T, frequencies.T), axis=-1)
        hover = ("<b>%{x} · %{y}</b><br>Observed %{customdata[0]:.0f} (%{customdata[2]:.1f}%)"
                 "<br>Expected %{customdata[1]:.2f}<br>Standardized residual %{z:.3g}<extra></extra>")
    else:
        title = f"Pairwise {metric}"
        positions = {group: i for i, group in enumerate(groups)}
        z = np.full((len(groups), len(groups)), np.nan)
        data = np.full((*z.shape, 3), np.nan)
        columns = ["A", "B", "p", "BH p", "Effect size"]
        for a, b, raw, adjusted, effect in detail.pairwise[columns].itertuples(index=False, name=None):
            j, i = sorted((positions[a], positions[b]))
            data[i, j] = raw, adjusted, effect
        z = data[..., {METRICS[1]: 0, METRICS[2]: 1, METRICS[3]: 1, METRICS[4]: 2}[metric]]
        lower, upper = 0., 1.
        if metric == METRICS[3]:
            # Bound a numerical zero at machine precision for the color scale only.
            z = -np.log10(np.maximum(z, np.finfo(float).tiny))
            upper = np.nanmax(z, initial=1.)
        colors = style.palette if style.palette not in DIVERGING else "Blues"
        if metric in METRICS[1:3]:
            colors += "_r"
        hover = ("<b>%{x} vs %{y}</b><br>Raw p %{customdata[0]:.3g}<br>BH-adjusted p %{customdata[1]:.3g}"
                 "<br>Cramér’s V %{customdata[2]:.3g}<extra></extra>")

    fig = _plot(title, field, style)
    fig.add_heatmap(
        x=list(map(_text, groups)), y=list(map(_text, axis)), z=z, colorscale=colors,
        zmin=lower, zmax=upper, colorbar=dict(thickness=12, len=.93, xpad=5),
        hoverongaps=False, customdata=data, hovertemplate=hover,
        texttemplate=("%{z:.2f}" if residual else "%{z:.2g}") if style.show_values else None,
    )
    missing = np.isnan(z)
    if not residual:
        missing = np.tril(missing, k=-1)
    # NaN tiles in Plotly have no hover or text. Keep skipped tests distinct from
    # the unused triangle and diagonal, even with numeric labels switched off.
    if missing.any():
        i, j = np.nonzero(missing)
        fig.add_scatter(
            x=[_text(groups[k]) for k in j], y=[_text(axis[k]) for k in i],
            text=["NA"] * len(i), mode="text", hoverinfo="skip", showlegend=False,
        )
    fig.update_xaxes(type="category", showgrid=False, categoryorder="array",
                     categoryarray=list(map(_text, groups)))
    fig.update_yaxes(type="category", showgrid=False, autorange="reversed",
                     categoryorder="array", categoryarray=list(map(_text, axis)))
    return fig


def _marker(style, color, size):
    return dict(color=color, size=style.marker or size, opacity=style.opacity,
                line=dict(width=style.width, color=style.color))


def distribution_plot(labels: pd.Series, values: pd.Series, palette, *, style=PlotStyle(), violin=True):
    """Tie-stable offsets preserve every observed sample across color edits."""
    field = str(values.name)
    observed = pd.to_numeric(values.reindex(labels.index), errors="coerce").astype(float)
    observed = observed.where(np.isfinite(observed))
    groups = observed.groupby(labels, observed=True, sort=False)
    sizes = groups.count()
    count = sizes.sum()
    if use_static(count):
        valid = observed.notna() & labels.notna()
        rows = labels[valid].groupby(labels[valid], observed=True, sort=False).indices
        series = tuple((str(name), palette[str(name)], indices) for name, indices in rows.items())
        return DensePlot(
            "groups", observed[valid].to_numpy(copy=True), field, series, title=f"Distribution · {field}",
            legend=False, violin=violin, size=style.marker, opacity=style.opacity, width=style.width,
            color=style.color, height=style.height, font=style.font,
        )
    fig = _plot("Distribution", field, style, ytitle=_text(field))
    add_points = fig.add_scattergl if use_webgl(count) else fig.add_scatter
    for pos, (group, data) in enumerate(groups):
        data = data.dropna()
        if data.empty:
            continue
        color = palette[str(group)]
        common = dict(
            x=np.full(len(data), pos), y=data, name=_text(group), line_color=color, opacity=.6,
            hoverinfo="skip", showlegend=False,
        )
        if violin and data.nunique() > 1:
            fig.add_violin(**common, points=False, width=.78, spanmode="hard", box_visible=True)
        else:
            fig.add_box(**common, boxpoints=False, width=.5)
        offset = _violin_offsets(data.to_frame("Expression"))
        add_points(
            name=_text(group), mode="markers", showlegend=False,
            x=pos + .68 * offset, y=data, text=list(map(_text, data.index)),
            marker=_marker(style, color, 6 if len(observed) > 250 else 8),
            hovertemplate="%{text}<br>%{y:.5g}<extra>%{fullData.name}</extra>",
        )
    _cluster_ticks(fig, sizes.index, sizes)
    return fig


def differences_plot(pairs: pd.DataFrame, field: str, *, style=PlotStyle(), point_color="#056EA8"):
    """Keep A, B and effect signs in the same order as the exported tests."""
    fig = _plot("Pairwise differences", field, style)
    effects, low, high = pairs[["Effect size", "Lower 95% CI", "Upper 95% CI"]].to_numpy(dtype=float).T
    intervals = np.isfinite(low) & np.isfinite(high)
    rows = np.arange(len(pairs))
    names = [f"{_text(a)} vs {_text(b)}" for a, b in zip(pairs["A"], pairs["B"], strict=True)]
    hover = [
        f"<b>{name}</b><br>Rank-biserial r {_format(v)}<br>95% CI [{_format(lo)}, {_format(hi)}]"
        f"<br>BH-adjusted p {_format(p)}" for name, v, lo, hi, p
        in zip(names, effects, low, high, pairs["BH p"], strict=True)
    ]
    fig.add_scatter(
        x=effects, y=rows, mode="markers", marker=_marker(style, point_color, 10), showlegend=False,
        error_x=dict(type="data", symmetric=False, color=point_color, thickness=2, width=4,
                     array=np.where(intervals, high - effects, np.nan),
                     arrayminus=np.where(intervals, effects - low, np.nan)),
        text=hover, hovertemplate="%{text}<extra></extra>",
    )
    fig.update_xaxes(title="Rank-biserial r (95% CI)", domain=[0, .76], range=[-1.08, 1.08],
                     tickvals=[-1, -.5, 0, .5, 1], showgrid=True, gridcolor="#E2E9F2",
                     zeroline=True, zerolinecolor="#627D98", zerolinewidth=1.5)
    fig.update_yaxes(tickvals=rows, ticktext=names, range=[len(rows) - .5, -.5], zeroline=False)
    fig.add_annotation(text="<b>BH p</b>", x=1, y=1, xref="paper", yref="paper", xanchor="right",
                       yanchor="bottom", showarrow=False)
    for i, p in enumerate(pairs["BH p"]):
        fig.add_annotation(text=_format(p), x=1, y=i, xref="paper", xanchor="right", showarrow=False)
        if not np.isfinite(effects[i]):
            fig.add_annotation(text="NA", x=0, y=i, showarrow=False, bgcolor="white")
    return fig


def annotation_plot(tracks: pd.DataFrame, colors, *, style=PlotStyle(), legend_field=None):
    """The displayed order and grey missing observations are independent of any test."""
    lookup = {MISSING: 0}
    codes = np.empty((len(tracks.columns), len(tracks)), dtype=np.uint16)
    levels = []
    items = []
    for row, field in enumerate(tracks):
        values = tracks[field].astype("string")
        palette = colors[field]
        for name, color in palette.items():
            lookup.setdefault(color, len(lookup))
            if legend_field in (None, field):
                items.append((field, name, color))
        codes[row] = values.map({k: lookup[v] for k, v in palette.items()}).fillna(0).to_numpy()
        levels.append(values.fillna("Missing").map(_text).to_numpy())
    scale = [[bound / len(lookup), color] for color, code in lookup.items() for bound in (code, code + 1)]
    fig = _plot("Annotation overview", f"{len(tracks):,} samples", style)
    fig.add_heatmap(
        x=list(map(_text, tracks.index)), y=list(map(_text, tracks.columns)), z=codes,
        zmin=-.5, zmax=len(lookup) - .5, colorscale=scale, showscale=False, ygap=3,
        text=levels, hovertemplate="<b>%{x}</b><br>%{y} · %{text}<extra></extra>",
    )
    fig.update_xaxes(type="category", showticklabels=False)
    fig.update_yaxes(type="category", autorange="reversed", showgrid=False)
    if style.legend != "Hidden":
        if tracks.isna().any().any():
            items.append(("", "Missing", MISSING))
        for field, name, color in items:
            fig.add_scatter(
                x=[None], y=[None], mode="markers", marker=dict(color=color, symbol="square", size=12),
                legendgroup=_text(field), legendgrouptitle_text=_text(field), name=_text(name),
                showlegend=True, hoverinfo="skip",
            )
        fig.update_layout(legend=dict(itemclick=False, itemdoubleclick=False, tracegroupgap=10,
                                      traceorder="grouped", y=-.06 if style.legend == "Below" else 1))
    return fig
