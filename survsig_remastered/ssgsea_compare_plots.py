"""Compare views over the same finite, sample-indexed X–Y pairs."""

import textwrap

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from .large_data import use_static, use_webgl
from .large_plots import DensePlot, render_image
from .ssgsea_plots import _figure, square_axes


def _groups(index, labels, order=()):
    if labels is None:
        return {"Monochrome": np.arange(len(index))}
    aligned = labels.astype("string").reindex(index).fillna("Missing")
    groups = aligned.groupby(aligned, sort=False).indices
    return {key: groups[key] for key in dict.fromkeys([*order, *groups]) if key in groups}


def _marker(color, n):
    return {
        "size": 6 if n > 250 else 9, "opacity": .82, "color": color,
        "line": {"width": .6, "color": "#ffffff"},
    }


def _limits(values):
    if not len(values):
        return [-1., 1.]
    lo, hi = values.min(), values.max()
    pad = .07 * (hi - lo) if hi > lo else max(abs(lo) * .07, .5)
    return [lo - pad, hi + pad]


def scatter_plot(pairs: pd.DataFrame, x_label: str, y_label: str, labels, palette, *, trend=True,
                 method="Spearman", coefficient=None, p_value=None, adjusted=None) -> go.Figure | DensePlot:
    """Draw a pooled least-squares line on original values when the pair is estimable."""
    x, y = pairs["X"].to_numpy(dtype=float), pairs["Y"].to_numpy(dtype=float)
    x_range, y_range = _limits(x), _limits(y)
    line = ()
    text = ""
    corner = ()
    if trend and len(x) >= 2 and np.ptp(x) and np.ptp(y):
        bounds = np.array([x.min(), x.max()])
        dx = x - x.mean()
        slope = (dx @ (y - y.mean())) / (dx @ dx)
        fitted = y.mean() + slope * (bounds - x.mean())
        if np.isfinite(fitted).all():
            y_range = _limits(np.concatenate([y, fitted]))
            line = (bounds, fitted)
    if coefficient is not None and p_value is not None and np.isfinite([coefficient, p_value]).all():
        symbol = "ρ" if method == "Spearman" else "r"
        text = f"<b>{method} {symbol} = {coefficient:.4g}</b><br>Raw p = {p_value:.4g}"
        if adjusted is not None and np.isfinite(adjusted):
            text += f"<br>BH-adjusted p = {adjusted:.4g}"
        # Choose the least occupied corner so the labels do not cover the main point cloud.
        u = (x - x_range[0]) / np.ptp(x_range)
        v = (y - y_range[0]) / np.ptp(y_range)
        corners = [(0, 1), (1, 1), (0, 0), (1, 0)]
        corner = min(corners, key=lambda c: np.count_nonzero((abs(u - c[0]) < .5) & (abs(v - c[1]) < .21)))
    groups = _groups(pairs.index, labels)
    if use_static(len(pairs)):
        note = text.replace("<br>", "\n").replace("<b>", "").replace("</b>", "")
        return DensePlot("correlation", y.copy(), y_label,
                         tuple((name, palette[name], rows) for name, rows in groups.items()),
                         x=x.copy(), x_label=x_label, limits=(x_range, y_range), trend=line,
                         note=note, corner=corner, legend=labels is not None)
    fig = _figure(y_label)
    if line:
        fig.add_trace(go.Scatter(
            name="Linear trend", x=line[0], y=line[1], mode="lines", hoverinfo="skip",
            line={"color": "red", "width": 2, "dash": "dash"}, showlegend=True,
        ))
    square_axes(fig, x_range, y_range)
    fig.update_xaxes(title=x_label)
    fig.update_layout(height=600, legend_y=-.15, margin_t=16)
    if text:
        a, b = corner
        fig.add_annotation(
            xref="x domain", yref="y domain", x=.02 + .96 * a, y=.02 + .96 * b,
            xanchor="right" if a else "left", yanchor="top" if b else "bottom",
            align="left", text=text, font_size=14, showarrow=False,
            bgcolor="rgba(255,255,255,.87)", borderpad=4,
        )
    if len(groups) > 8:
        fig.update_layout(legend_maxheight=.28, legend_font_size=12)
    points = go.Scattergl if use_webgl(len(pairs)) else go.Scatter
    for label, rows in groups.items():
        fig.add_trace(points(
            name=label, x=x[rows], y=y[rows], text=pairs.index[rows], mode="markers",
            marker=_marker(palette[label], len(x)), showlegend=labels is not None,
            hovertemplate="%{text}<br>X %{x:.5g}<br>Y %{y:.5g}<extra>%{fullData.name}</extra>",
        ))
    return fig


def _brackets(groups, tests, field):
    """Pack disjoint comparisons on one row, in the margin above the data."""
    if field is None or tests is None or tests.empty:
        return "", ()
    method = "BH-adjusted p" if field == "P_Value_FDR" else "Raw p"
    positions = {label: i for i, label in enumerate(groups)}
    significant = tests.loc[tests[field] < .05, ["Group_1", "Group_2", field]]
    intervals = []
    for first, second, p in significant.itertuples(index=False, name=None):
        left, right = sorted((positions[first], positions[second]))
        stars = "***" if p <= .001 else "**" if p <= .01 else "*"
        intervals.append((left, right, stars))

    # Never select an arbitrary subset of pairs when brackets would hide the data.
    rows = []
    for left, right, stars in sorted(intervals):
        row = next((r for r in rows if r[-1][1] < left), None)
        if row is None:
            row = []
            rows.append(row)
        row.append((left, right, stars))
        if len(rows) > 8:
            return f"{method} < 0.05 in {len(intervals)} of {len(tests)} pairs", ()
    return f"{method} · * < 0.05 · ** ≤ 0.01 · *** ≤ 0.001", tuple(rows)


def _significance(fig, groups, tests, field):
    note, rows = _brackets(groups, tests, field)
    if not note:
        return
    # Keep the significance label below Plotly's always-visible toolbar.
    fig.update_layout(height=438, margin_t=66)

    height = 22 * len(rows)
    if height:
        fig.update_layout(height=438 + height, margin_t=66 + height)
    fig.add_annotation(
        text=note.replace("<", "&lt;"),
        xref="paper", yref="paper", x=.5, y=1, yshift=height + 7, yanchor="bottom",
        showarrow=False, font_size=12,
    )
    for i, row in enumerate(rows):
        offset = 8 + 22 * i
        for left, right, stars in row:
            fig.add_shape(
                type="path", xref="x", yref="paper", ysizemode="pixel", yanchor=1,
                path=f"M {left},{offset-5} L {left},{offset} L {right},{offset} L {right},{offset-5}",
                line={"color": "#42566E", "width": 1.2},
            )
            fig.add_annotation(text=stars, x=(left + right) / 2, y=1, yref="paper",
                               yshift=offset + 6, yanchor="middle", showarrow=False, font_size=16)


def group_plot(values: pd.Series, title: str, labels, palette, order, tests, significance) -> go.Figure | DensePlot:
    """Display one axis by group without changing the order or direction of the U tests."""
    groups = _groups(values.index, labels, order)
    if use_static(len(values)):
        note, brackets = _brackets(groups, tests, significance) if labels is not None else ("", ())
        series = tuple(("All samples" if labels is None else label, palette[label], rows)
                       for label, rows in groups.items())
        return DensePlot("groups", values.to_numpy(dtype=float, copy=True), title, series,
                         note=note, brackets=brackets, legend=False)
    fig = _figure(title)
    points = go.Scattergl if use_webgl(len(values)) else go.Scatter
    offsets = np.random.default_rng(42).uniform(-.15, .15, len(values))
    ticks = []
    for position, (label, rows) in enumerate(groups.items()):
        color = palette[label]
        samples = values.iloc[rows]
        fig.add_trace(go.Violin(
            name=label, x=np.full(len(samples), position), y=samples, points=False, line_color=color,
            spanmode="hard", width=.76, box_visible=True, opacity=.62, hoverinfo="skip", showlegend=False,
        ))
        fig.add_trace(points(
            name=label, x=position + offsets[rows], y=samples, text=samples.index,
            mode="markers", marker=_marker(color, len(samples)), showlegend=False,
            hovertemplate="%{text}<br>%{y:.5g}<extra>%{fullData.name}" + f" · n={len(samples)}</extra>",
        ))
        name = "All samples" if labels is None else label
        ticks.append(f"{name}<br>n={len(samples)}" if len(groups) <= 6 else f"{name} (n={len(samples)})")
    # Keep narrow panels readable. Even when ticks are sparse every group retains
    # its name, count and sample IDs on hover.
    stride = max(1, (len(ticks) + 23) // 24)
    fig.update_xaxes(
        tickmode="array", tickvals=list(range(0, len(ticks), stride)), ticktext=ticks[::stride],
        tickangle=-90 if len(groups) > 10 else None, tickfont_size=10 if len(groups) > 17 else 14,
        range=[-.55, len(groups) - .45],
    )
    if labels is not None:
        _significance(fig, groups, tests, significance)
    return fig


def _scatter_export(figure: go.Figure):
    """Reserve a square plot and lay out tall legends in separate, non-scrolling columns."""
    figure = go.Figure(figure)
    entries = [trace for trace in figure.data if trace.showlegend]
    if len(entries) <= 9 and all(len(trace.name) <= 28 for trace in entries):
        figure.update_layout(margin_l=80, margin_r=20, margin_t=36, margin_b=184,
                             legend_y=-.12, legend_font_size=12)
        return figure, 720, 840

    # A single horizontal Plotly legend reserves space for the tallest wrapped
    # entry in every row. Balance vertical columns by the actual line counts.
    wrapped = [textwrap.wrap(trace.name, 40) for trace in entries]
    costs = [6 + 16 * len(lines) for lines in wrapped]
    column_width = 60 + 8 * max(len(line) for lines in wrapped for line in lines)
    columns = min(6, max(1, (sum(costs) + 1099) // 1100))
    height = min(2100, max(840, sum(costs) // columns + max(costs) + 80))
    width = height + columns * column_width
    figure.update_layout(
        margin_l=80, margin_r=width - height + 30, margin_t=36, margin_b=74, margin_autoexpand=False,
    )
    column = used = 0
    for trace, lines, cost in zip(entries, wrapped, costs, strict=True):
        if used + cost > height - 60 and column + 1 < columns:
            column += 1
            used = 0
        key = "legend" if not column else f"legend{column + 1}"
        if not used:
            figure.update_layout({key: {
                "orientation": "v", "maxheight": 1, "font_size": 12,
                "xref": "container", "x": (height + column * column_width) / width, "xanchor": "left",
                "yref": "container", "y": 1 - 30 / height, "yanchor": "top",
            }})
        trace.legend = key
        trace.name = "<br>".join(lines)
        used += cost
    return figure, width, height


def export_figure(figure: go.Figure | DensePlot, fmt: str) -> bytes:
    """Restore dense axis labels or expand the legend only for a requested download."""
    if isinstance(figure, DensePlot):
        return render_image(figure, fmt)
    width, height = 1000, 520
    violins = [t for t in figure.data if t.type == "violin"]
    if not violins:
        figure, width, height = _scatter_export(figure)
    elif len(violins) > 24 or any(len(t.name) > 36 for t in violins):
        ticks = [f"{t.name} (n={len(t.y)})" for t in violins]
        width = min(3200, max(width, 120 + 18 * len(ticks)))
        bottom = min(1400, 20 + 8 * max(map(len, ticks)))
        height = max(370, (width + 3) // 4) + figure.layout.margin.t + bottom
        figure = go.Figure(figure)
        figure.update_layout(margin_b=bottom)
        figure.update_xaxes(tickvals=list(range(len(ticks))), ticktext=ticks, tickangle=-90,
                            tickfont_size=12, automargin=False)
    # Keep even the largest expanded PNG near 64 MB of decoded RGBA pixels.
    scale = 1
    if fmt == "png":
        limit = (16_000_000 / (width * height)) ** .5
        scale = min(2, int(limit * 100) / 100)
    return figure.to_image(format=fmt, width=width, height=height, scale=scale)
