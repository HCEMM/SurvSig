"""Finder plots use the applied statistics and the exact ranked reference samples."""

from dataclasses import replace
from html import escape

import numpy as np
import pandas as pd
import plotly.graph_objects as go

from .finder_core import KRUSKAL, MANN, FinderOptions
from .large_data import use_static, use_webgl
from .large_plots import DensePlot
from .ssgsea_compare_plots import group_plot
from .ssgsea_plots import _figure

STATUS_COLORS = {"Excluded": "#97AABA", "Sent": "#007AAE"}
_CORRECTIONS = {"fdr_bh": "BH", "fdr_by": "BY", "holm": "Holm", "bonferroni": "Bonferroni"}


def _header(fig, title, note=""):
    fig.update_layout(
        height=450, margin_t=92 if note else 68,
        title={"text": title, "font_size": 16, "x": .5, "xanchor": "center", "y": .925},
        legend={"y": -.2, "x": .5, "xanchor": "center"},
    )
    if note:
        fig.add_annotation(text=note, x=.5, y=1., xref="paper", yref="paper", yanchor="bottom",
                           showarrow=False, yshift=6, font_size=12)


def _selection(table, palette):
    sent = table.Selected.to_numpy(dtype=bool)
    return tuple((label, palette[label], np.flatnonzero(mask))
                 for label, mask in (("Excluded", ~sent), ("Sent", sent)) if mask.any())


def _points(fig, table, x, y, hover, palette, details=None, *, score_curve=False):
    webgl = use_webgl(len(table))
    scatter = go.Scattergl if webgl else go.Scatter
    size = 4 if webgl else 6 if len(table) > 250 else 9
    # A white border on each overlapping marker would hide the ranked curve.
    width = 0. if webgl and score_curve else .5
    if webgl and score_curve:
        fig.update_layout(meta="score_curve")
    # Draw passing genes last so a dense cloud never hides the handoff.
    for label, color, mask in _selection(table, palette):
        fig.add_trace(scatter(
            name=label, mode="markers", x=x[mask], y=y[mask], text=table.Gene.iloc[mask],
            customdata=details[mask] if details is not None else None, showlegend=True,
            marker={"size": size, "opacity": .88, "color": color, "line": {"width": width, "color": "#ffffff"}},
            hovertemplate="%{text}<br>" + hover + "<extra>%{fullData.name}</extra>",
        ))


def _scores(rows, options, k, palette, elbow_rank):
    label = "F statistic" if options.f_ranking else "Score"
    x = rows.Rank.to_numpy(dtype=np.int32)
    y = rows.Score.to_numpy(dtype=float, na_value=np.nan)
    note = ""
    if np.isposinf(y).any():
        ceiling = y[np.isfinite(y)].max(initial=1.) * 1.1
        y = np.where(np.isposinf(y), ceiling, y)
        note = f"+∞ shown at {ceiling:.5g}"
    title = (f"{options.classifier} · training F by rank" if options.classifier
             else f"{options.method} · score by rank")
    if use_static(len(rows)):
        return DensePlot("ranking", y.copy(), label, _selection(rows, palette), x=x.copy(),
                         x_label="Reference rank", title=title, note=note, width=0.,
                         reference=(k, f"K = {k:,}") if k else (), elbow_rank=elbow_rank)
    fig = _figure(label)
    # Avoid a second array of scores on large plots unless capped infinities need separate labels.
    details = None
    if note or not use_webgl(len(rows)):
        details = rows.Score.astype(str).replace("inf", "+∞").to_numpy()
    value = "%{customdata}" if details is not None else "%{y:.8g}"
    _points(fig, rows, x, y, "Rank %{x}<br>" + label + " " + value, palette, details, score_curve=True)
    fig.update_xaxes(title="Reference rank")
    if len(rows) <= 8:
        fig.update_xaxes(tickmode="array", tickvals=x)
    if k:
        applied = "K · Elbow" if k == elbow_rank else "K"
        fig.add_vline(x=k, line_color="#0069AB", line_dash="dash", line_width=1.5,
                      annotation_text=f"{applied} = {k:,}", annotation_font_color="#0069AB",
                      annotation_position="top left" if k > len(rows) / 2 else "top right")
    if elbow_rank and elbow_rank != k:
        # Stagger labels even when the two ranks are nearly identical.
        fig.add_vline(x=elbow_rank, line_color="#CC304D", line_dash="dash", line_width=1.5,
                      annotation_text=f"Elbow = {elbow_rank:,}", annotation_font_color="#B1223D",
                      annotation_yshift=-22, annotation_position=(
                          "top left" if elbow_rank > len(rows) / 2 else "top right"))
    _header(fig, title, note)
    return fig


def _two_groups(rows, options, palette, correction):
    label = f"−log₁₀({correction}-adjusted p)"
    p = rows["Adjusted P"].to_numpy(dtype=float)
    x = rows.Difference.to_numpy(dtype=float)
    # The visual floor is one decade below both the cutoff and all positive values.
    floor = max(p[p > 0].min(initial=options.alpha) / 10, np.nextafter(0., 1.))
    y = -np.log10(np.where(p == 0, floor, p))
    note = f"Zero adjusted p shown at {floor:.4g}" if (p == 0).any() else ""
    title = f"{options.method} · {correction} correction"
    if use_static(len(rows)):
        return DensePlot("effect", y, label, _selection(rows, palette), x=x.copy(),
                         x_label=f"Median difference · {options.groups[0]} − {options.groups[1]}",
                         title=title, note=note, width=.5,
                         reference=(-np.log10(options.alpha), f"α = {options.alpha:g}"))
    fig = _figure(label)
    _points(fig, rows, x, y, "Median difference %{x:.5g}<br>Adjusted p %{customdata:.5g}", palette, p)
    first, second = map(escape, options.groups)
    fig.update_xaxes(title=f"Median difference · {first} − {second}", zeroline=True, zerolinecolor="#B7C7DA")
    fig.add_hline(y=-np.log10(options.alpha), line_color="#42566E", line_dash="dash",
                  line_width=1.5, annotation_text=f"α = {options.alpha:g}")
    _header(fig, title, note)
    return fig


def _multiple_groups(rows, palette, correction):
    # Keep the adjusted p visible alongside each gene even in a static export.
    top = rows.nsmallest(15, "Rank")
    fig = _figure("")
    y = np.arange(len(top))
    ticks = [f"{escape(gene)}  ·  {p:.3g}" for gene, p in zip(top.Gene, top["Adjusted P"], strict=True)]
    _points(fig, top, top.Score.to_numpy(dtype=float), y,
            "H %{x:.5g}<br>Adjusted p %{customdata:.5g}", palette, top["Adjusted P"].to_numpy())
    fig.update_yaxes(tickvals=y, ticktext=ticks, tickfont_size=12, autorange="reversed")
    fig.update_xaxes(title="Kruskal–Wallis H", rangemode="tozero")
    _header(fig, f"Top {len(top)} · gene and {correction}-adjusted p")
    return fig


def ranking_plot(table: pd.DataFrame, options: FinderOptions, k: int, palette=None,
                 *, elbow_rank: int | None = None) -> go.Figure | DensePlot:
    """Use a score curve, a signed median comparison or the omnibus H statistics."""
    palette = palette or STATUS_COLORS
    ranked = table.loc[table.Rank.notna()]
    if options.method not in (KRUSKAL, MANN):
        return _scores(ranked, options, k, palette, elbow_rank)
    correction = _CORRECTIONS[options.correction]
    if len(options.groups) == 2:
        return _two_groups(ranked, options, palette, correction)
    return _multiple_groups(ranked, palette, correction)


def distribution(values: pd.Series, options: FinderOptions, labels, palette) -> go.Figure | DensePlot:
    """Show finite original measurements only, with no secondary significance test."""
    finite = values[np.isfinite(values)]
    fig = group_plot(finite, "Expression", labels, palette, options.groups, None, None)
    scope = "Reference training" if options.f_ranking else "Reference"
    if isinstance(fig, DensePlot):
        return replace(fig, title=f"{values.name} · {scope} · n={len(finite):,}")
    _header(fig, f"{escape(str(values.name))} · {scope} · n={len(finite):,}")
    return fig
