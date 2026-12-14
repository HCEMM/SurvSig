"""Shared layout and encodings for the two Ontology figures."""

from dataclasses import dataclass
from html import escape
from textwrap import wrap

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly import colors

PAGE_SIZE = 25
SCALES = ("Viridis", "Cividis", "Plasma", "Magma", "Inferno", "Turbo", "Blues_r", "Teal", "Sunset",
          "YlGnBu", "PuRd", "Burg", "RdYlBu", "Spectral", "IceFire")
GROUP_SCALES = ("Group colors", "Plotly", "Set2", "Set1", "D3", "Safe", "Bold", "Pastel", "Dark24", "T10")
POSITIONS = ("Bottom left", "Bottom right", "Top left", "Top right", "Hidden")


@dataclass(frozen=True)
class PlotStyle:
    title: str = "Enriched Pathway Terms"
    scale: float = 1.
    width: float = .8
    color: str = "#263852"
    palette: str = SCALES[0]
    labels: int = 12
    legend: str = "Bottom left"
    count: str = "Bottom right"
    reverse: bool = False


@dataclass(frozen=True)
class BarStyle:
    title: str = "Overlapping Genes"
    palette: str = SCALES[0]
    labels: int = 12
    legend: str = "Bottom left"
    count: str = "Outside"
    reverse: bool = False
    thickness: float = .8
    width: float = .5
    color: str = "#263852"


def _wrap(text, width):
    return "<br>".join(map(escape, wrap(str(text), width=width)))


def _hover(rows, adjusted):
    labels = []
    for _, row in rows.iterrows():
        q = "unavailable" if pd.isna(row.qvalue) else f"{row.qvalue:.5g}"
        p = f"Raw p {row.pvalue:.5g}"
        if adjusted:
            p += f" · Adjusted p {row['p.adjust']:.5g}"
        labels.append(
            f"<b>{_wrap(row.Description, 48)}</b><br>{escape(row.ID)} · {escape(row.Ontology)}"
            f"<br>Group {_wrap(row.Cluster, 48)}"
            f"<br>GeneRatio {row.Count}/{row.n} ({row.GeneRatio:.4g})"
            f" · BgRatio {row.M}/{row.N} ({row.BgRatio:.4g})"
            f"<br>{p} · q-value {q}"
        )
    return labels


def _cluster_ticks(labels, palette, angle):
    ticks = []
    for group in labels:
        color = palette.get(group)
        swatch = f'<span style="color:{color}">■</span> ' if color else ""
        ticks.append(swatch + _wrap(group, 20 if angle else 10))
    return ticks


@dataclass(frozen=True)
class PlotPage:
    rows: pd.DataFrame
    passing: pd.DataFrame
    labels: list[str]
    positions: np.ndarray
    heights: np.ndarray
    body: int
    top: int
    bottom: int
    angle: int

    @property
    def height(self):
        return self.top + self.body + self.bottom


def _bands(style, edge, clusters):
    """Legends with the same corner stack, never overlap."""
    if style is None:
        return 0
    size = 0
    if style.legend.startswith(edge):
        if isinstance(style, BarStyle) and clusters:
            size = 16 + sum(19 + 15 * _wrap(name, 18).count("<br>") for name in clusters)
        else:
            size = 75
    if isinstance(style, PlotStyle) and style.count.startswith(edge):
        needed = 75 if style.scale <= 1.5 else 90
        size = size + needed if style.count == style.legend else max(size, needed)
    return size


def plot_page(table, ids, clusters, page, dots=None, bars=None):
    """Lay out both figures on the same row centers, including wrapped names."""
    all_rows = table[table.ID.isin(ids)]
    if clusters:
        all_rows = all_rows[all_rows.Cluster.isin(clusters)]
    shown = ids[page * PAGE_SIZE:(page + 1) * PAGE_SIZE]
    rows = all_rows[all_rows.ID.isin(shown)]
    terms = all_rows.drop_duplicates("ID").set_index("ID")
    duplicate = terms.Description.duplicated(keep=False)
    styles = [style for style in (dots, bars) if style is not None]
    font = max(style.labels for style in styles)
    labels = []
    for term, row in terms.loc[list(shown)].iterrows():
        aspect = f"[{row.Ontology}] " if row.Ontology in ("BP", "CC", "MF") else ""
        suffix = f" ({term})" if duplicate[term] else ""
        labels.append(_wrap(aspect + row.Description + suffix, max(13, 318 // font)))
    point_height = 18 * dots.scale + dots.width + 6 if dots else 0
    bar_height = max(1, len(clusters)) * (10 if bars and bars.count == "Hidden" else 14) + 5 if bars else 0
    heights = np.array([max(point_height, bar_height, (text.count("<br>") + 1) * font * 1.24 + 6)
                        for text in labels])
    positions = np.cumsum(heights) - heights / 2
    body = max(104, int(np.ceil(heights.sum())))
    extra = max(_wrap(style.title, 33).count("<br>") for style in styles)
    top = 43 + 22 * extra + (18 if clusters else 0) + max(_bands(s, "Top", clusters) for s in styles)
    bottom = 57 + max(_bands(s, "Bottom", clusters) for s in styles)
    angle = 0
    if clusters and dots:
        longest = max(map(len, clusters))
        if len(clusters) * (min(10, longest) + 2) * dots.labels > 300 or longest > 20:
            angle = -55
            bottom += int(.6 * min(20, longest) * dots.labels)
        else:
            bottom += int(1.3 * dots.labels * max(_wrap(name, 10).count("<br>") for name in clusters))
    return PlotPage(rows, all_rows[all_rows.passes_filters], labels, positions, heights, body, top, bottom, angle)


def _layout(fig, layout, style, subtitle):
    title = _wrap(style.title, 33)
    extra = title.count("<br>")
    fig.update_xaxes(automargin=True, gridcolor="#E2E9F2", zeroline=False, tickfont_size=style.labels,
                     title_font_size=14, title_standoff=8)
    fig.update_yaxes(tickmode="array", tickvals=layout.positions, ticktext=layout.labels,
                     tickfont_size=style.labels, ticklabelstandoff=6,
                     range=[layout.heights.sum(), 0], gridcolor="#E2E9F2",
                     zeroline=False, automargin=True)
    fig.update_layout(
        template="plotly_white", height=layout.height, showlegend=False,
        margin={"l": 174, "r": 19, "t": layout.top, "b": layout.bottom},
        font={"family": "Arial", "size": 12, "color": "#263852"},
        title={"text": f"<b>{title}</b>", "x": .015, "y": 1, "yanchor": "top",
               "font": {"size": 17}, "pad": {"t": 8 + 11 * extra},
               "subtitle": {"text": subtitle, "font": {"size": 11}}},
        hovermode="closest", hoverlabel={"align": "left", "namelength": -1},
    )


def _p_scale(layout, rows, adjusted, style):
    field = "p.adjust" if adjusted else "pvalue"
    maximum = layout.passing[field].max()
    top = style.legend.startswith("Top")
    bar = {
        "title": {"text": "Adjusted p-value" if adjusted else "Raw p-value", "side": "top",
                  "font": {"size": 12}},
        "orientation": "h", "xref": "paper", "x": int(style.legend.endswith("right")),
        "xanchor": "right", "yref": "paper", "yanchor": "top",
        "y": 1 + 75 / layout.body if top else -(layout.bottom - 75) / layout.body,
        "thickness": 11, "lenmode": "pixels", "len": 158, "outlinewidth": 0,
        "nticks": 3, "tickformat": ".3~g", "tickfont": {"size": 11},
    }
    if maximum == 0:
        bar["tickvals"] = [0]
    return {"color": rows[field], "cmin": 0, "cmax": maximum or 1,
            "colorscale": style.palette, "reversescale": style.reverse,
            "showscale": style.legend != "Hidden", "colorbar": bar}


def _count_key(fig, counts, factor, style, layout):
    """Draw circles with exactly the same area encoding as the plot."""
    if style.count == "Hidden":
        return
    unique = np.unique(counts)
    samples = np.unique(unique[[0, len(unique) // 2, -1]])
    step = max(39, factor * np.sqrt(unique[-1]) + style.width + 7)
    top = style.count.startswith("Top")
    right = style.count.endswith("right")
    shift = 75 if style.count == style.legend else 0
    center = -step * len(samples) / 2 if right else -79
    gap = 31 if style.scale > 1.5 else 25
    y = gap + 10 + shift if top else gap + 10 + shift - layout.bottom
    for i, count in enumerate(samples[::-1]):
        radius = factor * np.sqrt(count) / 2
        x = center + ((len(samples) - 1) / 2 - i) * step
        fig.add_shape(
            type="circle", xref="paper", yref="paper", xsizemode="pixel", ysizemode="pixel",
            xanchor=int(right), yanchor=int(top), x0=x - radius, x1=x + radius, y0=y - radius, y1=y + radius,
            fillcolor="#9EB0C4", line={"color": style.color, "width": style.width},
        )
        fig.add_annotation(text=str(count), x=int(right), y=int(top), xref="paper", yref="paper",
                           xshift=x, yshift=y - gap, xanchor="center", yanchor="middle", showarrow=False)
    fig.add_annotation(text="<b>Count</b>", x=int(right), y=int(top), xref="paper", yref="paper",
                       xshift=center, yshift=y + gap, xanchor="center", yanchor="middle", showarrow=False)


def dotplot(table, *, ids, clusters, method, page=0, palette=None, style=None, layout=None) -> go.Figure:
    """Build the dot plot with fixed size and p scales across all pages."""
    style = style or PlotStyle()
    layout = layout or plot_page(table, ids, clusters, page, dots=style)
    rows = layout.rows
    shown = ids[page * PAGE_SIZE:(page + 1) * PAGE_SIZE]
    y = rows.ID.map(dict(zip(shown, layout.positions, strict=True)))
    factor = 18 * style.scale / np.sqrt(layout.passing.Count.max())
    adjusted = method.lower() != "none"
    x = rows.Cluster.map({label: i for i, label in enumerate(clusters)}) if clusters else rows.GeneRatio
    fig = go.Figure()
    keep = rows.passes_filters
    fig.add_scatter(
        name="Passing filters", x=x[keep], y=y[keep], mode="markers",
        marker={"size": factor * np.sqrt(rows.loc[keep, "Count"]), "opacity": 1,
                "line": {"width": style.width, "color": style.color},
                **_p_scale(layout, rows[keep], adjusted, style)},
        text=_hover(rows[keep], adjusted), hovertemplate="%{text}<extra></extra>",
    )
    if clusters and not keep.all():
        fig.add_scatter(
            name="Outside cutoffs", x=x[~keep], y=y[~keep], mode="markers",
            marker={"symbol": "circle-open", "size": 9 * style.scale, "color": "#A6B4C4", "line_width": 1.3},
            text=_hover(rows[~keep], adjusted), hovertemplate="%{text}<br>Outside cutoffs<extra></extra>",
        )
    subtitle = "● Passing filters　 ○ Outside cutoffs　 Blank = not tested" if clusters else ""
    if clusters:
        ticks = _cluster_ticks(clusters, palette or {}, layout.angle)
        fig.update_xaxes(title="Gene clusters", tickmode="array", tickvals=list(range(len(clusters))),
                         ticktext=ticks, tickangle=layout.angle, range=[-.5, len(clusters) - .5])
    else:
        fig.update_xaxes(title="GeneRatio", rangemode="tozero")
    _count_key(fig, layout.passing.Count, factor, style, layout)
    _layout(fig, layout, style, subtitle)
    return fig


def bar_colors(clusters, palette, style):
    """Use the Clustering labels unless this figure has its own palette."""
    if style.palette in GROUP_SCALES[1:]:
        choices = getattr(colors.qualitative, style.palette)
        sequence = [choices[i % len(choices)] for i in range(len(clusters))]
    else:
        sequence = [(palette or {}).get(name, colors.qualitative.Plotly[i % 10])
                    for i, name in enumerate(clusters)]
    return sequence[::-1] if style.reverse else sequence


def _group_key(fig, layout, position):
    right = position.endswith("right")
    top = position.startswith("Top")
    fig.update_layout(
        # A container-anchored legend otherwise steals a side margin from the bars.
        margin_autoexpand=False,
        showlegend=position != "Hidden",
        legend={"orientation": "h", "xref": "container", "x": .99 if right else .01,
                "xanchor": "right" if right else "left", "yref": "paper",
                "y": 1 + 4 / layout.body if top else -(layout.bottom - 4) / layout.body,
                "yanchor": "bottom", "font": {"size": 11},
                "traceorder": "normal", "itemsizing": "constant"},
    )


def barplot(table, *, ids, clusters, method, page=0, palette=None, style=None, layout=None) -> go.Figure:
    """Horizontal overlap counts, in the same term and group order as the dot plot."""
    style = style or BarStyle(palette="Group colors" if clusters else SCALES[0])
    layout = layout or plot_page(table, ids, clusters, page, bars=style)
    shown = ids[page * PAGE_SIZE:(page + 1) * PAGE_SIZE]
    slots = max(len(clusters), 1)
    positions = dict(zip(shown, layout.positions, strict=True))
    spacing = (layout.heights - 4) / slots
    steps = dict(zip(shown, spacing, strict=True))
    fills = bar_colors(clusters, palette, style)
    adjusted = method.lower() != "none"
    fig = go.Figure()
    for i, label in enumerate(clusters or ("Gene List",)):
        rows = layout.rows.loc[layout.rows.Cluster == label] if clusters else layout.rows
        if rows.empty:
            continue
        step = rows.ID.map(steps)
        y = rows.ID.map(positions) + (i - (slots - 1) / 2) * step
        if clusters:
            marker = {"color": [fills[i] if keep else "rgba(0,0,0,0)" for keep in rows.passes_filters],
                      "line": {"color": fills[i], "width": style.width}}
        else:
            marker = {**_p_scale(layout, rows, adjusted, style),
                      "line": {"color": style.color, "width": style.width}}
        hover = [info if keep else info + "<br>Outside cutoffs"
                 for info, keep in zip(_hover(rows, adjusted), rows.passes_filters, strict=True)]
        fig.add_bar(
            name=_wrap(label, 18), x=rows.Count, y=y, width=step * style.thickness,
            orientation="h", marker=marker, text=rows.Count,
            textposition=style.count.lower() if style.count != "Hidden" else "none",
            textangle=0, textfont={"size": 11}, outsidetextfont={"color": "#263852"},
            cliponaxis=False, hovertext=hover, hovertemplate="%{hovertext}<extra></extra>",
        )
    subtitle = "Filled = passing　 Outline = outside cutoffs　 Blank = not tested" if clusters else ""
    _layout(fig, layout, style, subtitle)
    if clusters:
        _group_key(fig, layout, style.legend)
    maximum = table.loc[table.ID.isin(ids) & table.Cluster.isin(clusters), "Count"].max() if clusters else (
        layout.passing.Count.max()
    )
    fig.update_layout(barmode="overlay")
    fig.update_xaxes(title="Count", range=[0, maximum * (1.22 if style.count == "Outside" else 1.06)],
                     tickformat="d", dtick=1 if maximum <= 6 else None, nticks=6)
    return fig

