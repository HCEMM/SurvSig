"""Descriptive sample overlaps and effect rankings from existing association results."""

import numpy as np
import pandas as pd
from plotly.colors import hex_to_rgb

from .statistics_plots_figures import PlotStyle, _format, _plot, _text

_DEFAULT_STYLE = PlotStyle()


def sankey_counts(tracks: pd.DataFrame) -> tuple[pd.DataFrame, ...]:
    """Pool adjacent links over *one* common set of complete annotation rows."""
    tracks = tracks.dropna().astype("string")
    return tuple(
        pd.crosstab(tracks[left], tracks[right])
        for left, right in zip(tracks, tracks.columns[1:])
    )


def _short(text, limit):
    return _text(text if len(text) <= limit else text[:limit - 1] + "…")


def sankey_plot(*counts, colors, style=_DEFAULT_STYLE, opacity=.42, link_color="Source", labels="Auto"):
    """Identify each node by field and level, including repeated labels across stages."""
    fields = list(colors)
    n = int(counts[0].to_numpy().sum())
    fig = _plot("Sample overlap", f"n = {n:,}", style)
    fig.update_layout(margin_t=92, margin_l=17, margin_r=17, showlegend=False)
    node_id, node_colors, names, details = {}, [], [], []
    totals = [counts[0].sum(axis=1), *(table.sum(axis=0) for table in counts)]
    for i, (field, sizes) in enumerate(zip(fields, totals, strict=True)):
        fig.add_annotation(
            text=f"<b>{_short(field, 16)}</b>", x=i / (len(fields) - 1), y=1,
            xref="paper", yref="paper", xanchor=("left" if i == 0 else "right" if i == len(counts) else "center"),
            yanchor="bottom", yshift=6, showarrow=False,
        )
        # A long label also hides the count on its peers, keeping that stage consistent.
        compact = len(fields) == 3 and any(
            len(str(level)) + 3 + len(str(size)) > 9 for level, size in sizes.items() if size
        )
        for level, size in sizes.items():
            if not size:
                continue
            level = str(level)
            node_id[field, level] = len(node_colors)
            node_colors.append(colors[field][level])
            # The middle and right labels face one another in three-stage plots.
            # Keep full level names, stage names and counts in the hovers.
            limit = 18 if len(fields) == 2 else (7 if labels == "Auto" and compact else 11)
            name = _short(level, limit)
            numbered = f"{name} · {size}"
            names.append({"Auto": name if compact else numbered, "Name and n": numbered,
                          "Name": name, "Hidden": ""}[labels])
            details.append([_text(field), _text(level), 100 * size / n])

    sources, targets, values, links, ribbons = [], [], [], [], []
    for i, table in enumerate(counts):
        x, y = fields[i:i + 2]
        for a, b in zip(*np.nonzero(table.to_numpy()), strict=True):
            left, right = str(table.index[a]), str(table.columns[b])
            value = int(table.iat[a, b])
            source, target = node_id[x, left], node_id[y, right]
            sources.append(source)
            targets.append(target)
            values.append(value)
            links.append([_text(left), _text(right), 100 * value / totals[i].loc[left], 100 * value / n])
            color = node_colors[source if link_color == "Source" else target]
            r, g, b = hex_to_rgb(color)
            ribbons.append(f"rgba({r},{g},{b},{opacity})")
    fig.add_sankey(
        arrangement="snap", valueformat=",d",
        textfont_size=max(9, style.font - 1) if labels == "Auto" and len(fields) == 3 else style.font,
        node={
            "label": names, "customdata": details, "color": node_colors, "thickness": 16, "pad": style.font + 3,
            "line_width": 0, "hovertemplate": ("<b>%{customdata[0]} · %{customdata[1]}</b>"
                                        "<br>%{value} samples (%{customdata[2]:.1f}%)<extra></extra>"),
        },
        link={
            "source": sources, "target": targets, "value": values, "color": ribbons, "customdata": links,
            "hovertemplate": ("<b>%{customdata[0]} → %{customdata[1]}</b><br>%{value} samples"
                           "<br>%{customdata[2]:.1f}% of source · %{customdata[3]:.1f}% of total<extra></extra>"),
        },
    )
    return fig


def ranking_plot(table, colors, *, bubble=True, style=_DEFAULT_STYLE, max_n=None):
    """One effect measure per panel. The plotted order does not change the global BH family."""
    effect = table.Effect.iloc[0]
    fig = _plot("Association ranking", effect, style)
    # Reserve the same modebar strip as the adjacent Sankey, also on narrow screens.
    fig.update_layout(margin_t=92)
    positions = np.arange(len(table))
    values = table["Effect size"].to_numpy(dtype=float)
    n = table.N.to_numpy(dtype=int)
    adjusted = table["BH p"].to_numpy(dtype=float)
    # Cap only the visual scale. All hover labels use original numeric results.
    score = -np.log10(np.maximum(adjusted, 1e-4))
    legend = {
        "title": {"text": "BH p", "side": "top"}, "tickvals": [0, 1, 2, 3, 4],
        "ticktext": ["1", ".1", ".01", ".001", "≤.0001"], "thickness": 11,
        "outlinewidth": 0, "tickfont_size": style.font - 1,
    }
    if style.legend == "Below":
        legend.update(orientation="h", x=.5, xanchor="center", y=0, yanchor="top", ypad=4 * style.font)
    marker = {"color": score, "cmin": 0, "cmax": 4, "colorscale": list(colors.values()),
                  "showscale": style.legend != "Hidden", "colorbar": legend}
    labels = [f"{_short(var, 20)} · {size:,}" for var, size in zip(table.Variable, n, strict=True)]
    hover = []
    for var, size, estimate, raw, bh, note in zip(
        table.Variable, n, values, table.p, adjusted, table.Note, strict=True,
    ):
        caption = f"<br>{_text(note)}" if pd.notna(note) and note else ""
        hover.append(f"<b>{_text(var)}</b> · n = {size:,}<br>{effect} {_format(estimate, 4)}"
                     f"<br>p {_format(raw)} · BH p {_format(bh)}{caption}")
    options = {"x": values, "y": positions, "showlegend": False, "customdata": hover,
                   "hovertemplate": "%{customdata}<extra></extra>"}
    if bubble:
        # Plotly uses diameter by default. A square root makes bubble area proportional to N.
        maximum = max_n or n.max()
        diameter = style.marker or min(28, max(10, (style.height - 155) / len(n) * .68))
        marker.update(size=diameter * np.sqrt(n / maximum), opacity=style.opacity,
                      line={"width": style.width, "color": style.color})
        fig.add_scatter(mode="markers", marker=marker, **options)
    else:
        fig.add_bar(orientation="h", width=.55, marker=marker, **options)
    if style.show_values:
        fig.update_xaxes(domain=[0, .8])
        fig.add_annotation(x=1, y=1, xref="paper", yref="paper", xanchor="right",
                           yanchor="bottom", text="<b>BH p</b>", showarrow=False)
        for i, p in enumerate(adjusted):
            fig.add_annotation(x=1, y=i, xref="paper", xanchor="right", text=_format(p), showarrow=False)
    fig.update_xaxes(title=effect, rangemode="tozero", showgrid=True, gridcolor="#E2E9F2",
                     zeroline=True, zerolinecolor="#B7C7DA")
    fig.update_yaxes(tickvals=positions, ticktext=labels, range=[len(table) - .5, -.5],
                     zeroline=False, showgrid=False)
    return fig
