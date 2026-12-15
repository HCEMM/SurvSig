"""Full-data, fixed camera scatter plots for high point counts."""

from functools import partial
from io import BytesIO
from math import ceil, sqrt
from pathlib import Path
from time import monotonic

import numpy as np
import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS
from .cluster_colors import cluster_color_menu
from .cluster_survival import _RENDER_LOCK
from .plot_download import render_plot_downloads
from .scatter_settings import scatter_menu


def _figure(points, labels, colors, style, title):
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    three_d = points.shape[1] == 3
    fig = Figure(figsize=(8, 5.4))
    ax = fig.add_subplot(projection="3d" if three_d else None)
    if title:
        fig.suptitle(title, x=.06, ha="left", color="#002F5C", weight="bold", fontsize=13)

    groups = tuple(colors)
    longest = max(map(len, groups))
    columns = min(9, max(1, 84 // (longest + 5)))
    rows = ceil(len(groups) / columns)
    if rows <= 5 and longest <= 60:
        handles = [Line2D([], [], linestyle="none", marker="o", markersize=7, color=colors[group],
                          label=group) for group in groups]
        fig.legend(handles=handles, loc="lower center", ncols=columns, frameon=False, handlelength=1,
                   handletextpad=.4, columnspacing=1.2, fontsize=9, labelcolor="#264B68")
    else:
        # A large number of custom groups would hide the point cloud.
        rows = 1
        fig.text(.5, .025, f"{len(groups):,} groups · legend omitted for space",
                 ha="center", color="#264B68", fontsize=9)
    fig.subplots_adjust(left=.10 if not three_d else .02, right=.97,
                        top=.89 if title else .96, bottom=.105 + .046 * rows)
    if three_d:
        ax.view_init(elev=style.elevation, azim=style.azimuth)
        ax.set_box_aspect((1, 1, 1), zoom=1.1)
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.set_pane_color((.96, .98, 1., 1.))
            axis.set_major_locator(MaxNLocator(nbins=5))
    else:
        ax.set_axisbelow(True)
        ax.grid(color="#DFEAF3", linewidth=.7)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#64809A")
    ax.tick_params(labelsize=9, colors="#254664")
    for axis in "xyz"[:points.shape[1]]:
        getattr(ax, f"set_{axis}label")(axis, color="#254664")
    diameter = style.marker_size or max(3., 7 * sqrt(1000 / len(points)))
    ax.scatter(
        *points.T, c=[colors[label] for label in labels], s=(.75 * diameter)**2,
        edgecolors=style.outline_color if style.outline else "none",
        linewidths=.75 * style.outline_width if style.outline else 0.,
        alpha=style.opacity, **({"depthshade": False} if three_d else {}),
    )
    return fig


def _render(points, labels, colors, style, title, *, fmt="png", preview=False):
    from matplotlib import rc_context

    # Matplotlib settings are global. Use the same lock as KM and Cox exports.
    with _RENDER_LOCK, rc_context({"font.family": "DejaVu Sans", "text.parse_math": False,
                                   "pdf.fonttype": 42, "svg.fonttype": "none"}):
        fig = _figure(points, labels, colors, style, None if preview else title)
        with BytesIO() as data:
            fig.savefig(data, format=fmt, dpi=135 if preview else 240)
            return data.getvalue()


@st.fragment
def show_static_scatter(key, revision, embedding, labels, subject, colors, filename, *, annotation=None):
    dimensions = embedding.shape[1]
    title = f"Samples by {annotation}" if annotation else f"{subject.capitalize()} clusters"
    preview = st.container()
    with st.container(horizontal=True, vertical_alignment="center"):
        style = scatter_menu(subject, static_dimensions=dimensions)
        cluster_color_menu(subject, colors)
        # Freeze the visible coordinates, colors and camera for deferred downloads.
        render = partial(_render, np.array(embedding, copy=True), tuple(map(str, labels)),
                         dict(colors), style, title)
        formats = ("png", "pdf", "svg") if dimensions == 3 else ("png", "pdf")
        render_plot_downloads(
            {f"Download {fmt.upper()}": Path(filename).with_suffix("." + fmt) for fmt in formats},
            key=f"scatter-{dimensions}d:{subject}",
            render_on_download={f"Download {fmt.upper()}": partial(render, fmt=fmt) for fmt in formats},
        )
    # Keep one preview in the same slot and lifetime as the interactive chart.
    identity = ("static-scatter-v1", revision, tuple(colors.items()), style)
    cached = st.session_state.get(key)
    if cached is None or cached[0] != identity or monotonic() - cached[3] >= ML_CACHE_TTL_SECONDS:
        cached = identity, render(preview=True), None, monotonic()
        st.session_state[key] = cached
    preview.image(cached[1], width="stretch", alt=f"{title} in {dimensions}D")
    caption = f"Static {dimensions}D view · all {len(embedding):,} points."
    if dimensions == 3:
        caption += " Adjust the camera under Plot advanced settings."
    preview.caption(caption)
