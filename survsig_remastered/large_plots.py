"""Static rendering of dense expression and NES views without sending per-point traces to the browser."""

from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
from math import ceil
from pickle import dumps
from textwrap import fill
from time import monotonic

import numpy as np
import streamlit as st

from .cache_policy import ML_CACHE_TTL_SECONDS

_INK = "#263852"
_GRID = "#E2E9F2"
_CACHE = "_dense_plot_previews"


@dataclass(frozen=True, eq=False)
class DensePlot:
    """A plot snapshot. Groups carry display labels, colors and integer row positions only."""

    kind: str
    y: np.ndarray
    y_label: str
    groups: tuple
    x: np.ndarray | None = None
    x_label: str = ""
    title: str = ""
    sets: tuple = ()
    limits: tuple = ()
    trend: tuple = ()
    note: str = ""
    corner: tuple = ()
    brackets: tuple = ()
    thresholds: tuple = ()
    reference: tuple = ()
    excluded: bool = False
    legend: bool = True
    size: float = 0.
    width: float = .6
    color: str = "#ffffff"
    opacity: float = .72
    violin: bool = True
    height: int = 420
    font: int = 13
    elbow_rank: int | None = None
    elbow_points: tuple = ()

    @property
    def automatic_size(self):
        return 4. if len(self.y) <= 2500 else 3.


def density(values, order=None):
    """Match the bandwidth of the jitter plot using a bounded Gaussian grid."""
    from scipy.ndimage import gaussian_filter1d

    grid = np.arange(513)
    position = (values - values.min()) / np.ptp(values) * grid[-1]
    histogram = np.bincount(np.rint(position).astype(int), minlength=len(grid))
    sd = (position if order is None else position[order]).std(ddof=1)
    q1, q3 = np.percentile(position, [25, 75], method="hazen")
    bandwidth = max(1.059 * min(sd, (q3 - q1) / 1.349) * len(values) ** -.2, grid[-1] / 100)
    curve = gaussian_filter1d(histogram.astype(float), bandwidth, mode="constant")
    return grid, position, curve


def _color(color):
    # Plotly qualitative palettes use CSS rgb() strings, user colors are HEX.
    if color.startswith("rgb("):
        return tuple(float(value) / 255 for value in color[4:-1].split(","))
    return color


def _points(ax, plot, x, y, color, *, label=None, hollow=False):
    # Line2D reuses a single circle path for the entire series.
    edge = plot.color if not hollow or plot.color != "#000000" else color
    ax.plot(x, y, ls="none", marker="o", markersize=.75 * (plot.size or plot.automatic_size),
            markerfacecolor="none" if hollow else _color(color), markeredgecolor=_color(edge),
            markeredgewidth=.75 * (max(.9, plot.width) if hollow else plot.width),
            color=_color(color), label=label, alpha=plot.opacity, zorder=3)


def _violin(ax, position, values, color, *, violin=True):
    values = values[np.isfinite(values)]
    if not len(values):
        return
    if violin and np.ptp(values):
        grid, _, curve = density(values)
        envelope = .38 * curve / curve.max()
        ax.fill_betweenx(np.linspace(values.min(), values.max(), len(grid)),
                         position-envelope, position+envelope, facecolor=_color(color),
                         edgecolor=_color(color), alpha=.28, linewidth=1.2)
    q1, median, q3 = np.percentile(values, [25, 50, 75], method="hazen")
    fence = 1.5 * (q3 - q1)
    inside = values[(values >= q1 - fence) & (values <= q3 + fence)]
    if len(inside):
        ax.vlines(position, inside.min(), inside.max(), color=_INK, linewidth=.9, zorder=4)
    width = .095 if violin else .45
    ax.bar(position, q3-q1, bottom=q1, width=width, color="white", alpha=.85 if violin else .52,
           edgecolor=_INK, linewidth=.9, zorder=4)
    ax.hlines(median, position-width/2, position+width/2, color=_INK, linewidth=1.6, zorder=5)


def _distributions(ax, plot, ticks, angle):
    offsets = np.random.default_rng(42).uniform(-.15, .15, len(plot.y))
    if plot.sets:
        for i, (_, color) in enumerate(plot.sets):
            values = plot.y[:, i]
            _violin(ax, i, values, color)
            if not plot.groups:
                _points(ax, plot, i + offsets, values, color)
        for label, color, rows in plot.groups:
            x = np.arange(len(plot.sets))[:, None] + offsets[rows]
            _points(ax, plot, x.ravel(), plot.y[rows].T.ravel(), color, label=label)
    else:
        for i, (_, color, rows) in enumerate(plot.groups):
            values = plot.y[rows]
            _violin(ax, i, values, color, violin=plot.violin)
            _points(ax, plot, i + offsets[rows], values, color)
    ax.set_xlim(-.55, len(ticks)-.45)
    ax.set_xticks(np.arange(len(ticks)), ticks, rotation=angle, fontsize=(9 if angle else 10)*plot.font/13)
    if plot.note:
        ax.text(.5, 1.04 + .055*len(plot.brackets), plot.note, transform=ax.transAxes,
                ha="center", va="bottom", fontsize=9)
    for i, row in enumerate(plot.brackets):
        level = 1.025 + .055*i
        transform = ax.get_xaxis_transform()
        for left, right, stars in row:
            ax.plot([left, left, right, right], [level-.015, level, level, level-.015],
                    transform=transform, lw=.9, color=_INK, clip_on=False)
            ax.text((left+right)/2, level, stars, transform=transform, ha="center", va="bottom", fontsize=10)


def _scatter(ax, plot):
    if plot.trend:
        ax.plot(*plot.trend, ls="--", lw=1.6, color="red", label="Linear trend", zorder=4)
    for name, color, rows in plot.groups:
        hollow = plot.excluded and name == "Intermediate"
        label = f"{name} (excluded)" if hollow else name
        _points(ax, plot, plot.x[rows], plot.y[rows], color,
                label=label if plot.legend else None, hollow=hollow)
    if plot.note and plot.corner:
        a, b = plot.corner
        ax.text(.025 + .95*a, .025 + .95*b, plot.note, transform=ax.transAxes, ha="right" if a else "left",
                va="top" if b else "bottom", fontsize=11, zorder=5,
                bbox=dict(facecolor="white", alpha=.9, edgecolor="none", pad=4))
    if plot.kind == "jitter":
        ax.xaxis.set_visible(False)
    for i, threshold in enumerate(plot.thresholds):
        color = "green" if len(plot.thresholds) == 2 and not i else "red"
        ax.axhline(threshold, lw=1.5, ls="--", color=color if plot.kind == "jitter" else "#42566E", zorder=5)
    if plot.elbow_points:
        ranks, scores = zip(*plot.elbow_points, strict=True)
        ax.scatter(ranks, scores, s=max(9., plot.size + 4)**2, facecolors="none",
                   edgecolors=_INK, linewidths=1.6, zorder=6)
    if plot.limits:
        ax.set_xlim(*plot.limits[0])
        ax.set_ylim(*plot.limits[1])
    if plot.reference:
        position, text = plot.reference
        if plot.kind == "ranking":
            label = f"K · Elbow = {position:,}" if position == plot.elbow_rank else text
            lines = [(position, label, "#0069AB")]
            if plot.elbow_rank is not None and plot.elbow_rank != position:
                lines.append((plot.elbow_rank, f"Elbow = {plot.elbow_rank:,}", "#CC304D"))
            for i, (rank, label, color) in enumerate(lines):
                ax.axvline(rank, lw=1.3, ls="--", color=color, zorder=4)
                ax.text(rank, .98 - .1*i, f" {label} ", transform=ax.get_xaxis_transform(),
                        ha="right" if rank > len(plot.y)/2 else "left", va="top", fontsize=10, color=color,
                        bbox=dict(facecolor="white", alpha=.85, edgecolor="none", pad=1), zorder=5)
        else:
            ax.axhline(position, lw=1.3, ls="--", color="#42566E")
            ax.text(.99, position, text, transform=ax.get_yaxis_transform(), ha="right",
                    va="bottom", fontsize=10, bbox=dict(facecolor="white", alpha=.85, edgecolor="none"), zorder=5)
            if plot.x.min() < 0 < plot.x.max():
                ax.axvline(0, color="#B7C7DA", lw=.9, zorder=1)


def _figure(plot):
    from matplotlib.figure import Figure

    ticks = []
    if plot.kind == "groups":
        ticks = [f"{label}\nn={len(rows):,}" for label, _, rows in plot.groups]
    if plot.sets:
        ticks = [str(label) for label, _ in plot.sets]
    angle = 90 if len(ticks) > 10 or any(len(label.partition("\n")[0]) > 75 / len(ticks) for label in ticks) else 0
    if angle:
        ticks = [fill(label.replace("\n", " "), 48) for label in ticks]
    finder = plot.kind in {"ranking", "effect"}
    width = min(32., max(9., .26 * len(ticks))) if ticks else 8. if finder else 5.85
    height = 4.15 if ticks or finder else width
    height *= plot.height / 420
    bottom = .68 if ticks or plot.x_label else .20
    if angle:
        bottom = .25 + max(len(line) for name in ticks for line in name.splitlines()) * .102
    if plot.x_label:
        bottom += .20 * fill(plot.x_label, 57).count("\n")
    title = fill(plot.title, 55)
    top = .32 + .24*len(plot.brackets) + .28*bool((ticks or finder) and plot.note) + .32*len(title.splitlines())
    labels = [str(label) for label, _, _ in plot.groups] if plot.legend else []
    if plot.trend:
        labels.insert(0, "Linear trend")
    if plot.excluded and "Intermediate" in labels:
        labels[labels.index("Intermediate")] += " (excluded)"
    columns = max(1, int(width // (max((min(35, len(label)) for label in labels), default=0) * .082 + .52)))
    lines = [fill(label, 35) for label in labels]
    legend_height = (.26 * ceil(len(labels) / columns) + .12
                     + .17 * sum(line.count("\n") for line in lines)) if labels else 0.
    left = .96 + .20 * fill(plot.y_label, 42).count("\n")
    if plot.font != 13:
        scale = max(1., plot.font / 13)
        left, top, bottom = left * scale, top * scale, bottom * scale
    total_width = width+left+.29
    total_height = height + top + bottom + legend_height
    fig = Figure(figsize=(total_width, total_height))
    ax = fig.add_axes([left/total_width, (bottom+legend_height)/total_height,
                       width/total_width, height/total_height])
    ax.yaxis.grid(True, color=_GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#BDCEE0")
    ax.tick_params(length=0, pad=6)
    if title:
        fig.suptitle(title, fontsize=plot.font, fontweight="bold")
    if finder and plot.note:
        ax.text(.5, 1.035, plot.note, transform=ax.transAxes, ha="center", va="bottom", fontsize=10)
    ax.set_ylabel(fill(plot.y_label, 42))
    ax.set_xlabel(fill(plot.x_label, 57))
    if ticks:
        _distributions(ax, plot, ticks, angle)
    else:
        _scatter(ax, plot)
    if labels:
        handles = ax.lines[:len(labels)]
        fig.legend(handles, lines, loc="lower center",
                   ncols=columns, frameon=False, handletextpad=.45, columnspacing=1.0,
                   handlelength=1.3, markerscale=1.5, fontsize=9)
    return fig


def render_image(plot: DensePlot, fmt: str, *, preview=False) -> bytes:
    """Draw the same snapshot at screen resolution, high-resolution PNG or vector PDF."""
    from matplotlib import rc_context
    from .cluster_survival import _RENDER_LOCK

    with _RENDER_LOCK, rc_context({"font.family": "DejaVu Sans", "font.size": 11 * plot.font/13, "pdf.fonttype": 42,
                                  "text.color": _INK, "axes.labelcolor": _INK, "text.parse_math": False,
                                  "xtick.color": _INK, "ytick.color": _INK}):
        fig = _figure(plot)
        w, h = fig.get_size_inches()
        dpi = min(128., 1460 / w, 2250 / h) if preview else min(208., (16_000_000/(w*h))**.5)
        with BytesIO() as data:
            options = {"pil_kwargs": {"compress_level": 2}} if preview else {}
            fig.savefig(data, format=fmt, dpi=dpi, **options)
            return data.getvalue()


def preview_image(plot: DensePlot) -> bytes:
    """Use complete geometry and display settings as the key. Retain at most six 2 MiB PNGs."""
    # Hash plain data, never the class object, which can change across Streamlit hot reloads.
    key = sha256(dumps(vars(plot), protocol=5)).digest()
    cache = st.session_state.setdefault(_CACHE, {})
    now = monotonic()
    for old, (created, _) in list(cache.items()):
        if now - created >= ML_CACHE_TTL_SECONDS:
            del cache[old]
    if key in cache:
        cache[key] = cache.pop(key)
        return cache[key][1]
    image = render_image(plot, "png", preview=True)
    if len(image) <= 2 * 1024**2:
        if len(cache) >= 6:
            del cache[next(iter(cache))]
        cache[key] = now, image
    return image


def show_preview(panel, plot: DensePlot) -> None:
    panel.image(preview_image(plot), width="stretch")
    panel.caption(f"Static preview · {plot.y.size:,} points · all observations retained")
