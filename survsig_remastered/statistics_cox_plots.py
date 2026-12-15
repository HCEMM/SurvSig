"""Session-local Cox figures. Style changes never depend on the estimator."""

from dataclasses import asdict, dataclass
from functools import partial
from io import BytesIO
from textwrap import fill

import numpy as np
import pandas as pd
import streamlit as st

from .analysis_data_cache import cache_analysis_data
from .cluster_survival import _RENDER_LOCK
from .plot_download import display_preview, plot_settings, render_plot_downloads
from .ssgsea_plots import group_color_settings
from .statistics_session import _revision

_INK = "#163752"
_BLUE = "#156790"


@dataclass(frozen=True)
class _Style:
    marker: float = 8.0
    border: float = 0.9
    edge: str = "#194462"
    line: float = 1.8
    font: int = 12


def _contrast(row):
    return f"{row.Contrast} vs {row.Reference}" if row.Reference else row.Contrast


def _forest(table: pd.DataFrame, style: _Style, colors: dict):
    """Align the two estimates on one row, followed by a block of clinical contrasts."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

    groups = []
    position = 0
    for (variable, level, _), group in table.groupby(["Variable", "Contrast", "Reference"], sort=False):
        label = fill(_contrast(group.iloc[0]), 30)
        name = group["Grouping annotation"].iat[0] if variable == "Cluster" and "Grouping annotation" in group else variable
        title = fill(name, 28)
        height = max(0.64 + 0.21 * (label + title).count("\n"), 0.37 * len(group))
        groups.append((position + height / 2, height, variable, level, title, label, group))
        position += height
    height = position + 1.34
    fig = Figure(figsize=(14, height), facecolor="white")
    ax = fig.add_axes([.382, .75 / height, .282, position / height])
    ax.set_ylim(position, 0)
    ax.set_xscale("log")
    ax.set_yticks([])
    ax.axvline(1, color="#64798B", ls="--", lw=1.1, zorder=1)

    def text(x, pos, label, *, bold=False, align="left"):
        fig.text(x, (.75 + position - pos) / height, label, ha=align, va="center", parse_math=False,
                 fontsize=style.font if bold else style.font - 1, weight="bold" if bold else "regular",
                 color=_INK if bold else "#384F68")

    text(.01, -.29, "Variable and contrast", bold=True)
    text(.266, -.29, "Model", bold=True)
    text(.683, -.29, "HR (95% CI)", bold=True)
    text(.992, -.29, "Wald p", align="right", bold=True)
    for i, (center, row_height, variable, level, title, label, group) in enumerate(groups):
        cluster = variable == "Cluster"
        color = colors[level] if cluster else colors["Covariates"]
        if i % 2:
            ax.axhspan(center - row_height / 2, center + row_height / 2, color="#F1F6FA", zorder=0)
        if i and not cluster and groups[i - 1][2] == "Cluster":
            ax.axhline(center - row_height / 2, color="#AEC5D5", lw=1)
        text(.01, center - .12 - .10 * label.count("\n"), title, bold=True)
        text(.01, center + .12 + .10 * title.count("\n"), label)
        for _, row in group.iterrows():
            raw = row.Model == "Unadjusted"
            y = center + (-.155 if raw else .155) if len(group) == 2 else center
            low, high = row["Lower 95% CI"], row["Upper 95% CI"]
            ax.hlines(y, low, high, color=color, lw=style.line, zorder=2)
            ax.scatter(row.HR, y, marker="o" if cluster else "s", s=style.marker**2,
                       color="white" if raw else color, edgecolors=color if raw else style.edge,
                       linewidths=max(1.4, style.border) if raw else style.border, zorder=3)
            text(.266, y, row.Model)
            text(.683, y, f"{row.HR:.3g} ({low:.3g} – {high:.3g})")
            text(.992, y, f'{row["Wald p"]:.3g}', align="right")
    ax.margins(x=.08)
    lo, hi = np.log10(ax.get_xlim())
    if hi - lo < 0.5:
        ticks = np.geomspace(10**lo, 10**hi, 5)
    else:
        step = max(1, int(np.ceil((hi - lo) / 5)))
        factors = [1, 2, 5] if hi - lo < 2 else [1]
        ticks = [f * 10.**k for k in range(int(np.floor(lo / step)) * step, int(np.ceil(hi)), step)
                 for f in factors if lo <= k + np.log10(f) <= hi]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.3g}"))
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color("#64798B")
    ax.tick_params(labelsize=style.font - 1, colors=_INK)
    ax.set_xlabel("Hazard ratio (log scale)", fontsize=style.font, color=_INK)
    return fig


def _schoenfeld(table, style, colors, title):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(9, 4.5), layout="constrained")
    ax = fig.subplots()
    ax.axhline(0, color="#64798B", ls="--", lw=1)
    ax.scatter(table.Time, table.Residual, s=style.marker**2, color=colors["Events"], alpha=.68,
               edgecolor=style.edge, linewidths=style.border)
    # Equal-frequency bins keep tied event times together, including at the extremes.
    bins = pd.qcut(table.Time, min(10, max(2, len(table) // 6)), duplicates="drop")
    means = table.groupby(bins, observed=True).mean()
    if len(means) > 1:
        ax.plot(means.Time, means.Residual, color=colors["Trend"], lw=style.line, label="Binned mean")
        ax.legend(frameon=False, fontsize=style.font - 1)
    ax.set_title(fill(title, 70), fontsize=style.font + 1, color=_INK, weight="bold", parse_math=False)
    ax.set_xlabel("Event time (months)", fontsize=style.font, color=_INK)
    ax.set_ylabel("Scaled Schoenfeld residual", fontsize=style.font, color=_INK)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=style.font - 1, colors=_INK)
    return fig


def cox_plot_bytes(table, colors, image_format, *, style=_Style(), title=""):
    from matplotlib import rc_context

    with _RENDER_LOCK, rc_context({"pdf.fonttype": 42, "font.family": "DejaVu Sans"}), BytesIO() as output:
        figure = _schoenfeld(table, style, colors, title) if title else _forest(table, style, colors)
        figure.savefig(output, format=image_format, dpi=150)
        return output.getvalue()


@cache_analysis_data(max_entries=3)
def _preview(_table, identity, colors, style, title):
    return cox_plot_bytes(_table, colors, "png", style=style, title=title)


def _settings(scope, diagnostic):
    default = _Style(marker=6., border=.5, edge="#FFFFFF") if diagnostic else _Style()
    keys = {k: f"{scope}:{k}" for k in asdict(default)}
    with plot_settings(f"{scope}:advanced"):
        marker = st.number_input("Marker size (pt)", 2., 16., default.marker, .5,
                                 key=keys["marker"], persist_state="page")
        border = st.number_input("Border width (pt)", 0., 4., default.border, .1,
                                 key=keys["border"], persist_state="page")
        edge = st.color_picker("Border color", default.edge, key=keys["edge"], persist_state="page")
        line = st.number_input("Trend width (pt)" if diagnostic else "95% CI width (pt)",
                               .1, 6., default.line, .1, key=keys["line"], persist_state="page")
        font = st.number_input("Font size (pt)", 9, 14, default.font, key=keys["font"], persist_state="page")
        st.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                  key=f"{scope}:reset", on_click=st.session_state.update,
                  args=({keys[k]: value for k, value in asdict(default).items()},))
    return _Style(marker, border, edge, line, font)


def _plot(table, palette, suffix, title=""):
    name = f"statistics_cox_{suffix}"
    scope = f"_{name}"
    image = st.container()
    with st.container(horizontal=True, vertical_alignment="center"):
        style = _settings(scope, bool(title))
        colors = group_color_settings(palette, field=suffix, scope=scope)
        # A deserialized frame may have a different internal block layout.
        # The same values must share the very first preview on a cache hit.
        png = _preview(table, _revision(table), colors, style, title)
        render_plot_downloads(
            {"Download PNG": f"{name}.png", "Download PDF": f"{name}.pdf"},
            key=scope, render_on_download={
                "Download PNG": lambda: png,
                "Download PDF": partial(cox_plot_bytes, table, colors, "pdf", style=style, title=title),
            },
        )
    image.image(display_preview(png), width="stretch")


@st.fragment
def render_cox_forest(estimates, palette, *, annotation=None):
    modes = ["Paired", "Adjusted", "Unadjusted", "Clinical only"]
    if "Adjusted" in estimates.Model.values:
        mode = st.segmented_control("Forest plot", modes, default="Paired", required=True,
                                    key="_statistics_cox_forest_mode", persist_state="page")
    else:
        mode = estimates.Model.iat[0]
        st.markdown(f"**{mode} forest plot**")
    keep = estimates.Model.ne("Clinical only") if mode == "Paired" else estimates.Model.eq(mode)
    table = estimates[keep]
    if annotation:
        table = table.assign(**{"Grouping annotation": annotation})
    colors = {level: palette.get(level, _BLUE) for level in table.loc[table.Variable.eq("Cluster"), "Contrast"]}
    if table.Variable.ne("Cluster").any():
        colors["Covariates"] = _BLUE
    _plot(table, colors, "forest")


@st.fragment
def render_ph_plot(diagnostics, residuals):
    labels = [f"{row.Variable} · {_contrast(row)}" for _, row in diagnostics.iterrows()]
    index = st.selectbox("Diagnostic contrast", range(len(labels)), format_func=labels.__getitem__,
                         key=f"_statistics_cox_ph_contrast:{tuple(labels)!r}")
    row = diagnostics.iloc[index]
    table = residuals[["Time", row.Term]].rename(columns={row.Term: "Residual"})
    _plot(table, {"Events": _BLUE, "Trend": "#D23932"}, "schoenfeld",
          title=f'{labels[index]}   ·   PH p = {row["PH p"]:.3g}')
