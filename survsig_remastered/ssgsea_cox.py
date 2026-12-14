"""One applied multivariable Cox model per survival view and session."""

from contextlib import nullcontext
from dataclasses import asdict, dataclass
from functools import partial
from io import BytesIO
from math import ceil, floor, log10
from textwrap import fill
from time import monotonic

import numpy as np
import pandas as pd
import streamlit as st

from .analysis_data_cache import cache_analysis_data
from .cache_policy import ML_CACHE_TTL_SECONDS
from .cluster_survival import _RENDER_LOCK
from .cohort import CohortData
from .numerical_cache import _content_key
from .plot_download import display_preview, plot_settings, render_plot_downloads
from .results_export import CsvResult
from .ssgsea_cox_model import AGE_FIELDS, _fields, fit_cox, prepare_cox_data, variable_label
from .ssgsea_plots import panels
from .survival_settings import SurvivalScope


@dataclass(frozen=True)
class _AppliedCox:
    identity: tuple
    result: pd.DataFrame
    saved: float


@dataclass(frozen=True)
class ForestStyle:
    marker_size: float = 0.
    border_width: float = 1.
    ci_width: float = 1.8
    marker_color: str = "#156790"
    border_color: str = "#156790"
    ci_color: str = "#156790"


_DEFAULT_STYLE = ForestStyle()


def clear_cox(*, scope: SurvivalScope = "ssgsea") -> None:
    """Require an explicit fit after the parent analysis is cleared."""
    st.session_state.pop(f"_{scope}_cox_applied", None)


def cox_is_current(*, scope: SurvivalScope = "ssgsea") -> bool:
    """Check the model lifetime even when its view is hidden."""
    applied = st.session_state.get(f"_{scope}_cox_applied")
    if isinstance(applied, _AppliedCox) and monotonic() - applied.saved < ML_CACHE_TTL_SECONDS:
        return True
    clear_cox(scope=scope)
    return False


def _forest_figure(result, style=_DEFAULT_STYLE):
    from matplotlib.figure import Figure
    from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullLocator

    labels = [
        fill(f"{level} vs {ref}" if ref else level, width=34)
        for level, ref in zip(result["Contrast"], result["Reference"], strict=True)
    ]
    heights = np.array([0.60 + 0.20 * label.count("\n") for label in labels])
    extent = heights.sum()
    centers = extent - heights.cumsum() + heights / 2
    height = extent + 1.22
    figure = Figure(figsize=(13, height), facecolor="white")
    axis = figure.add_axes([0.325, 0.72 / height, 0.316, extent / height])
    axis.set_ylim(0, extent)
    axis.set_yticks([])
    axis.set_xscale("log")
    axis.axvline(1, color="#687B8F", ls="--", lw=1.2, zorder=1)
    axis.hlines(centers, result["Lower 95% CI"], result["Upper 95% CI"], color=style.ci_color, lw=style.ci_width)
    # Matplotlib expects an area in pt². Preserve the exact original area on automatic sizing.
    axis.scatter(result.HR, centers, marker="s", s=style.marker_size**2 or 58, color=style.marker_color,
                 edgecolors=style.border_color, linewidths=style.border_width, zorder=3)
    axis.spines[["left", "right", "top"]].set_visible(False)
    axis.spines["bottom"].set_color("#687B8F")
    axis.tick_params(labelsize=11, colors="#243950")
    axis.set_xlabel("Hazard ratio (log scale)", fontsize=12, color="#243950", labelpad=5)
    lower, upper = axis.get_xlim()
    if upper / lower < 5:
        ticks = MaxNLocator(nbins=4).tick_values(lower, upper)
    else:
        decades = log10(upper) - log10(lower)
        step = max(1, ceil(decades / 5))
        factors = [1, 2, 5] if decades < 2 else [1]
        powers = range(floor(log10(lower) / step) * step, ceil(log10(upper)), step)
        ticks = [f * 10.0**k for k in powers for f in factors]
    axis.xaxis.set_major_locator(FixedLocator(sorted({x for x in ticks if lower <= x <= upper})))
    axis.xaxis.set_minor_locator(NullLocator())
    axis.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.4g}"))

    def text(x, y, label, *, bold=False, align="left"):
        figure.text(
            x, y / height, label, ha=align, va="center", parse_math=False,
            fontsize=12 if bold else 11.5, weight="bold" if bold else "regular",
            color="#243950" if bold else "#384F68",
        )

    text(0.018, height - 0.27, "Covariate and contrast", bold=True)
    text(0.675, height - 0.27, "HR (95% CI)", bold=True)
    text(0.981, height - 0.27, "Wald p", align="right", bold=True)
    for i, (center, label) in enumerate(zip(centers, labels, strict=True)):
        row = result.iloc[i]
        y = center + 0.72
        text(0.018, y + 0.12 + 0.10 * label.count("\n"), row.Variable, bold=True)
        text(0.018, y - 0.11, label)
        interval = f'{row.HR:.3g} ({row["Lower 95% CI"]:.3g} – {row["Upper 95% CI"]:.3g})'
        text(0.675, y, interval)
        text(0.981, y, f'{row["Wald p"]:.3g}', align="right")
    return figure


def forest_bytes(result: pd.DataFrame, image_format: str, style: ForestStyle = _DEFAULT_STYLE) -> bytes:
    """Render the fitted table without accessing input samples or the estimator."""
    from matplotlib import rc_context

    # Share the lock with deferred KM downloads. Matplotlib's rc state is global.
    with _RENDER_LOCK, rc_context({"pdf.fonttype": 42}), BytesIO() as output:
        _forest_figure(result, style).savefig(output, format=image_format, dpi=150)
        return output.getvalue()


@cache_analysis_data(max_entries=2)
def _forest_preview(result, style):
    return forest_bytes(result, "png", style)


def _forest_settings(scope):
    defaults = asdict(_DEFAULT_STYLE)
    keys = {name: f"{scope}_{name}:forest" for name in defaults}
    with plot_settings(f"{scope}_plot_settings:forest"):
        size = st.number_input("Marker size (pt)", 0., 18., defaults["marker_size"], .5, format="%.1f",
                               key=keys["marker_size"], persist_state="page")
        st.caption("Size 0 uses automatic sizing (7.6 pt).")
        border = st.number_input("Border width (pt)", 0., 5., defaults["border_width"], .1, format="%.1f",
                                 key=keys["border_width"], persist_state="page")
        ci = st.number_input("95% CI width (pt)", .1, 8., defaults["ci_width"], .1, format="%.1f",
                             key=keys["ci_width"], persist_state="page")
        with st.container(horizontal=True):
            colors = {
                name: st.color_picker(label, defaults[name], key=keys[name], persist_state="page")
                for name, label in (("marker_color", "Marker color"), ("border_color", "Border color"),
                                    ("ci_color", "CI color"))
            }
        st.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                  key=f"{scope}_marker_reset:forest", on_click=st.session_state.update,
                  args=({keys[name]: value for name, value in defaults.items()},))
    return ForestStyle(marker_size=size, border_width=border, ci_width=ci, **colors)


@st.fragment
def _show_forest(result, scope):
    """Redraw the fitted estimates without changing model state or the CSV."""
    preview = st.container()
    with st.container(horizontal=True, vertical_alignment="center"):
        style = _forest_settings(scope)
        png = _forest_preview(result, style)
        render_plot_downloads(
            {"Download PNG": f"{scope}_forest.png", "Download PDF": f"{scope}_forest.pdf"},
            key=f"{scope}_cox", render_on_download={
                "Download PNG": lambda: png,
                "Download PDF": partial(forest_bytes, result, "pdf", style),
            },
        )
    preview.image(display_preview(png), width="stretch")


def _reference_selectors(frame, selected, key, label, *, complete_cases=False):
    categorical = [field for field in selected if field not in AGE_FIELDS]
    if len(categorical) < len(selected):
        st.caption("Age is modeled continuously, per year.")
    if not categorical:
        return {}
    st.markdown("**Reference levels**")
    st.caption("Counts reflect the complete cases used for fitting." if complete_cases else
               "Counts are shown before restricting the model to complete cases.")
    panel = st.container(horizontal=True)
    references = {}
    for field in categorical:
        values = frame[field]
        counts = values.value_counts()
        levels = counts.index.tolist()
        references[field] = panel.selectbox(
            label(field), levels, index=levels.index(values.mode().iat[0]), width=208,
            format_func=lambda level, n=counts: f"{level} (n={n[level]})",
            persist_state="page", key=f"{key}:reference:{field}:{levels!r}",
        )
    return references


@cache_analysis_data(max_entries=2)
def _prepare_inputs(identity, minimum, _data, _rows):
    """Two private entries shared by Single Gene and ssGSEA under the analysis TTL."""
    return prepare_cox_data(_data, _rows, minimum)


def _cached_inputs(data, rows, minimum):
    # Reuse across style changes and model drafts. Only source columns involved
    # in the screening and each exact assignment after exclusions affect it.
    sources, filtered = _fields(data)
    fields = [name for name in sources.values() if name != "Cluster" and name in data.annotations]
    identity = (data.cohort, data.endpoint, data.cache_token, tuple(sources.items()), filtered,
                _content_key(rows[["Time", "Status"]]), _content_key(rows.Cluster.to_numpy(dtype=str)),
                _content_key(data.annotations[fields]))
    return _prepare_inputs(identity, minimum, data, rows)


def render_cox(
    data: CohortData, rows: pd.DataFrame, revision: str, exports: dict[str, CsvResult],
    *, scope: SurvivalScope = "ssgsea",
) -> pd.Index | None:
    """Export a matching model and return its complete cases only after an explicit fit."""
    export = f"{scope}_cox.csv"
    exports.pop(export, None)
    applied_key = f"_{scope}_cox_applied"
    group_label = "Expression group" if scope == "gene" else "ssGSEA group"
    label = partial(variable_label, group_label=group_label)
    st.subheader("Multivariable Cox model", anchor=False)
    key = f"{scope}_cox:{data.cohort}:{data.endpoint}:{revision}"
    settings = st.popover("Model settings", icon=":material/tune:", key=f"{scope}_cox_model_settings")
    minimum = settings.number_input(
        "Minimum samples per category", min_value=1, max_value=10, value=3, persist_state="page", key=f"{key}:minimum",
    )
    inputs = _cached_inputs(data, rows, minimum)
    if inputs.filtered:
        settings.caption(
            "Categories below this size are treated as missing for "
            + ", ".join(map(label, inputs.filtered)) + "."
        )
    if "Cluster" not in inputs.options:
        name = "expression" if scope == "gene" else "ssGSEA"
        st.info(f"Fewer than two {name} groups meet the minimum category size. Try lowering it in Model settings.")
    if not inputs.options:
        clear_cox(scope=scope)
        return None
    selected = tuple(st.multiselect(
        "Covariates", inputs.options, default=inputs.defaults, max_selections=5,
        format_func=label, persist_state="page", key=f"{key}:covariates:{inputs.options!r}",
    ))
    references = _reference_selectors(inputs.frame, selected, key, label)
    requested = st.button("Fit Cox model", disabled=not selected, key=f"{key}:fit")
    applied = st.session_state[applied_key] if cox_is_current(scope=scope) else None
    if not requested and applied is None:
        return None
    frame = inputs.frame.loc[:, ["Time", "Status", *selected]]
    # Hash all selected values and IDs, including incomplete rows. Streamlit can
    # otherwise sample large dataframes when deriving the cache key.
    identity = key, minimum, selected, tuple(references.items()), _content_key(frame)
    if applied is None or applied.identity != identity:
        clear_cox(scope=scope)
        if not requested:
            return None
        try:
            result = fit_cox(frame, selected, references, group_label=group_label)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as error:
            complete = frame.dropna()
            st.warning(
                f"The Cox model could not be fitted on {len(complete)} complete cases "
                f"with {int(complete.Status.sum())} events. {error}"
            )
            return None
        applied = _AppliedCox(identity, result, monotonic())
        st.session_state[applied_key] = applied
    result = applied.result
    exports[export] = CsvResult(result, index=False)
    first = result.iloc[0]
    st.caption(
        f"{first.Samples} complete cases · {first.Events} events · "
        f"{first.Excluded} of {len(rows)} samples excluded by covariate filtering"
    )
    forest, table = panels(minimum=540) if scope == "gene" else (nullcontext(), nullcontext())
    with forest:
        st.markdown("**Forest plot**")
        _show_forest(result, scope)
    with table:
        st.markdown("**Model results**")
        st.dataframe(
            result, hide_index=True, width="stretch",
            column_config={"Wald p": st.column_config.NumberColumn("Wald p", format="%.4g")},
        )
    return frame.dropna().index
