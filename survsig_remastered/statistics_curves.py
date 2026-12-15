"""Cox survival estimates for the applied clusters, separate from the model fit."""

from functools import partial

import numpy as np
import pandas as pd
import streamlit as st
from plotly.colors import hex_to_rgb

from .ssgsea_plots import group_color_settings, panels
from .statistics_plots import _figure, _preview, _settings, _toolbar
from .statistics_plots_figures import _plot, _text
from .statistics_session import EXPLORATORY

_KEY = "statistics_cox_curves"
_LIMITS = ["Lower 95% CI", "Upper 95% CI"]


def _predictions(cache, key, prediction, confidence):
    """Keep predictions independent of presentation, cluster filters and landmark times."""
    from .statistics_prediction import survival_curves

    entry = ("curves", key)
    cached = cache.get(entry)
    if cached is not None and (cached[0] or not confidence):
        return cached[1]
    curves = survival_curves(prediction, confidence=confidence)
    cache.store(entry, (confidence, curves))
    return curves


def _months(values):
    months = sorted({float(value) for value in values})
    if any(t < 0 or not np.isfinite(t) for t in months):
        raise ValueError("Invalid month")
    return months


def survival_at(curves, months):
    """Right-continuous event steps. Leave times beyond each group's follow-up blank."""
    rows = []
    for (model, cluster), group in curves.groupby(["Model", "Cluster"], sort=False, observed=True):
        time = group.Time.to_numpy()
        positions = np.searchsorted(time, months, side="right") - 1
        selected = group.iloc[positions].copy()
        selected["Time"] = months
        unavailable = (positions < 0) | (np.asarray(months) > time[-1])
        selected.loc[unavailable, selected.columns.intersection(["Survival", *_LIMITS])] = np.nan
        rows.append(selected)
    return pd.concat(rows, ignore_index=True)


def survival_plot(curves, endpoint, colors, *, style, width, opacity):
    """Keep the pointwise bands and the step curves in the same legend group."""
    both = curves.Model.nunique() > 1
    title = "Cox estimates" if both else f"{curves.Model.iat[0]} Cox estimates"
    fig = _plot(title, endpoint, style, ytitle="Survival probability")
    fig.update_layout(margin_t=90)
    groups = list(curves.groupby(["Model", "Cluster"], sort=False, observed=True))
    if _LIMITS[0] in curves:
        for (model, cluster), frame in groups:
            color = colors[cluster]
            red, green, blue = hex_to_rgb(color)
            for bound in _LIMITS:
                fig.add_scatter(
                    x=frame.Time, y=frame[bound], mode="lines", line={"width": 0, "shape": "hv", "simplify": False},
                    fill="tonexty" if bound == _LIMITS[1] else None,
                    fillcolor=f"rgba({red},{green},{blue},{opacity})",
                    hoverinfo="skip", showlegend=False, legendgroup=f"{model}:{cluster}",
                )
    for (model, cluster), frame in groups:
        name = _text(cluster) + (f" · {model}" if both else "")
        dash = "dash" if both and model == "Unadjusted" else "solid"
        hover = "<b>%{fullData.name}</b><br>%{x:.2f} months · %{y:.1%}"
        if _LIMITS[0] in frame:
            hover += "<br>95% CI · %{customdata[0]:.1%} – %{customdata[1]:.1%}"
        fig.add_scatter(
            x=frame.Time, y=frame.Survival, mode="lines", name=name, legendgroup=f"{model}:{cluster}",
            line={"color": colors[cluster], "width": width, "dash": dash, "shape": "hv", "simplify": False},
            customdata=frame[_LIMITS] if _LIMITS[0] in frame else None, hovertemplate=hover + "<extra></extra>",
        )
    fig.update_xaxes(title_text="Time (months)", rangemode="tozero")
    fig.update_yaxes(tickformat=".0%", range=[0, 1.015], dtick=.2)
    return fig


def _csv(frame, cohort, endpoint, variables, exploratory, annotation=None):
    table = frame.rename(columns={"Time": "Time (months)"}).assign(Cohort=cohort, Endpoint=endpoint)
    table["Variables"] = table.Model.map(variables)
    if annotation:
        table["Grouping annotation"] = annotation
    if exploratory:
        table["Interpretation"] = EXPLORATORY
    return table.to_csv(index=False).encode("utf-8")


def _show_landmarks(table, months, annotation=None):
    st.markdown("**Survival at selected times**")
    view = table[["Model", "Cluster"]].drop_duplicates().reset_index(drop=True)
    for month in months:
        data = table.loc[table.Time.eq(month)]
        labels = []
        for _, row in data.iterrows():
            label = "—" if pd.isna(row.Survival) else f"{row.Survival:.1%}"
            if _LIMITS[0] in data and pd.notna(row[_LIMITS[0]]):
                label += f" ({row[_LIMITS[0]]:.1%} – {row[_LIMITS[1]]:.1%})"
            labels.append(label)
        view[f"{month} mo" if month % 1 else f"{int(month)} mo"] = labels
    st.dataframe(view.rename(columns={"Cluster": annotation or "Cluster"}), hide_index=True, width="stretch")
    noun = "group" if annotation else "cluster"
    st.caption(f"A dash marks a time beyond the last observation in that {noun}.")


@st.fragment
def render_survival_curves(result, palette, cache, key, cohort, endpoint, exploratory, *, annotation=None):
    adjusted = result.models.Model.iat[0] == "Adjusted"
    label = "Adjusted survival curves" if adjusted else "Unadjusted survival curves"
    with st.expander(label, expanded=True, key=_KEY, on_change="rerun") as panel:
        if not panel.open:
            return
        if result.prediction is None:
            st.info(f"Survival estimates unavailable. {result.prediction_issue}")
            return
        mode = "Unadjusted"
        if adjusted:
            mode = st.segmented_control(
                "Survival estimates", ["Adjusted", "Unadjusted", "Both"], default="Adjusted", required=True,
                key=f"{_KEY}:mode", persist_state="page",
            )
        else:
            st.caption("Select a covariate and fit the model again to compare adjusted estimates.")
        preview = st.container()
        options = {}

        def extra(control):
            options["width"] = control(st.slider, "line", "Curve width (px)", 2.5,
                                       min_value=.5, max_value=7., step=.5)
            options["confidence"] = control(st.toggle, "ci", "Pointwise 95% CI", False)
            options["opacity"] = control(st.slider, "opacity", "CI opacity", .14,
                                         min_value=.02, max_value=.60, step=.02, disabled=not options["confidence"])

        with _toolbar():
            style = _settings(_KEY, height=460, legend=True, extra=extra)
            confidence = options.pop("confidence")
            try:
                curves = _predictions(cache, key, result.prediction, confidence)
            except (ArithmeticError, ValueError, np.linalg.LinAlgError) as error:
                st.warning(f"Survival estimates unavailable. {error}")
                return
            groups = set(curves.Cluster)
            colors = group_color_settings({k: v for k, v in palette.items() if k in groups},
                                          annotation or "Sample cluster", scope=_KEY)
            export = st.container(width="content")
        noun = "group" if annotation else "cluster"
        if mode == "Both":
            st.caption(f"Solid lines show adjusted estimates. Dashed lines show the {noun}-only model.")
        if mode != "Unadjusted":
            st.caption(f"Each {noun} uses the same covariate distribution across all "
                       f"{result.models.Samples.iat[0]:,} complete cases. Estimates are model-based.")
        if confidence:
            st.caption("Shading and parentheses show approximate pointwise 95% confidence intervals "
                       "conditional on the observed covariates.")
        left, right = panels(minimum=230)
        chosen = left.multiselect(f"{noun.capitalize()}s to display", list(colors), placeholder=f"All {noun}s",
                                  key=f"{_KEY}:groups:{tuple(colors)!r}", persist_state="page")
        requested = right.multiselect(
            "Time points (months)", ["6", "12", "18", "24", "36", "48", "60"], default=["12", "24", "36"],
            accept_new_options=True, max_selections=8, key=f"{_KEY}:months", persist_state="page",
            help="Enter a non-negative number of months or choose a preset.",
        )
        if mode != "Both":
            curves = curves.loc[curves.Model.eq(mode)]
        if chosen:
            curves = curves.loc[curves.Cluster.isin(chosen)]
        if not confidence:
            curves = curves.drop(columns=_LIMITS)
        try:
            months = _months(requested)
        except ValueError:
            st.warning("Use finite, non-negative numbers for time points, for example 12 or 18.5.")
            months = []
        variables = result.models.set_index("Model").Variables.to_dict()
        context = cohort, endpoint, variables, exploratory, annotation
        downloads = {"Curves": partial(_csv, curves, *context)}
        if months:
            table = survival_at(curves, months)
            _show_landmarks(table, months, annotation)
            downloads["Estimates"] = partial(_csv, table, *context)
        title = f"{endpoint} · {annotation}" if annotation else endpoint
        fig = _figure(survival_plot, curves, title, colors, style=style, **options)
        with export:
            _preview(preview, fig, _KEY, csv=downloads)
