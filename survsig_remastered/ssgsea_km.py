"""In-memory Kaplan–Meier curves, tables and lazy downloads for expression and NES."""

from contextlib import nullcontext
from dataclasses import replace
from functools import partial

import numpy as np
import pandas as pd
import streamlit as st

from .analysis_data_cache import cache_analysis_data
from .cluster_survival import (
    ClusterSurvivalPlot,
    cluster_survival_pdf,
    cluster_survival_png,
    normalize_survival_rows,
    prepare_cluster_survival_plot,
)
from .cluster_survival_summary import pairwise_comparisons
from .numerical_cache import _content_key
from .plot_download import display_preview, render_plot_downloads
from .results_export import CsvResult
from .ssgsea_plots import panels
from .survival_settings import SurvivalScope, survival_plot_settings


@cache_analysis_data(max_entries=4)
def _km_analysis(
    revision: tuple, endpoint: str, _rows: pd.DataFrame, *, scope: SurvivalScope = "ssgsea",
) -> tuple[ClusterSurvivalPlot, pd.DataFrame, pd.DataFrame]:
    rows = normalize_survival_rows(_rows)
    if len(rows) != len(_rows):
        raise ValueError("The survival groups contain incomplete endpoint data.")
    # Colors are assigned after the numerical cache lookup.
    palette = dict.fromkeys(("Low", "Intermediate", "Rest", "High"), "black")
    if not rows.Cluster.isin(palette).all() or rows.Cluster.nunique() < 2:
        raise ValueError("Choose at least two valid survival groups.")
    plot = prepare_cluster_survival_plot(rows, palette, endpoint=endpoint)
    grouped = rows.groupby("Cluster", sort=False, observed=True)
    groups = [(label, grouped.get_group(label)) for label in plot.groups]
    summaries = []
    for (label, group), curve in zip(groups, plot.curves, strict=True):
        time, probability, *_ = curve
        # Same first crossing used by KaplanMeierFitter.median_survival_time_.
        crossing = np.flatnonzero(probability <= 0.5)
        median = float(time[crossing[0]]) if crossing.size else np.inf
        summaries.append((label, len(group), int(group.Status.sum()), median))
    summary = pd.DataFrame(summaries, columns=[
        "Cluster_ID", "Cluster_Size", "Events", "Median_Survival_Time",
    ])
    # Legacy gene contrasts use High first. Keep curve, risk and summary order
    # Low → High for both views, independent of the direction of the Cox HR.
    if scope == "gene":
        groups.reverse()
    return plot, summary, pairwise_comparisons(groups)


@cache_analysis_data(max_entries=2)
def _preview(plot: ClusterSurvivalPlot) -> bytes:
    return cluster_survival_png(plot)


@st.fragment
def _show_curve(plot: ClusterSurvivalPlot, scope: SurvivalScope) -> None:
    """Redraw the curve and refresh its downloads without rerunning the analyses."""
    preview = st.container()
    with st.container(horizontal=True, vertical_alignment="center"):
        styled = survival_plot_settings(plot, scope=scope)
        png = _preview(styled)
        render_plot_downloads(
            {"Download PNG": f"{scope}_survival.png", "Download PDF": f"{scope}_survival.pdf"},
            key=f"{scope}-survival",
            render_on_download={"Download PNG": lambda: png, "Download PDF": partial(cluster_survival_pdf, styled)},
        )
    preview.image(display_preview(png), width="stretch")


def render_km(
    rows: pd.DataFrame, colors: dict[str, str], endpoint: str, exports: dict[str, CsvResult],
    *, scope: SurvivalScope = "ssgsea",
) -> None:
    """Use one group fit for the curve, risk table, median and both plot formats."""
    plot, summary, pairwise = _km_analysis(_content_key(rows), endpoint, rows, scope=scope)
    plot = replace(plot, colors=tuple(colors[group] for group in plot.groups))
    curve_panel, table_panel = panels(minimum=390) if scope == "gene" else (nullcontext(), None)
    with curve_panel:
        st.subheader("Kaplan–Meier", anchor=False)
        st.caption(f"{endpoint} · {len(rows)} samples · {int(rows.Status.sum())} events")
        _show_curve(plot, scope)
        no_events = summary.loc[summary.Events.eq(0), "Cluster_ID"].tolist()
        if no_events:
            st.warning(
                f"No events occurred in {', '.join(no_events)}. "
                "Cox hazard ratios involving these groups can be unstable or unavailable."
            )
        elif "HR = NA" in plot.annotation:
            st.caption("The Cox model could not estimate a finite hazard ratio and Wald p-value for this split.")
    if table_panel is None:
        table_panel = st.expander("Survival summary and pairwise comparisons")
    with table_panel:
        if scope == "gene":
            st.subheader("Survival summary", anchor=False)
        st.dataframe(
            summary, hide_index=True, width="stretch",
            column_config={
                "Cluster_ID": "Expression group" if scope == "gene" else "Group",
                "Cluster_Size": "Samples",
                "Median_Survival_Time": "Median survival (months)",
            },
        )
        if np.isinf(summary.Median_Survival_Time).any():
            st.caption("An infinite median means the survival curve did not reach 50%.")
        if scope == "gene":
            st.markdown("**Pairwise comparisons**")
        st.dataframe(
            pairwise, hide_index=True, width="stretch", placeholder="NA",
            column_config={
                "p-value": st.column_config.NumberColumn("Log-rank p", format="%.4g"),
                "HR_CI_Lower": "95% CI lower", "HR_CI_Upper": "95% CI upper",
            },
        )
        st.caption(
            "Pairwise HR compares the first group with the second using an unpenalized Cox model. "
            "Missing estimates indicate an unestimable model."
        )
    exports[f"{scope}_survival_summary.csv"] = CsvResult(summary, index=False)
    exports[f"{scope}_pairwise.csv"] = CsvResult(pairwise, index=False)
