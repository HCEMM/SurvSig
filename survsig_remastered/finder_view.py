"""Read-only Finder results. Presentation controls never edit the applied selection."""

from functools import partial

import numpy as np
import pandas as pd
import streamlit as st

from .analysis_tabs import _analysis_errors
from .analysis_ui import summary_metrics
from .cohort import CohortData
from .finder_core import KRUSKAL, MANN, FinderOptions, FinderResult
from .finder_plots import STATUS_COLORS, distribution, ranking_plot
from .large_plots import DensePlot, show_preview
from .plot_download import render_plot_downloads
from .results_export import CsvResult
from .ssgsea_compare_plots import export_figure
from .ssgsea_plots import _marker_settings, group_color_settings, group_palette, panels


def selection_steps(options: FinderOptions, result: FinderResult) -> dict[str, int | None]:
    """Display the actual order of reference filtering and active intersection."""
    table, details = result.table, result.details
    ranked = table.Rank.count()
    steps = {}
    if options.clinical:
        steps["Candidate genes"] = len(table)
        if options.top is not None:
            steps["After prefilter"] = details["After prefilter"]
        if options.keep_genes is not None:
            steps["After reduction"] = details["Genes considered"]
    if options.method in (KRUSKAL, MANN):
        steps["Tested genes"] = table.P.count()
        steps["Significant"] = table.Significant.sum()
        if options.direction != "Both":
            steps["In direction"] = details["Significant in direction"]
    else:
        if not options.clinical:
            steps["Eligible genes"] = details.get("Eligible genes", ranked)
        steps["Ranked"] = ranked
        if "Suggested K" in details:
            steps["Suggested K"] = details["Suggested K"]
    steps["Top K"] = table.get("Top K", table["Reference selected"]).sum()
    if options.percentile is not None and options.variance_source == "Reference cohort":
        steps["Passed variance"] = details["Passed variance"]
    steps["Found in active cohort"] = details["Found in active cohort"]
    if options.percentile is not None and options.variance_source == "Active cohort":
        steps["Passed variance"] = details["Passed variance"]
    steps["Sent"] = len(result.genes)
    return steps


def _summary(options, result, steps):
    st.subheader("Selection summary", anchor=False)
    summary_metrics("finder-summary", steps, minimum=155)
    mode = "Legacy complete samples" if options.legacy else "Preserve samples"
    scope = "Reference training" if options.f_ranking else "Reference"
    method = f"{options.classifier} · {options.f_ranking}" if options.classifier else options.method
    st.caption(f"{method} · {mode} · {scope} samples used for ranking: {len(result.samples):,}. "
               "Sent genes follow the active cohort order.")
    if "Suggested K" in steps:
        suggested = steps["Suggested K"]
        allowed = result.details["Elbow K within limit"]
        if suggested is None:
            st.caption("No clear elbow detected. The ranking uses your manual K.")
        elif allowed != suggested:
            limit = result.details["Transfer limit"]
            st.info(f"The elbow is at rank {suggested:,}. The active cohort allows up to {limit:,} genes. "
                    f"Automatic selection can keep {allowed:,} without splitting tied scores. "
                    f"Applied K · {steps['Top K']:,}.")
        else:
            st.caption(f"{result.details['Gene number selection']} · Elbow at rank {suggested:,} · "
                       f"Applied K {steps['Top K']:,} before filtering and transfer.")
    for warning in result.warnings:
        st.warning(warning)
    if options.percentile is not None and steps["Passed variance"]:
        threshold = result.details.get("Variance threshold")
        if threshold is not None and np.isfinite(threshold):
            st.caption(f"{options.variance_source} · variance must exceed {threshold:.6g} "
                       f"(percentile {options.percentile:g}). Genes tied at the cutoff: "
                       f"{result.details['Variance ties']:,}.")
    if not steps["Sent"]:
        st.info("No genes were sent to Genes Handling. The current ranking remains available below.")
    with st.expander("Samples and exclusions"):
        if not result.counts.empty:
            st.dataframe(result.counts, hide_index=True, width="stretch")
        reasons = result.table.loc[~result.table.Selected, "Reason"].value_counts()
        if len(reasons):
            st.dataframe(reasons.rename("Genes").reset_index(), hide_index=True, width="stretch")


@st.fragment
def _plot(key, builder, palette, field):
    """Keep palette and marker edits local to one preview and its lazy downloads."""
    preview = st.container()
    with st.container(horizontal=True, vertical_alignment="center"):
        controls = st.container(width="content")
        colors = group_color_settings(palette, field, scope=f"finder_{key}")
        with controls:
            figure = builder(colors)
            # Keep the outline defaults independent when switching between
            # a dense score curve and the clinical effect scatter.
            score_curve = (figure.kind == "ranking" if isinstance(figure, DensePlot)
                           else figure.layout.meta == "score_curve")
            figure = _marker_settings(figure, "score_curve" if score_curve else key, scope="finder")
        files = {f"Download {fmt.upper()}": f"finder_{key}.{fmt}" for fmt in ("png", "pdf")}
        renderers = {}
        for fmt in ("png", "pdf"):
            renderers[f"Download {fmt.upper()}"] = (
                partial(export_figure, figure, fmt) if key == "expression" or isinstance(figure, DensePlot) else
                partial(figure.to_image, format=fmt, width=1000, height=610, scale=2 if fmt == "png" else 1)
            )
        render_plot_downloads(files, key=f"finder_{key}", render_on_download=renderers)
    if isinstance(figure, DensePlot):
        show_preview(preview, figure)
        return
    preview.plotly_chart(figure, key=f"finder_plot_{key}", theme=None, width="stretch",
                         config={"displaylogo": False, "scrollZoom": False, "displayModeBar": True})


def _expression(source, options, result, ordered):
    # A separate selector can inspect any gene, including a filtered-out row.
    names = ordered.Gene.tolist()
    if st.session_state.get("finder_gene") not in names:
        st.session_state.pop("finder_gene", None)
    panel = st.container()
    gene = st.selectbox("Reference gene", names, key="finder_gene")
    row = ordered.loc[ordered.Gene == gene].iloc[0]
    values = source.expression.loc[gene, result.samples]
    if not np.isfinite(values).any():
        panel.info("No finite reference measurements for this gene in the applied sample set.")
        return
    labels, palette, field = None, {"Monochrome": "#008BC4"}, "Monochrome"
    if options.clinical:
        from .finder_stats import clinical_metadata

        field = options.field
        labels = clinical_metadata(source, detail=field)[field].reindex(result.samples)
        palette = group_palette(field, labels)
    with panel:
        _plot("expression", partial(distribution, values, options, labels), palette, field)
    if pd.notna(row.Rank):
        stat = "F" if options.f_ranking else {MANN: "U", KRUSKAL: "H"}.get(options.method, "Score")
        value = f"{row.Score:.5g}" if pd.notna(row.Score) else "undefined"
        details = f"Reference rank {int(row.Rank):,} · {stat} = {value}"
        if "Adjusted P" in row:
            details += f" · raw p = {row.P:.5g} · adjusted p = {row['Adjusted P']:.5g}"
        st.caption(details)
    if not row.Selected:
        st.caption(f"Excluded · {row.Reason}")


@st.fragment
def _table(ordered):
    """Streamlit fetches large tables in pages, including after column sorting."""
    st.subheader("Ranked genes", anchor=False)
    left, right = panels(minimum=230)
    search = left.text_input("Search genes", key="finder_search", placeholder="Gene name").strip()
    view = right.segmented_control("Show genes", ["All", "Selected", "Excluded"], default="All",
                                   key="finder_filter", required=True)
    visible = ordered
    if view != "All":
        visible = visible[visible.Selected == (view == "Selected")]
    if search:
        visible = visible[visible.Gene.str.contains(search, regex=False, case=False)]
    st.caption(f"Showing {len(visible):,} of {len(ordered):,} genes. "
               "Search and sorting leave the full ranking and the sent list unchanged.")
    if visible.empty:
        st.info("No genes match this view.")
        return
    config = {
        "Gene": st.column_config.TextColumn(pinned=True),
        "Rank": st.column_config.NumberColumn("Reference rank", format="%d"),
        "N": st.column_config.NumberColumn("Reference n", format="%d"),
        "Active order": st.column_config.NumberColumn(format="%d"),
        "Available": "Found in active cohort",
        "Selected": "Sent",
        "Reference selected": "Reference selected" if "Top K" in visible else "Top K",
        **{name: st.column_config.NumberColumn(format="%.5g")
           for name in ("Score", "P", "Adjusted P", "Difference", "Variance")},
    }
    priority = ["Gene", "Rank", "Score", "N", "P", "Adjusted P", "Difference", "Top K",
                "Available", "Variance", "Selected", "Reason", "Active order"]
    columns = [name for name in priority if name in visible]
    columns.extend(name for name in visible if name not in priority)
    st.dataframe(visible, column_order=columns, column_config=config, hide_index=True,
                 height="auto" if len(visible) <= 10 else 405, width="stretch", lazy=True)


def _download_csv(csv):
    return csv.table.to_csv(index=csv.index, header=csv.header)


def render_downloads(exports):
    labels = {
        "gene_list.csv": "Gene list", "finder_ranking.csv": "Full ranking",
        "finder_settings.csv": "Settings", "finder_samples.csv": "Samples",
        "finder_exclusions.csv": "Exclusions", "finder_candidates_mapping.csv": "Candidate mapping",
    }
    with st.container(horizontal=True):
        for name, label in labels.items():
            if name in exports:
                csv = exports[name]
                st.download_button(label, icon=":material/download:", key=f"finder_csv:{name}",
                                   data=partial(_download_csv, csv),
                                   file_name=name, mime="text/csv", on_click="ignore")


def render_results(source: CohortData, options: FinderOptions, result: FinderResult,
                   exports: dict[str, CsvResult]) -> None:
    """Render the applied results without rerunning the Finder or downstream analyses."""
    steps = selection_steps(options, result)
    _summary(options, result, steps)
    ordered = result.table
    if len(ordered):
        left, right = panels(minimum=360)
        with left, _analysis_errors("Finder ranking plot"):
            if ordered.Rank.notna().any():
                _plot("ranking", partial(ranking_plot, ordered, options, steps["Top K"],
                                         elbow_rank=steps.get("Suggested K")),
                      STATUS_COLORS, "Selection")
                if options.method == KRUSKAL and len(options.groups) > 2:
                    st.caption("The overall H test does not identify which pairs of groups differ.")
            else:
                st.info("No genes could be ranked for these reference samples.")
        with right, _analysis_errors("Reference gene expression"):
            _expression(source, options, result, ordered)
        _table(ordered)
    render_downloads(exports)
