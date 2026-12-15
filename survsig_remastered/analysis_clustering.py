"""Clustering analyses and plots using the shared cohort selection."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from functools import partial
from hashlib import sha256
from pathlib import Path
from time import monotonic
from types import SimpleNamespace
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import streamlit as st

from . import cluster_session
from .cache_policy import ML_CACHE_TTL_SECONDS
from .cluster_colors import cluster_color_menu, cluster_palette
from .cluster_survival import normalize_survival_rows
from .cluster_survival_summary import register_survival_tables, render_survival_summary_rows
from .clustering_controls import (
    CONSENSUS_NMF,
    clustering_controls,
    consensus_cluster_counts,
    reduction_controls,
)
from .clustering_preprocess import prepare_clustering
from .clustering_profile import discard_legacy_profile
from .clustering_scatter import scatter_2d, scatter_3d, style_cluster_preview
from .embedding_parameters import NO_REDUCTION
from .large_data import INTERACTIVE_CONSENSUS_LIMIT, use_static
from .legacy_embeddings import consensus_preview
from .plot_download import (
    display_preview,
    plotly_preview_options,
    render_plot_downloads,
)
from .results_export import CsvResult, DeferredCsvResult
from .sample_grouping import ANNOTATION_MODE, MISSING_GROUP, grouping_controls, remember_settings
from .scatter_settings import marker_traces, scatter_menu, style_scatter
from .ui import sidebar_section

if TYPE_CHECKING:
    from .analysis_tabs import LegacyViews


@dataclass(frozen=True)
class ClusterResults:
    processed: pd.DataFrame | None = None
    samples: pd.DataFrame | None = None
    genes: pd.DataFrame | None = None
    gene_clusters_active: bool = False
    seed: int = 42
    exclusions: dict[str, str] = field(default_factory=dict)
    sample_annotation: str | None = None


@dataclass(frozen=True)
class AxisSettings:
    reduction: str
    dimensions: int
    cluster_method: str | None
    cluster_count: int | None
    reduction_parameters: dict
    cluster_parameters: dict
    consensus_colors: tuple[str, ...] = ()
    annotation: str | None = None


def validate_uploaded_groups(groups: pd.DataFrame, selected_genes: pd.Index) -> pd.Series:
    if not {"Samples", "Cluster"}.issubset(groups.columns):
        raise ValueError("The uploaded groups need Samples and Cluster columns.")
    labels = groups.set_index("Samples")["Cluster"]
    if not labels.index.is_unique or "" in labels.index:
        raise ValueError("Each gene needs a single group assignment.")
    labels = labels.reindex(selected_genes)
    if labels.isna().any() or labels.str.strip().eq("").any():
        raise ValueError("Some selected genes have no uploaded group assignment.")
    return labels


def _plot_panel(panels, paired, *, gene=False):
    if paired:
        return panels[int(gene)]
    return st.container(horizontal_alignment="center").container(width=650)


def _plot_pair(panel):
    """Keep charts and their menus readable alongside an open sidebar."""
    grid = panel.grid(2, min_column_width=290, gap="medium")
    return grid.cell(), grid.cell()


def _plot_fingerprint(values: np.ndarray) -> tuple:
    values = np.ascontiguousarray(values)
    return values.shape, values.dtype, sha256(memoryview(values).cast("B")).digest()


def _cached_plot(key, revision, render, *, scatter=False):
    cached = st.session_state.get(key)
    revision = ("plot-preview", 7, revision)
    if cached is not None and cached[0] == revision and monotonic() - cached[3] < ML_CACHE_TTL_SECONDS:
        return cached[1], cached[2]

    captured = []

    def capture(figure, **options):
        captured.append((figure, options))

    render(SimpleNamespace(plotly_chart=capture))
    figure, options = captured[0]
    options = plotly_preview_options(figure, options)
    if scatter:
        # Keep the original export dimensions. Preview height is independent of the export.
        style_cluster_preview(figure, is_3d=any(trace.type == "scatter3d" for trace in figure.data))
        options.update(width="stretch", height=420)
        figure = (figure, next(marker_traces(figure)).marker.size)
    st.session_state[key] = revision, figure, options, monotonic()
    return figure, options


@st.fragment
def _show_scatter(scatter, options, subject, colors, pdf, *, is_3d=False, annotation=None):
    """Keep 3D camera frames in the live preview and freeze just the static export."""
    import plotly.graph_objects as go

    figure, auto_size = scatter
    title = f"Samples by {annotation}" if annotation else f"{subject.capitalize()} clusters"
    preview = st.container()
    with st.container(horizontal=True, vertical_alignment="center"):
        style = scatter_menu(subject)
        cluster_color_menu(subject, colors)
        style_scatter(figure, colors, replace(style, marker_size=style.marker_size or auto_size))
        # Share one frozen, frame-free snapshot across all downloads. A WebGL
        # preview still gets vector marks in the 2D PDF.
        traces = figure.data
        if not is_3d and traces[0].type == "scattergl":
            traces = [dict(trace.to_plotly_json(), type="scatter") for trace in traces]
        export = go.Figure(data=traces, layout=figure.layout)
        export.update_layout(
            title=dict(text=title, x=0, xanchor="left"),
            margin_t=55,
        )
        export.layout.updatemenus = ()
        files = {"Download PNG": Path(pdf).with_suffix(".png"), "Download PDF": pdf}
        downloads = {
            "Download PNG": partial(export.to_image, format="png", scale=2),
            "Download PDF": partial(export.to_image, format="pdf", scale=1),
        }
        if is_3d:
            files["Download SVG"] = Path(pdf).with_suffix(".svg")
            downloads["Download SVG"] = partial(export.to_image, format="svg", width=700, height=500)
        dimension = "3d" if is_3d else "2d"
        render_plot_downloads(files, key=f"scatter-{dimension}:{subject}", render_on_download=downloads)
    preview.plotly_chart(
        figure, key=f"cluster_scatter_{dimension}:{subject}",
        alt=f"{title} in {dimension.upper()}", **options,
    )


def _show_cluster_scatter(panel, embedding, labels, names, subject, colors, filename, *, annotation=None):
    is_3d = embedding.shape[1] == 3
    key = f"_cluster_scatter_{'3d' if is_3d else '2d'}:{subject}"
    revision = _plot_fingerprint(embedding), tuple(labels), tuple(names), annotation
    if use_static(len(embedding)):
        from .static_cluster_scatter import show_static_scatter

        with panel:
            show_static_scatter(key, revision, embedding, labels, subject, colors, filename, annotation=annotation)
        return

    def draw(target):
        if is_3d:
            target.plotly_chart(scatter_3d(embedding, labels, names), config={
                "toImageButtonOptions": {"format": "svg", "height": 500, "width": 700, "scale": 1},
            })
        else:
            target.plotly_chart(scatter_2d(embedding, labels, names, subject), width="stretch")

    scatter, options = _cached_plot(key, revision, draw, scatter=True)
    with panel:
        _show_scatter(scatter, options, subject, colors, filename, is_3d=is_3d, annotation=annotation)


def _cluster_table(names, labels):
    return pd.DataFrame({"Samples": names, "Cluster": np.asarray(labels).reshape(-1)}).sort_values("Cluster")


def _correlation_colors(palette) -> pd.DataFrame:
    return pd.DataFrame(
        ((label, "Cluster", color) for label, color in palette.items()), columns=("type", "column", "color"),
    )


def _scaling_caption(z_clustering, z_heatmap):
    if z_clustering == z_heatmap:
        return "Z-score on" if z_clustering else "Z-score off"
    return "Z-score for clustering only" if z_clustering else "Z-score for heatmap only"


def _survival_caption(total, valid, events):
    missing = total - valid
    note = f"{valid:,} of {total:,} samples · {events:,} event{'s' if events != 1 else ''}"
    return note + (f" · {missing:,} missing endpoint{'s' if missing != 1 else ''}" if missing else "")


def _axis_caption(count, reduction, dimensions, grouping, *, gene=False):
    items = "genes" if gene else "samples"
    if reduction == NO_REDUCTION:
        reduction = "Original projection"
    if reduction != "Correlation":
        reduction += f" {dimensions}D"
    return f"{count:,} {items} · {reduction} · {grouping}"


def _figure(panel, key, title, caption):
    content = panel.container(key=f"cluster-figure-{key}")
    heading = content.container(gap=None)
    heading.subheader(title, anchor=False)
    heading.caption(caption)
    return content


def _show_side_plot(
    embedding, method, dimensions, labels, names, *, gene, paired, panels, palette,
    paths, user_id, exports, matrix_revision, grouping, active, annotation=None,
) -> None:
    if embedding is None or not len(embedding) or dimensions not in (2, 3):
        return
    subject = "gene" if gene else "sample"
    if method == "Correlation":
        colors = _correlation_colors(palette)
        exports[paths[f"{subject}_correlation_colors"]] = CsvResult(colors, index=False)
    # The other tabs use cluster assignments and CSVs, never the interactive view.
    if not active:
        return
    title = f"Samples by {annotation}" if annotation else f"{subject.capitalize()} clusters"
    if annotation:
        grouping = f"{len(palette)} annotation groups"
    panel = _figure(
        _plot_panel(panels, paired, gene=gene), subject, title,
        _axis_caption(len(names), method, dimensions, grouping, gene=gene),
    )
    if method != "Correlation":
        filename = f"{subject}_clustering_3d.pdf" if dimensions == 3 else paths[f"{subject}_scatter_2d"]
        _show_cluster_scatter(panel, embedding, labels.reindex(names).to_numpy(), names, subject, palette,
                              filename, annotation=annotation)
    else:
        from .correlation_heatmap import show_correlation_heatmap

        title = "Genes" if gene else "Samples"
        download_pdf = show_correlation_heatmap(
            user_id, embedding, labels, title, colors, (panel, panel), True, matrix_revision=matrix_revision,
        )
        stem = Path(paths["sample_clusters"]).parent / f"corr_hm_{title.lower()}{user_id}"
        if download_pdf is not None:
            with panel:
                render_plot_downloads(
                    {"Download PNG": stem.with_suffix(".png"), "Download PDF": stem.with_suffix(".pdf")},
                    key=f"correlation:{title.lower()}", render_on_download={"Download PDF": download_pdf},
                )


def nmf_consensus_download(plot):
    def draw(model, colors, samples, filename, e, gene_clusters):
        panel = _figure(
            _plot_panel(e, gene_clusters), "sample", "Sample clusters",
            f"{len(samples):,} samples · NMF consensus matrix",
        )
        matrix = model.consensus_matrix_h["sim1"]
        if matrix is None:
            panel.warning("Cluster assignments are available. The consensus matrix exceeded the temporary "
                          "storage limit or could not be saved.")
            return
        if len(matrix) > INTERACTIVE_CONSENSUS_LIMIT:
            from .nmf_preview import show_large_consensus

            show_large_consensus(panel, model, colors, filename)
            return
        revision = (
            getattr(model, "generation", None) or _plot_fingerprint(matrix),
            tuple(model.consensus_column_ids["sim1"]), tuple(colors), filename,
        )

        def render(target):
            plot(model, colors, samples, filename, (target, target), True)

        figure, options = _cached_plot("_nmf_consensus_plot", revision, render)
        panel.plotly_chart(figure, **options)
        with panel:
            render_plot_downloads(
                {"Download PDF": filename}, key="nmf-consensus",
                render_on_download={"Download PDF": partial(figure.to_image, format="pdf", scale=1)},
            )

    return draw


def _prune_side_outputs(
    paths: dict[str, str], user_id: str, *, gene: bool, method: str | None,
    dimensions: int | None, show_plot: bool,
) -> None:
    subject = "gene" if gene else "sample"
    folder = Path(paths["sample_clusters"]).parent
    correlation = show_plot and method == "Correlation"
    consensus = method == CONSENSUS_NMF
    inactive = [Path(paths[f"{subject}_scatter_3d"])]
    if not show_plot or dimensions != 3 or correlation or consensus:
        st.session_state.pop(f"_cluster_scatter_3d:{subject}", None)
    if not show_plot or dimensions != 2 or correlation or consensus:
        st.session_state.pop(f"_cluster_scatter_2d:{subject}", None)
        inactive.append(Path(paths[f"{subject}_scatter_2d"]))
    if not correlation:
        st.session_state.pop(f"_correlation_plot_revision:{subject}s", None)
        inactive.extend(folder / f"corr_hm_{subject}s{user_id}.{ext}" for ext in ("png", "pdf"))
    if not correlation and not consensus:
        color_stem = "color_corr_gene" if gene else "color_corr"
        inactive.append(folder / f"{color_stem}_{user_id}.csv")
    if method is None or consensus:
        inactive.append(Path(paths[f"{subject}_embedding"]))
        log_suffix = "_gene" if gene else ""
        inactive.append(folder / f"dim_red_info{log_suffix}_{user_id}.txt")
        if method is None:
            inactive.append(folder / f"clust_info{log_suffix}_{user_id}.txt")
    if not gene and not consensus:
        st.session_state.pop("_nmf_consensus_plot", None)
        inactive.append(Path(paths["nmf_consensus"]))
    for path in inactive:
        path.unlink(missing_ok=True)


def _show_cluster_plots(
    paths: dict[str, str], survival_rows: pd.DataFrame, exports: dict[str, CsvResult], *,
    matrix, sample_palette, endpoint, z_heatmap, active, filtered_ids, sample_annotation=None, **settings,
) -> None:
    from .heatmap_settings import show_expression_heatmap
    from .sample_processing import finder_note, sample_summary

    try:
        rows = normalize_survival_rows(survival_rows)
    except ValueError:
        rows = survival_rows.iloc[:0]
    note = finder_note(exports, settings["cohort"], f"{endpoint} Status (event)")
    reports = None
    groups = rows.Cluster.nunique()
    if groups >= 2:
        pairwise = groups < 20
        if not pairwise:
            pairwise = st.checkbox(
                f"Include {groups * (groups - 1) // 2:,} pairwise survival tests in exports",
                persist_state="page",
                key="cluster_many_pairs", help="Calculated on opening Survival summary or downloading the results. Large comparisons may take several minutes.",
            ) if active else st.session_state.get("cluster_many_pairs", False)
        reports = register_survival_tables(paths, exports, rows, note, pairwise=pairwise)
    else:
        st.session_state.pop("_active_survival_report", None)
    toolbar = None
    if active:
        left, survival = _plot_pair(st)
        heatmap = left.container(key="cluster-figure-heatmap")
        toolbar = left.container(horizontal=True, vertical_alignment="center")
        if note:
            survival.warning(note)
    heatmap_exports, download_pdf, download_survival_pdf = show_expression_heatmap(
        toolbar=toolbar, matrix=matrix, sample_palette=sample_palette, survival=survival_rows, active=active,
        output_files=tuple(paths[key] for key in ("heatmap_png", "heatmap_pdf", "survival_png", "survival_pdf")),
        sample_annotation=sample_annotation, **settings,
    )
    for key, table in heatmap_exports.items():
        if key == "annotations" and sample_annotation:
            # The plot removes the duplicate color strip. Preserve the source
            # values (including missing codes) alongside the normalized group.
            table = table.copy(deep=False)
            table[sample_annotation] = settings["annotations"][sample_annotation]
        exports[paths[key]] = CsvResult(table, index=key == "annotations")
    if not active:
        return
    from .export_tables import _cluster_samples

    frames = {name: exports[paths[name]].table for name in ("sample_clusters", "cluster_survival")}
    frames["clustering_settings"] = exports["clustering_settings.csv"].table
    frames["annotations"] = exports[paths["annotations"]].table
    if len(filtered_ids) > matrix.shape[1]:
        missing = pd.Index(filtered_ids).difference(matrix.columns, sort=False)
        frames["gene_exclusions"] = pd.DataFrame({
            "Stage": "Sample", "Entry": missing, "Reason": "No measurements for selected genes",
        })
    counts = {"Selected samples": len(filtered_ids),
              ("Plotted samples" if sample_annotation else "Clustered samples"): matrix.shape[1],
              f"Valid {endpoint} endpoints": len(rows)}
    if sample_annotation:
        counts[f"Annotated for {sample_annotation}"] = int((settings["samples"] != MISSING_GROUP).sum())
        counts[f"Eligible for {endpoint}"] = counts.pop(f"Valid {endpoint} endpoints")
    sample_summary("clustering", counts, lambda: _cluster_samples(frames, filtered_ids).table)
    if download_pdf is None or not Path(paths["heatmap_png"]).is_file():
        if sample_annotation and reports is not None:
            render_survival_summary_rows(reports, annotation=sample_annotation)
        return
    genes, samples = matrix.shape
    scale = "Z-score" if z_heatmap else "Unscaled"
    heading = heatmap.container(gap=None)
    heading.subheader("Expression heatmap", anchor=False)
    split = f" · Split by {sample_annotation}" if sample_annotation else ""
    heading.caption(f"{genes:,} genes · {samples:,} samples · {scale}{split}")
    heatmap.image(display_preview(paths["heatmap_png"]), width="stretch")
    with toolbar:
        render_plot_downloads(
            {"Download PNG": paths["heatmap_png"], "Download PDF": paths["heatmap_pdf"]},
            key="expression-heatmap", render_on_download={"Download PDF": download_pdf},
        )
    title = {
        "OS": "Overall survival", "DSS": "Disease-specific survival",
        "DFI": "Disease-free interval", "PFI": "Progression-free interval",
    }.get(endpoint, "Survival by cluster")
    if download_survival_pdf is not None and Path(paths["survival_png"]).is_file():
        from .heatmap_settings import show_cluster_survival

        caption = _survival_caption(samples, len(rows), int(rows["Status"].sum()))
        if sample_annotation:
            caption = (f"By {sample_annotation} · {len(rows):,} of {samples:,} eligible samples · "
                       f"{int(rows['Status'].sum()):,} events")
        with _figure(survival, "survival", title, caption):
            show_cluster_survival(
                paths["survival_png"], paths["survival_pdf"], download_survival_pdf, sample_palette=sample_palette,
            )
        if reports is not None:
            render_survival_summary_rows(reports, annotation=sample_annotation)
    else:
        survival.subheader(title, anchor=False)
        survival.info("Insufficient data for a survival comparison between groups.")


def _axis_settings(panel, shape, *, gene=False, uploaded=False, annotation=None, pending_annotation=False) -> AxisSettings:
    from .embedding_parameters import render_embedding_parameters
    from .legacy_clustering import render_clustering_parameters

    projection_only = bool(annotation) or pending_annotation
    reduction, dimensions = reduction_controls(panel, shape, gene=gene, annotation=projection_only)
    if reduction == CONSENSUS_NMF:
        method = None
        count = panel.select_slider(
            "Number of clusters", consensus_cluster_counts(shape),
            value=2, key="nmf_num_clust",
        )
    elif projection_only:
        panel.caption("Reduction changes the view only. Groups follow the annotation.")
        method, count = None, None
    elif uploaded:
        panel.caption("Groups from the selected gene list")
        method, count = None, None
    else:
        method, count = clustering_controls(panel, reduction, shape[0], gene=gene)

    form_key = "gene_clustering_advanced" if gene else "sample_clustering_advanced"
    apply_label = "Apply gene settings" if gene else "Apply sample settings"
    if projection_only:
        form_key = "sample_annotation_advanced"
        apply_label = "Apply projection settings"
    form = panel.form(form_key, border=False, enter_to_submit=False)
    if reduction == NO_REDUCTION:
        form.caption("The CSV includes all expression features. Clustering and the plot use the original SurvSig projection.")
    reduction_parameters = render_embedding_parameters(form, reduction, shape, dimensions, gene=gene)
    cluster_parameters = {}
    colors = ()
    if method:
        cluster_parameters = render_clustering_parameters(form, method, shape[0], gene=gene)
    elif reduction == CONSENSUS_NMF:
        form.subheader("Consensus matrix colors", anchor=False)
        top = form.color_picker("Maximum", "#FF0000", key="top_color")
        middle = form.color_picker("Midpoint", "#FFFFFF", key="middle_color")
        bottom = form.color_picker("Minimum", "#3F3F87", key="bot_color")
        colors = bottom, middle, top
    form.caption("Plots, exports and saved sessions use the last applied settings.")
    form.form_submit_button(apply_label, type="primary", width="stretch")
    return AxisSettings(reduction, dimensions, method, count, reduction_parameters, cluster_parameters, colors, annotation)


def _fit_axis(settings, matrix, nmf, seed, path, exports, *, gene=False, uploaded_groups=None, saved=None):
    from .legacy_clustering import fit_clustering
    from .legacy_embeddings import reduce_embedding

    subject = "Gene" if gene else "Sample"
    try:
        embedding = reduce_embedding(
            settings.reduction, matrix, nmf, settings.dimensions, seed, settings.reduction_parameters, gene=gene,
        )
        if embedding is None:
            raise RuntimeError(f"{settings.reduction} did not return an embedding.")
    except (ValueError, RuntimeError, TypeError, ArithmeticError, np.linalg.LinAlgError) as error:
        st.error(f"{subject} dimensionality reduction failed. {error}")
        return None, saved

    coordinates = matrix if settings.reduction == NO_REDUCTION else embedding
    table = pd.DataFrame(coordinates, copy=False)
    table["Samples"] = matrix.index
    exports[path] = CsvResult(table, index=False)
    if saved is not None:
        return embedding, saved
    if uploaded_groups is not None:
        return embedding, _cluster_table(matrix.index, uploaded_groups.reindex(matrix.index))
    try:
        labels = fit_clustering(
            settings.cluster_method, embedding, settings.cluster_count, seed, settings.cluster_parameters, gene=gene,
        )
        if labels is None:
            raise RuntimeError(f"{settings.cluster_method} did not return cluster labels.")
    except (ValueError, RuntimeError, TypeError, ArithmeticError, np.linalg.LinAlgError) as error:
        st.error(f"{subject} clustering failed. {error}")
        return embedding, None
    prefix = "G" if gene else "S"
    return embedding, _cluster_table(matrix.index, [f"{prefix}{number}" for number in np.asarray(labels) + 1])


def _fit_consensus(settings, matrix, sample_ids):
    from .legacy_embeddings import fit_nmf_consensus

    try:
        model, label_tables = fit_nmf_consensus(matrix, settings.cluster_count, settings.reduction_parameters)
    except (ValueError, RuntimeError, TypeError, ArithmeticError, np.linalg.LinAlgError) as error:
        st.error(f"NMF clustering failed. {error}")
        return None, None

    assignments = pd.DataFrame(label_tables["sim1"], dtype=int).idxmax(axis=0)
    assignments = assignments.str.removeprefix("class-").astype(int) + 1
    labels = ("S" + assignments.astype(str)).reindex(sample_ids)
    return model, _cluster_table(sample_ids, labels)


def render_clustering(
    cohort: str,
    user_id: str,
    paths: dict[str, str],
    selected: pd.DataFrame,
    views: LegacyViews,
    uploaded_groups: pd.Series | None,
    exports: dict[str, CsvResult],
    *, context: dict, active: bool = True,
) -> ClusterResults:
    from .clustering_record import settings_table

    clustered_upload = uploaded_groups is not None
    sidebar_section("Clustering", "account_tree")
    discard_legacy_profile()
    controls = st.sidebar.container()
    prepared, seed = prepare_clustering(selected, user_id)
    selected = prepared.clustering.T
    sample_ids, gene_ids = selected.index, selected.columns
    if selected.empty:
        cluster_session.clear()
        st.warning("No variable genes are available for the selected samples.")
        return ClusterResults(exclusions=prepared.exclusions)

    exports[paths["expression"]] = CsvResult(prepared.heatmap)
    exports[paths["nmf_expression"]] = DeferredCsvResult(prepared.nmf_export)
    exports[paths["final_gene_list"]] = CsvResult(gene_ids.to_series(), index=False, header=False)
    annotation = views.heatmap_annotations.loc[sample_ids].rename_axis(views.annotations.index.name)
    exports[paths["annotations"]] = CsvResult(annotation)

    # The sample methods use rows as samples. The heatmap uses one cluster per gene.
    cluster_session.begin(prepared.revision, sample_ids, gene_ids, uploaded_groups, seed)
    sample_panel = controls.expander("Sample clustering")
    gene_panel = controls.expander("Gene clustering")
    mode, field_name, annotated = grouping_controls(sample_panel, annotation)
    pending_annotation = mode == ANNOTATION_MODE and annotated is None
    sample_settings = _axis_settings(
        sample_panel, selected.shape, annotation=field_name, pending_annotation=pending_annotation,
    )
    heading = st.container(key="cluster-heading", horizontal=True, horizontal_alignment="distribute",
                           vertical_alignment="center")
    gene_choices = gene_panel.container()
    gene_table = None
    gene_settings = None
    gene_embedding = None
    gene_dimensions = None
    gene_scatter = False
    show_gene_plot = False
    clinical = views.clinical.loc[:, ["Time", "Status"]]
    can_estimate_gene_clusters = len(gene_ids) >= 8

    if can_estimate_gene_clusters or clustered_upload:
        if clustered_upload and not st.session_state.get("_using_uploaded_gene_clusters"):
            st.session_state["gene_clust_chb"] = True
        st.session_state["_using_uploaded_gene_clusters"] = clustered_upload
        use_gene_clusters = gene_choices.toggle(
            "Cluster genes",
            key="gene_clust_chb",
        )
        if use_gene_clusters and can_estimate_gene_clusters:
            gene_settings = _axis_settings(
                gene_choices, selected.T.shape, gene=True, uploaded=clustered_upload,
            )
    else:
        st.session_state["_using_uploaded_gene_clusters"] = False
        use_gene_clusters = False
        gene_panel.info("Gene clustering requires at least 8 genes.")

    if pending_annotation:
        # Streamlit discards widgets skipped on a rerun. Mount both axes above,
        # but never fit or export groups when a filter leaves no valid split.
        st.info("Choose a varying sample annotation under Sample clustering or switch back to Clustering.")
        return ClusterResults(exclusions=prepared.exclusions)
    remember_settings(sample_settings, selected.shape)
    saved_samples = cluster_session.assignments("samples", sample_settings) if annotated is None else None
    saved_genes = cluster_session.assignments("genes", gene_settings, active=use_gene_clusters)
    if gene_settings is not None:
        gene_embedding, gene_table = _fit_axis(
            gene_settings, selected.T, prepared.nmf if gene_settings.reduction == "NMF" else None,
            seed, paths["gene_embedding"], exports,
            gene=True, uploaded_groups=uploaded_groups, saved=saved_genes,
        )
    else:
        gene_table = saved_genes
    gene_plot_ready = gene_embedding is not None and gene_table is not None and not gene_table.empty
    if gene_table is None and use_gene_clusters and uploaded_groups is not None:
        gene_table = (
            uploaded_groups.loc[gene_ids].rename_axis("Samples").reset_index()
            .sort_values("Cluster", kind="stable")
        )
    if use_gene_clusters and clustered_upload and not can_estimate_gene_clusters:
        gene_panel.caption("Using the uploaded labels for the selected genes.")

    gene_clusters_active = gene_table is not None and not gene_table.empty
    if gene_clusters_active:
        genes = gene_table.set_index("Samples")
        if gene_plot_ready:
            gene_dimensions = 2 if gene_settings.reduction == "Correlation" else gene_embedding.shape[1]
            gene_scatter = gene_settings.reduction != "Correlation" and gene_dimensions in (2, 3)
            show_gene_plot = gene_choices.toggle(
                "Show plot", value=True, key="plot_chb" if gene_scatter else "plot_chb2", persist_state="page",
            )
        export_genes = gene_table
        heatmap_genes = genes["Cluster"]
    else:
        genes = pd.DataFrame({"Cluster": "All Genes"}, index=gene_ids)
        export_genes = pd.DataFrame({"Names": gene_ids, "Cluster": "Genes"})
        heatmap_genes = export_genes.set_index("Names")["Cluster"]
    exports[paths["gene_clusters"]] = CsvResult(export_genes, index=False)
    _prune_side_outputs(
        paths, user_id, gene=True, method=gene_settings.reduction if gene_plot_ready else None,
        dimensions=gene_dimensions,
        show_plot=show_gene_plot,
    )
    if clustered_upload:
        folder = Path(paths["gene_clusters"]).parent
        (folder / f"clust_info_gene_{user_id}.txt").unlink(missing_ok=True)

    method, dimensions = sample_settings.reduction, sample_settings.dimensions
    if method == CONSENSUS_NMF:
        embedding = None
        if saved_samples is not None:
            consensus, samples = None, saved_samples
        else:
            consensus, samples = _fit_consensus(sample_settings, prepared.nmf, sample_ids)
    else:
        # A projection failure must not invalidate known annotation memberships.
        membership = saved_samples
        if annotated is not None:
            membership = annotated.rename_axis("Samples").reset_index().sort_values("Cluster", kind="stable")
        embedding, samples = _fit_axis(
            sample_settings, selected, prepared.nmf.T if method == "NMF" else None,
            seed, paths["sample_embedding"], exports, saved=membership,
        )
        if embedding is not None and method != "Correlation":
            dimensions = embedding.shape[1]
    if samples is not None:
        samples = samples.set_index("Samples")
        if field_name:
            samples.attrs["sample_annotation"] = field_name
    samples_available = samples is not None and not samples.empty
    sample_failure = gene_failure = None
    if not samples_available or (method != CONSENSUS_NMF and embedding is None):
        sample_failure = "clustering" if embedding is not None or method == CONSENSUS_NMF else "embedding"
    if gene_settings and not gene_plot_ready:
        gene_failure = "clustering" if gene_embedding is not None else "embedding"
    z_clustering, z_heatmap = prepared.revision[-2:]
    cluster_session.record(
        seed=seed, z_clustering=z_clustering, z_heatmap=z_heatmap,
        uploaded=clustered_upload, cluster_genes=use_gene_clusters,
        samples=(sample_ids, sample_settings, samples if samples_available else None),
        genes=(gene_ids, gene_settings, genes if gene_clusters_active else None),
    )
    restored = [name for name, saved in (("sample", saved_samples), ("gene", saved_genes)) if saved is not None]
    origins = {}
    if restored and "_loaded_versions" in st.session_state:
        from .session_file import assignment_versions

        origins = {name + "s": assignment_versions(st.session_state["_loaded_versions"], name + "s")
                   for name in restored}
        st.session_state["_assignment_versions"] = origins
    record = settings_table(
        context | ({"restored_assignments": restored} if restored else {}),
        seed=seed, z_clustering=z_clustering, z_heatmap=z_heatmap,
        shape=selected.shape, sample=sample_settings, gene=gene_settings,
        uploaded=clustered_upload and gene_clusters_active, sample_failure=sample_failure, gene_failure=gene_failure,
    )
    if origins:
        rows = [(f"Saved {axis} software", name, version)
                for axis, versions in origins.items() for name, version in versions.items()]
        record = pd.concat([record, pd.DataFrame(rows, columns=record.columns)], ignore_index=True)
    exports["clustering_settings.csv"] = CsvResult(record, index=False)
    sample_palette = cluster_palette(samples["Cluster"], axis="sample") if samples_available else {}
    gene_palette = cluster_palette(genes["Cluster"], axis="gene") if gene_clusters_active else {}
    summary = heading.container(width="content", gap=None)
    summary.title("Clustering", anchor=False)
    n_groups = len(gene_palette)
    grouping = (f"{n_groups:,} gene group{'s' if n_groups != 1 else ''}" if gene_clusters_active
                else "Gene clustering off")
    scope = f"{cohort} · {views.cancer_type}" if views.cancer_type else cohort
    summary.caption(
        f"**{scope}** · {len(sample_ids):,} samples · {len(gene_ids):,} genes · "
        + (f"{len(sample_palette):,} groups by {field_name}" if field_name
           else f"{len(sample_palette):,} sample cluster{'s' if len(sample_palette) != 1 else ''}")
        + f" · {grouping}"
    )
    details = heading.container(width="content", key="cluster-context")
    details.caption(f":material/tune: Seed {seed} · {_scaling_caption(z_clustering, z_heatmap)}")
    if restored:
        summary.caption(f"Using saved {' and '.join(restored)} assignments.")
        if saved_samples is not None and method == CONSENSUS_NMF:
            summary.caption("Recalculate for the NMF consensus matrix. This can change assignments.")
        details.button("Recalculate clusters", key="recalculate_clusters", on_click=cluster_session.clear)
    # Keep colors editable even when an axis has no visible scatter plot.
    sample_scatter = embedding is not None and method != "Correlation" and dimensions in (2, 3)
    if (sample_palette and not sample_scatter) or (gene_palette and not (show_gene_plot and gene_scatter)):
        with st.container(horizontal=True):
            if not sample_scatter:
                cluster_color_menu("sample", sample_palette, label="Sample group colors" if field_name else "Sample cluster colors")
            if not (show_gene_plot and gene_scatter):
                cluster_color_menu("gene", gene_palette, label="Gene cluster colors")
    # Reserve the first row for the heatmap and survival, independently of
    # which scatter plots are enabled and when their shared palettes are set.
    previews = st.container(key="cluster-plot-previews")
    scatter_plots = st.container(key="clustering-scatter-plots")
    scatter_panels = _plot_pair(scatter_plots) if active and show_gene_plot else ()
    if show_gene_plot:
        _show_side_plot(
            gene_embedding, gene_settings.reduction, gene_dimensions, genes["Cluster"], gene_ids,
            gene=True, paired=True, panels=scatter_panels, palette=gene_palette, active=active,
            paths=paths, user_id=user_id, exports=exports,
            matrix_revision=(prepared.revision, gene_settings.reduction_parameters.get("method")),
            grouping=gene_settings.cluster_method or (
                "Groups from NE50" if context.get("gene_source") == "NE50 demo" else "Groups from gene list"
            ),
        )
    sample_plot_ready = samples_available and (consensus is not None if method == CONSENSUS_NMF else embedding is not None)
    _prune_side_outputs(
        paths, user_id, gene=False, method=method if sample_plot_ready else None,
        dimensions=dimensions, show_plot=sample_plot_ready,
    )
    if samples_available:
        exports[paths["sample_clusters"]] = CsvResult(samples)
        labels = samples["Cluster"]
        with scatter_plots:
            if method == CONSENSUS_NMF:
                exports[paths["sample_correlation_colors"]] = CsvResult(_correlation_colors(sample_palette), index=False)
                if active and consensus is not None:
                    show = nmf_consensus_download(consensus_preview)
                    show(
                        consensus, sample_settings.consensus_colors, sample_ids,
                        paths["nmf_consensus"], scatter_panels, show_gene_plot,
                    )
            elif embedding is not None:
                _show_side_plot(
                    embedding, method, dimensions, labels, sample_ids,
                    gene=False, paired=show_gene_plot, panels=scatter_panels, palette=sample_palette,
                    paths=paths, user_id=user_id, exports=exports,
                    matrix_revision=(prepared.revision, sample_settings.reduction_parameters.get("method")),
                    grouping=sample_settings.cluster_method, active=active, annotation=field_name,
                )
        survival_rows = clinical.loc[clinical.index.isin(labels.index)].assign(Cluster=labels)
        if field_name:
            survival_rows.loc[survival_rows.Cluster == MISSING_GROUP, "Cluster"] = pd.NA
        exports[paths["cluster_survival"]] = CsvResult(survival_rows)
        with previews:
            _show_cluster_plots(
                paths, survival_rows, exports, matrix=prepared.heatmap, samples=labels, genes=heatmap_genes,
                active=active, filtered_ids=tuple(views.annotations.index),
                annotations=annotation, user_id=user_id, cohort=cohort, endpoint=context.get("endpoint"),
                sample_palette=sample_palette, gene_palette=gene_palette, z_heatmap=z_heatmap,
                sample_annotation=field_name,
                cancer_type=views.cancer_type, matrix_revision=prepared.revision,
            )
    return ClusterResults(selected, samples, genes, gene_clusters_active, seed, prepared.exclusions, field_name)
