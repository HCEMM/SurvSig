"""TileSig rendering for the current survival sample set and legacy file inputs."""

from collections.abc import Mapping, Sequence
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

import pandas as pd
import streamlit as st

from .analysis_data_cache import cache_analysis_data
from .expression_heatmap import (
    ExpressionInputs,
    color_scale,
    prepare_expression_inputs,
    read_inputs,
)
from .heatmap_ordering import expression_order
from .plot_download import display_preview, plot_settings, render_plot_downloads
from .tilesig_expression import DEFAULT_HEATMAP_APPEARANCE, render_tilesig_expression


def _color_settings(
    settings: Mapping[str, Any],
) -> tuple[tuple[int, int, int], tuple[str, ...]]:
    # The R version borrowed the expression form's palette from the shared R
    # environment. Read the same controls from this Streamlit session instead.
    low, high = settings.get("perc_setting", (1, 99))
    colors = (
        settings.get("bot_color_hm", "#31336D"),
        settings.get("middle_min_color_hm", "#62829E"),
        settings.get("middle_color_hm", "#F1F1F1"),
        settings.get("middle_max_color_hm", "#79141F"),
        settings.get("top_color_hm", "#D60A0D"),
    )
    return (low, (low + high) // 2, high), colors


def survival_inputs(
    expression: pd.DataFrame, genes: Sequence[str], scored: Sequence[str],
    groups: pd.Series, annotations: pd.DataFrame, colors: dict[str, str], *, zscore: bool,
) -> ExpressionInputs:
    from .ssgsea_plots import annotation_colors

    # Select genes before subsetting columns to avoid a full-background copy.
    matrix = expression.loc[list(genes)].loc[:, list(scored) if zscore else groups.index]
    if zscore:
        from scipy.stats import zscore as standardize

        matrix = matrix.loc[matrix.nunique(axis=1) > 1]
        if matrix.empty:
            raise ValueError("No variable genes remain for the z-scored heatmap.")
        values = standardize(matrix.to_numpy(), axis=1, nan_policy="omit")
        matrix = pd.DataFrame(values, index=matrix.index, columns=matrix.columns).dropna()
    tracks = annotations.reindex(groups.index).astype("string").fillna("Missing").replace("", "Missing")
    tracks = tracks.drop(columns=["Cluster"], errors="ignore")
    palettes = {"Cluster": {k: v for k, v in colors.items() if k in set(groups)}}
    palettes.update({name: annotation_colors(name, tracks[name]) for name in tracks})
    tracks.insert(0, "Cluster", groups.astype(str))
    return prepare_expression_inputs(
        matrix, pd.Series("Genes", index=matrix.index), groups, tracks, palettes,
    )


@cache_analysis_data(max_entries=1)
def _survival_order(revision, _inputs):
    return expression_order(_inputs.matrix, _inputs.row_split, _inputs.column_split)


def _render(inputs, order, scale, rows, columns, *, extension, appearance=DEFAULT_HEATMAP_APPEARANCE):
    breaks, palette = color_scale(inputs.matrix, *scale)
    with TemporaryDirectory(prefix="survsig-ssgsea-") as directory:
        output = Path(directory) / f"heatmap.{extension}"
        render_tilesig_expression(
            inputs.matrix, inputs.row_split, inputs.column_split,
            inputs.annotations, inputs.annotation_colors,
            order=order, breaks=breaks, colors=palette, name="Expression",
            show_row_dendrogram=rows, show_column_dendrogram=columns,
            annotation_size=4.0, annotation_font_size=10, row_title_rot=90,
            pdf_size=(1008, 1152), appearance=appearance, **{f"{extension}_path": output},
        )
        return output.read_bytes()


@cache_analysis_data(max_entries=1)
def _preview(revision, _draw):
    return _draw(extension="png")


def _reset_heatmap(defaults):
    for key in list(st.session_state):
        if key.startswith("ssgsea_heatmap_") and key != "ssgsea_heatmap_reset":
            del st.session_state[key]
    st.session_state.update(defaults)


def _heatmap_settings(data, genes, groups, annotations, cancer_type):
    from .heatmap_annotation_presets import DEFAULT_COHORT_TRACKS, DEFAULT_TCGA_TRACKS

    sample_key = f"ssgsea_surv_samples_{len(groups) <= 200}"
    gene_key = f"ssgsea_surv_genes_{len(genes) <= 400}"
    track_key = f"ssgsea_surv_tracks_{data.cohort}_{cancer_type}"
    defaults = (DEFAULT_TCGA_TRACKS.get(cancer_type, ("Gender",)) if data.cohort == "TCGA"
                else DEFAULT_COHORT_TRACKS.get(data.cohort, ()))
    previous = st.session_state.get(f"heatmap_tracks:{data.cohort}:{cancer_type or ''}", defaults)
    options = [name for name in annotations if name != "Cluster" and annotations[name].notna().any()]
    tracks = [t for t in previous if t in options]
    with plot_settings("ssgsea_plot_settings:heatmap"):
        mode = st.selectbox("Expression", ["Log2 Transformed", "Z-Scored"],
                            persist_state="page", key="ssgsea_surv_scale")
        columns = st.toggle("Sample dendrogram", value=len(groups) <= 200, persist_state="page", key=sample_key)
        rows = st.toggle("Gene dendrogram", value=len(genes) <= 400, persist_state="page", key=gene_key)
        chosen = st.multiselect("Annotations", options, default=tracks, persist_state="page", key=track_key)
        # Z-scoring can reduce the gene count below the label visibility threshold.
        layout_panel = st.container()
        reset = {"ssgsea_surv_scale": "Log2 Transformed", sample_key: len(groups) <= 200,
                 gene_key: len(genes) <= 400, track_key: tracks}
        st.button("Reset to defaults", icon=":material/restart_alt:", type="tertiary",
                  key="ssgsea_heatmap_reset", on_click=_reset_heatmap, args=(reset,))
    return mode, columns, rows, chosen, layout_panel


@st.fragment
def render_survival_heatmap(data, genes, scored, groups, annotations, colors, cancer_type):
    from .analysis_tabs import _analysis_errors
    from .heatmap_settings import (
        _table_revision,
        heatmap_border_controls,
        heatmap_layout_controls,
    )

    st.subheader("Expression heatmap", anchor=False)
    preview = st.container()
    actions = st.container(horizontal=True, vertical_alignment="center")
    with actions:
        mode, columns, rows, chosen, layout_panel = _heatmap_settings(data, genes, groups, annotations, cancer_type)
    with preview, _analysis_errors("Expression heatmap"):
        inputs = survival_inputs(
            data.expression, genes, scored, groups, annotations[chosen], colors, zscore=mode == "Z-Scored",
        )
        appearance = heatmap_layout_controls(
            layout_panel, DEFAULT_HEATMAP_APPEARANCE, prefix="ssgsea_heatmap",
            gene_count=len(inputs.matrix), sample_count=len(inputs.matrix.columns),
            annotation_default=10., gene_rotation_default=90,
        )
        appearance = heatmap_border_controls(layout_panel, appearance, prefix="ssgsea_heatmap")
        order_revision = (
            data.cache_token or _table_revision(inputs.matrix), mode, tuple(scored), tuple(inputs.matrix.index),
            tuple(groups.index), tuple(groups),
        )
        order = _survival_order(order_revision, inputs)
        scale = _color_settings(st.session_state)
        draw = partial(_render, inputs, order, scale, rows, columns, appearance=appearance)
        png = _preview((order_revision, scale, rows, columns, appearance, _table_revision(inputs.annotations),
                        inputs.annotation_colors), draw)
        st.caption(f"{len(inputs.matrix):,} genes · {len(groups):,} samples · {mode}")
        st.image(display_preview(png), width="stretch")
        with actions:
            render_plot_downloads(
                {"Download PNG": "ssgsea_heatmap.png", "Download PDF": "ssgsea_heatmap.pdf"},
                key="ssgsea_heatmap",
                render_on_download={"Download PNG": lambda: png, "Download PDF": partial(draw, extension="pdf")},
            )


def py_hm_ssgsea_surv(
    ht_name,
    ht_top_annotation_color,
    ht_expression_path,
    column_cluster_path,
    ht_top_annotation_path,
    ht_png,
    ht_pdf,
    user_id,
    ht_row_cluster_path,
    dataset_option,
    dendrogram_display,
    dendrogram_display_gene,
) -> None:
    """Drop-in renderer for the heatmap called by the existing ssGSEA tab."""
    inputs = read_inputs(
        Path(ht_expression_path),
        Path(ht_row_cluster_path),
        Path(column_cluster_path),
        Path(ht_top_annotation_path),
        Path(ht_top_annotation_color),
        column_cluster_field="Groups",
        # Z-scoring removes constant genes from the exported signature matrix.
        allow_missing_rows=True,
    )
    percentiles, colors = _color_settings(st.session_state)
    breaks, palette = color_scale(inputs.matrix, percentiles, colors)
    order = expression_order(inputs.matrix, inputs.row_split, inputs.column_split)
    # ComplexHeatmap sorts legend labels and only shows categories in this plot.
    annotation_colors = {}
    for field in inputs.annotations:
        present = set(inputs.annotations[field].dropna())
        mapping = inputs.annotation_colors[field]
        annotation_colors[field] = {
            label: mapping[label] for label in sorted(mapping, key=str.casefold) if label in present
        }
    render_tilesig_expression(
        inputs.matrix,
        inputs.row_split,
        inputs.column_split,
        inputs.annotations,
        annotation_colors,
        order=order,
        breaks=breaks,
        colors=palette,
        name=ht_name,
        show_row_dendrogram=str(dendrogram_display_gene) == "True",
        show_column_dendrogram=str(dendrogram_display) == "True",
        png_path=Path(ht_png),
        pdf_path=Path(ht_pdf),
        annotation_size=4.0,
        annotation_font_size=10,
        row_title_rot=90,
        pdf_size=(1008, 1152),
    )
