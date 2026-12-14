"""Input compatibility and rendering entry point for the main expression heatmap."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
from types import FunctionType
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from .cache_policy import ML_CACHE_TTL_SECONDS
from .tilesig_expression import DEFAULT_HEATMAP_APPEARANCE, HeatmapAppearance

if TYPE_CHECKING:
    from .heatmap_ordering import ExpressionOrder

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class ExpressionInputs:
    matrix: pd.DataFrame
    row_split: pd.Series
    column_split: pd.Series
    annotations: pd.DataFrame
    annotation_colors: dict[str, dict[str, str]]
    gene_colors: dict[str, str] | None = None


@dataclass(frozen=True)
class ExpressionHeatmapStyle:
    order: ExpressionOrder
    breaks: tuple[float, ...]
    colors: tuple[str, ...]
    name: str
    show_row_dendrogram: bool
    show_column_dendrogram: bool
    appearance: HeatmapAppearance

    def render(
        self, inputs: ExpressionInputs, *, png_path: Path | None = None, pdf_path: Path | None = None,
    ) -> None:
        from .tilesig_expression import render_tilesig_expression

        render_tilesig_expression(
            inputs.matrix, inputs.row_split, inputs.column_split,
            inputs.annotations, inputs.annotation_colors,
            order=self.order, breaks=self.breaks, colors=self.colors, name=self.name,
            show_row_dendrogram=self.show_row_dendrogram,
            show_column_dendrogram=self.show_column_dendrogram, appearance=self.appearance,
            png_path=png_path, pdf_path=pdf_path, gene_colors=inputs.gene_colors,
        )


def _cluster_column(path: Path, field: str = "Cluster") -> pd.Series:
    data = pd.read_csv(path, dtype=str, keep_default_na=False)
    data = data.set_index(data.columns[0])
    if field not in data:
        raise ValueError(f"{path.name}: every identifier needs a cluster.")
    return data[field]


def prepare_expression_inputs(
    matrix: pd.DataFrame,
    row_split: pd.Series,
    column_split: pd.Series,
    annotations: pd.DataFrame,
    annotation_colors: dict[str, dict[str, str]],
    *,
    allow_missing_rows: bool = False,
    gene_colors: dict[str, str] | None = None,
) -> ExpressionInputs:
    """Align the expression and annotation data to the existing cluster order."""
    if not matrix.index.is_unique or not matrix.columns.is_unique:
        raise ValueError("Expression identifiers must be unique.")
    for split in (row_split, column_split):
        if not split.index.is_unique or split.index.hasnans or "" in split.index:
            raise ValueError("Cluster identifiers must be unique and nonempty.")
        if split.empty or split.isna().any() or split.eq("").any():
            raise ValueError("Every identifier needs a cluster.")
    if allow_missing_rows:
        row_split = row_split.loc[row_split.index.isin(matrix.index)]
        if row_split.empty:
            raise ValueError("No clustered genes remain in the expression matrix.")
    if not row_split.index.isin(matrix.index).all() or not column_split.index.isin(matrix.columns).all():
        raise ValueError("The expression matrix and the clusters have different identifiers.")
    if not matrix.index.equals(row_split.index) or not matrix.columns.equals(column_split.index):
        rows = slice(None) if matrix.index.equals(row_split.index) else row_split.index
        columns = slice(None) if matrix.columns.equals(column_split.index) else column_split.index
        matrix = matrix.loc[rows, columns]
    fields = [field for field in annotations if field in annotation_colors]
    annotations = annotations.loc[:, fields].reindex(column_split.index).replace("", None)
    return ExpressionInputs(matrix, row_split, column_split, annotations, annotation_colors, gene_colors)


def read_inputs(
    expression_path: Path,
    row_cluster_path: Path,
    column_cluster_path: Path,
    annotation_path: Path,
    annotation_color_path: Path,
    *,
    column_cluster_field: str = "Cluster",
    allow_missing_rows: bool = False,
) -> ExpressionInputs:
    matrix = pd.read_csv(expression_path, index_col=0, converters={0: str})
    row_split = _cluster_column(row_cluster_path)
    column_split = _cluster_column(column_cluster_path, column_cluster_field)
    color_table = pd.read_csv(annotation_color_path, dtype=str, keep_default_na=False)
    palettes = {
        str(field): dict(zip(group["type"], group["color"]))
        for field, group in color_table.groupby("column", sort=False)
    }
    annotations = pd.read_csv(annotation_path, dtype=str, keep_default_na=False)
    annotations = annotations.set_index(annotations.columns[0])
    return prepare_expression_inputs(
        matrix, row_split, column_split, annotations, palettes, allow_missing_rows=allow_missing_rows,
    )


def color_scale(
    matrix: pd.DataFrame,
    percentiles: tuple[float, float, float],
    colors: tuple[str, str, str, str, str],
) -> tuple[tuple[float, ...], tuple[str, ...]]:
    """Apply the legacy R type-7 quantiles and circlize's tie handling."""
    low, middle, high = map(float, percentiles)
    values = matrix.to_numpy(dtype=float)
    if np.isinf(values).any() or np.isnan(values).all():
        raise ValueError("The expression matrix needs finite values for a color scale.")
    limits = np.nanquantile(values, np.array([low, 25, middle, 75, high]) / 100)
    if np.nanmin(values) < 0:
        limits[2] = 0

    # colorRamp2 sorts numeric breaks and retains the first color at a repeated break.
    palette = {}
    for value, color in zip(limits, colors):
        palette.setdefault(float(value), color)
    if len(palette) < 2:
        raise ValueError("The heatmap color scale needs at least two distinct breaks.")
    breaks = tuple(sorted(palette))
    return breaks, tuple(palette[value] for value in breaks)


def _expression_order(inputs: ExpressionInputs, revision: tuple | None):
    from .heatmap_ordering import expression_order

    if revision is None:
        return expression_order(inputs.matrix, inputs.row_split, inputs.column_split)

    import streamlit as st

    key = "_clustering_expression_order"
    cached = st.session_state.get(key)
    if (
        cached is not None and len(cached) == 3 and cached[0] == revision
        and monotonic() - cached[2] < ML_CACHE_TTL_SECONDS
    ):
        return cached[1]
    order = expression_order(inputs.matrix, inputs.row_split, inputs.column_split)
    st.session_state[key] = revision, order, monotonic()
    return order


def render_expression_heatmap(
    inputs: ExpressionInputs,
    *,
    percentiles: tuple[float, float, float],
    colors: tuple[str, str, str, str, str],
    name: str,
    show_row_dendrogram: bool,
    show_column_dendrogram: bool,
    png_path: Path | None = None,
    pdf_path: Path | None = None,
    appearance: HeatmapAppearance = DEFAULT_HEATMAP_APPEARANCE,
    order_revision: tuple | None = None,
    order_override: ExpressionOrder | None = None,
) -> ExpressionHeatmapStyle:
    """Render the heatmap and return the exact style and order used."""
    breaks, colors = color_scale(inputs.matrix, percentiles, colors)
    style = ExpressionHeatmapStyle(
        order_override if order_override is not None else _expression_order(inputs, order_revision),
        breaks, colors, name,
        show_row_dendrogram, show_column_dendrogram, appearance,
    )
    style.render(inputs, png_path=png_path, pdf_path=pdf_path)
    return style


def render_expression_pdf(source: ExpressionInputs, style: ExpressionHeatmapStyle) -> bytes:
    """Recreate the preview's aligned input only for the lifetime of this download."""
    inputs = prepare_expression_inputs(
        source.matrix, source.row_split, source.column_split, source.annotations, source.annotation_colors,
        gene_colors=source.gene_colors,
    )
    with TemporaryDirectory(prefix="survsig-heatmap-pdf-") as temp_dir:
        pdf_path = Path(temp_dir) / "heatmap.pdf"
        style.render(inputs, pdf_path=pdf_path)
        return pdf_path.read_bytes()


def render_expression_worker(
    queue,
    max_percentile, mid_percentile, min_percentile,
    max_color, mid_max_color, mid_color, mid_min_color, min_color, name,
    cluster_colors, annotation_colors, expression, column_clusters, annotations, survival,
    heatmap_png, heatmap_pdf, survival_png, survival_pdf, _user_id, row_clusters,
    _cohort, column_dendrogram, row_dendrogram, *,
    appearance: HeatmapAppearance = DEFAULT_HEATMAP_APPEARANCE,
    order_revision: tuple | None = None,
) -> None:
    """Render the TileSig heatmap and the Python cluster survival figure."""
    try:
        inputs = read_inputs(
            Path(expression), Path(row_clusters), Path(column_clusters),
            Path(annotations), Path(annotation_colors),
        )
        render_expression_heatmap(
            inputs,
            percentiles=(min_percentile, mid_percentile, max_percentile),
            colors=(min_color, mid_min_color, mid_color, mid_max_color, max_color),
            name=name,
            show_row_dendrogram=row_dendrogram,
            show_column_dendrogram=column_dendrogram,
            png_path=Path(heatmap_png),
            pdf_path=Path(heatmap_pdf),
            appearance=appearance,
            order_revision=order_revision,
        )
    except Exception:
        log.exception("The TileSig expression heatmap failed")
        queue.put(False)
        return

    try:
        if survival:
            from .cluster_survival import render_cluster_survival

            render_cluster_survival(survival, cluster_colors, survival_png, survival_pdf)
    except Exception:
        # Legacy behavior keeps a valid heatmap when a survival plot is unavailable.
        log.exception("The cluster survival plot failed")
    queue.put(True)


def _bind(function, **dependencies):
    bound = FunctionType(
        function.__code__, function.__globals__ | dependencies,
        function.__name__, function.__defaults__, function.__closure__,
    )
    bound.__kwdefaults__ = function.__kwdefaults__
    return bound


