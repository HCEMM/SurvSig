"""TileSig rendering for the existing sample and gene correlation heatmaps."""

from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .heatmap_ordering import ExpressionOrder, _group_label, expression_order
from .tilesig_expression import (
    _COLUMN_TITLE_PADDING,
    _PDF_FONT_LOCK,
    _display_linkage,
    _fit_device,
    _legend_ticks,
)

_CORRELATION_PALETTE = ("#0000FF", "#EEEEEE", "#FF0000")
_PREVIEW_SIZE = 800
_LEGACY_PDF_SIZE = 504


@dataclass(frozen=True)
class CorrelationInputs:
    matrix: pd.DataFrame
    split: pd.Series
    annotations: pd.DataFrame
    annotation_colors: dict[str, dict[str, str]]


@dataclass(frozen=True)
class _CorrelationStyle:
    order: ExpressionOrder
    breaks: tuple[float, ...]
    colors: tuple[str, ...]


@dataclass(frozen=True)
class _CorrelationPreview:
    revision: tuple
    style: _CorrelationStyle


def read_correlation_inputs(
    matrix_path: Path,
    clusters_path: Path,
    annotation_colors_path: Path,
    *,
    preserve_cluster_labels: bool = False,
) -> CorrelationInputs:
    """Apply the legacy last-column ID convention and align to cluster CSV order."""
    columns = pd.read_csv(matrix_path, nrows=0).columns
    if len(columns) < 2:
        raise ValueError("The correlation CSV needs values and a final ID column.")
    matrix = pd.read_csv(
        matrix_path, converters={columns[-1]: str}, float_precision="round_trip"
    )
    rows = pd.Index(matrix.pop(columns[-1]))
    matrix.index = rows

    cluster_converters = {0: str, "Cluster": str} if preserve_cluster_labels else {0: str}
    clusters = pd.read_csv(clusters_path, converters=cluster_converters)
    clusters = clusters.set_index(clusters.columns[0])
    colors = pd.read_csv(
        annotation_colors_path,
        dtype={"column": str, "color": str},
        converters={"type": str} if preserve_cluster_labels else None,
    )
    return _correlation_inputs(matrix, clusters, colors, preserve_cluster_labels)


def _correlation_inputs(matrix, clusters, colors, preserve_cluster_labels):
    if not matrix.index.is_unique or not clusters.index.is_unique or "Cluster" not in clusters:
        raise ValueError("The correlation heatmap needs unique IDs and a Cluster column.")
    ids = clusters.index[clusters.index.isin(matrix.columns)]
    if ids.empty or not ids.isin(matrix.index).all():
        raise ValueError(
            "The correlation matrix and clusters have incompatible identifiers."
        )
    matrix = matrix.loc[ids, ids]
    if not all(map(pd.api.types.is_numeric_dtype, matrix.dtypes)):
        matrix = matrix.apply(pd.to_numeric, errors="raise")
    clusters = clusters.loc[ids]
    labels = clusters["Cluster"]
    numeric = labels
    if preserve_cluster_labels:
        parsed = pd.to_numeric(labels, errors="coerce")
        if (parsed.map(_group_label) == labels).all():
            numeric = parsed
    if pd.api.types.is_numeric_dtype(numeric):
        # ComplexHeatmap constructs the factor from sorted numeric levels.
        levels = [_group_label(value) for value in sorted(numeric.dropna().unique())]
        categorical = pd.Categorical(
            labels.map(_group_label).where(labels.notna()), categories=levels
        )
        split = pd.Series(categorical, index=ids, name="Cluster")
    else:
        split = labels.copy()
    annotations = clusters.map(_group_label).where(clusters.notna())
    palettes = {
        name: dict(zip(group["type"].map(_group_label), group["color"], strict=True))
        for name, group in colors.groupby("column", sort=False)
    }
    return CorrelationInputs(matrix, split, annotations, palettes)


def correlation_color_scale(
    matrix: pd.DataFrame,
) -> tuple[tuple[float, ...], tuple[str, ...]]:
    """Reproduce ComplexHeatmap 2.18's automatic numeric correlation palette."""
    values = matrix.to_numpy(dtype=float).ravel()
    if np.isinf(values).any():
        raise ValueError("The correlation matrix cannot contain infinite values.")
    values = values[~np.isnan(values)]
    if not len(values):
        raise ValueError("The correlation matrix does not contain finite values.")
    distinct = pd.unique(values)
    low, high = float(distinct.min()), float(distinct.max())
    if len(distinct) == 1:
        # A constant matrix's legacy default is a random categorical color.
        color = _CORRELATION_PALETTE[int(np.sign(low)) + 1]
        return (low,), (color,)
    positive_fraction = np.count_nonzero(values > 0) / np.count_nonzero(values)
    if 0.25 < positive_fraction < 0.75:
        absolute = np.abs(values)
        high = float(
            np.quantile(absolute, 0.99) if len(distinct) >= 100 else absolute.max()
        )
        low = -high
    elif len(distinct) >= 100:
        lower, upper = np.quantile(values, [0.01, 0.99])
        inside = np.count_nonzero((distinct > lower) & (distinct < upper))
        if lower != upper and inside != 1:
            low, high = float(lower), float(upper)
    return (low, (low + high) / 2, high), _CORRELATION_PALETTE


def _correlation_style(inputs: CorrelationInputs) -> _CorrelationStyle:
    order = expression_order(inputs.matrix, inputs.split, inputs.split)
    breaks, colors = correlation_color_scale(inputs.matrix)
    return _CorrelationStyle(order, breaks, colors)


def _matrix_palette(breaks, colors):
    from tilesig import Legend, colorRamp2

    if len(breaks) == 1:
        value = breaks[0]
        legend = Legend(labels=[f"{value:g}"], colors=list(colors), title="Correlation")
        return {value: colors[0]}, legend, {}

    color_mapping = colorRamp2(breaks, colors, na_col="#BEBEBE")
    ticks = _legend_ticks(breaks)
    legend_breaks, legend_colors = list(breaks), list(colors)
    if ticks[0] < breaks[0]:
        legend_breaks.insert(0, ticks[0])
        legend_colors.insert(0, colors[0])
    if ticks[-1] > breaks[-1]:
        legend_breaks.append(ticks[-1])
        legend_colors.append(colors[-1])
    legend = Legend(
        col_fun=colorRamp2(legend_breaks, legend_colors), at=ticks, title="Correlation"
    )
    return color_mapping, legend, {"vmin": breaks[0], "vmax": breaks[-1]}


def render_correlation_heatmap(
    inputs: CorrelationInputs, title: str, output_stem: Path
) -> tuple[Path, Path]:
    """Render on the original 800 px PNG and 7 inch PDF canvases."""
    png, pdf = output_stem.with_suffix(".png"), output_stem.with_suffix(".pdf")
    _render_correlation_devices(inputs, title, _correlation_style(inputs), (
        ("png", png, _PREVIEW_SIZE), ("pdf", pdf, _LEGACY_PDF_SIZE),
    ))
    return png, pdf


def _render_correlation_pdf(
    load: Callable[[], CorrelationInputs], title: str, style: _CorrelationStyle,
) -> bytes:
    """Recreate the preview's aligned input for a matching PDF download."""
    with TemporaryDirectory(prefix="survsig-correlation-pdf-") as temp_dir:
        pdf = Path(temp_dir) / "correlation.pdf"
        _render_correlation_devices(load(), title, style, (("pdf", pdf, _PREVIEW_SIZE),))
        return pdf.read_bytes()


def _render_correlation_devices(inputs, title, style, devices) -> None:
    from tilesig import Heatmap, HeatmapAnnotation, Legend, PackedLegends
    from tilesig.appearance import draw_body
    from tilesig.png_renderer import OrderedPngSink
    from tilesig.unicode_pdf import UnicodePdfSink

    matrix, split = inputs.matrix, inputs.split
    order = style.order
    color_mapping, color_legend, color_range = _matrix_palette(style.breaks, style.colors)
    annotation = HeatmapAnnotation(
        df=inputs.annotations.astype("string"),
        col=inputs.annotation_colors,
        annotation_name_side="left",
        annotation_name_gp={"fontsize": 12},
        simple_anno_size=5,
        border=True,
        gp={"col": "black", "lwd": 0.5},
        na_col="#BEBEBE",
        show_legend=False,
    )
    annotation_legends = [
        Legend(title=column, labels=list(mapping), colors=list(mapping.values()))
        for column in inputs.annotations
        if (mapping := inputs.annotation_colors.get(column))
    ]
    top_tree = _display_linkage(order.columns)
    title_style = {"fontsize": 20, "fontface": "bold"}
    # The legacy PNG omits DPI metadata and uses 72 px/in for type and layout.
    dpi = 72
    plot = Heatmap(
        matrix,
        name="Correlation",
        col=color_mapping,
        top_annotation=annotation,
        row_split=split,
        column_split=split,
        ordering=None,
        row_order=order.rows.order,
        column_order=order.columns.order,
        cluster_rows=False,
        cluster_columns=False,
        row_title=title,
        row_title_gp=title_style,
        column_title_gp={**title_style, **_COLUMN_TITLE_PADDING},
        show_row_names=False,
        show_column_names=False,
        show_row_dend=False,
        show_column_dend=True,
        show_parent_dend_line=True,
        column_dend_height=10,
        row_gap=3,
        column_gap=3,
        border=True,
        border_gp={"col": "black", "lwd": 1},
        dpi=dpi,
        width=100,
        height=100,
        font_family="Arial",
        show_heatmap_legend=False,
        z_score=False,
        symmetric=False,
        raster_resize_mat=False,
        na_col="#BEBEBE",
        **color_range,
    )
    plot._shared_display_linkages = {"row": None, "col": top_tree}

    parent = devices[0][1].parent
    parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".corr-", dir=parent) as stage_dir:
        stage = Path(stage_dir)
        for image_format, path, size in devices:
            legends = [PackedLegends(color_legend)]
            if annotation_legends:
                legends.append(
                    PackedLegends(
                        *annotation_legends, max_height=size / dpi * 25.4 - 4.0
                    )
                )
            layout = _fit_device(plot, legends, size)
            if image_format == "png":
                sink = OrderedPngSink(size, size)
                sink.font_family = plot._appearance.font_family
            else:
                sink = UnicodePdfSink(size, size, dpi, plot._appearance.font_family)
            draw_body(plot, sink, layout)
            if image_format == "pdf":
                with _PDF_FONT_LOCK:
                    sink.finalize(stage / path.name, size, size)
            else:
                sink.finalize(stage / path.name, size, size)
        for _, path, _ in devices:
            (stage / path.name).replace(path)


def corr_heatmap(
    user_id,
    selected_genes_dm_name,
    cluster_name,
    title,
    anno_colors_path,
    e,
    cluster_toggle,
):
    """Keep the original file-based callback for callers with exported CSV inputs."""
    from .heatmap_settings import file_fingerprint

    sources = tuple(map(Path, (selected_genes_dm_name, cluster_name, anno_colors_path)))
    _show_correlation(
        user_id, title, e, cluster_toggle,
        lambda: ("csv", tuple(file_fingerprint(path) for path in sources)),
        lambda: read_correlation_inputs(*sources, preserve_cluster_labels=title == "Genes"),
    )


def show_correlation_heatmap(
    user_id,
    matrix: pd.DataFrame,
    clusters: pd.Series,
    title: str,
    colors: pd.DataFrame,
    panels,
    paired: bool,
    *,
    matrix_revision=None,
) -> Callable[[], bytes] | None:
    """Draw the correlation PNG and return a callable for its matching PDF."""
    clusters = clusters.copy()
    colors = colors.copy()

    def revision():
        from .numerical_cache import _content_key

        matrix_key = _content_key(matrix) if matrix_revision is None else matrix_revision
        return "matrix", matrix_key, tuple(clusters.items()), tuple(
            colors.loc[:, ["column", "type", "color"]].itertuples(index=False, name=None)
        )

    def load():
        # The CSV reader treated all axis IDs as strings. Preserve that alignment
        # for numeric-looking sample or gene identifiers too.
        working = matrix.copy(deep=False)
        working.index = working.index.map(str)
        working.columns = working.columns.map(str)
        groups = clusters.to_frame(name="Cluster")
        groups.index = groups.index.map(str)
        return _correlation_inputs(working, groups, colors, preserve_cluster_labels=True)

    return _show_correlation(user_id, title, panels, paired, revision, load, defer_pdf=True)


def _plot_exists(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def _show_correlation(user_id, title, panels, paired, revision, load, *, defer_pdf=False):
    import streamlit as st
    from .session_artifacts import ensure_directory

    is_gene = title == "Genes"
    panel = panels[int(is_gene)] if paired else st.columns(3)[1]
    subject = "genes" if is_gene else "samples"
    stem = (
        Path("result_data") / f"result_data_{user_id}" / f"corr_hm_{subject}{user_id}"
    )
    png, pdf = stem.with_suffix(".png"), stem.with_suffix(".pdf")
    cache_key = f"_correlation_plot_revision:{subject}"
    try:
        version = user_id, title, revision()
        cached = st.session_state.get(cache_key)
        if defer_pdf:
            if not isinstance(cached, _CorrelationPreview) or cached.revision != version or not _plot_exists(png):
                inputs = load()
                style = _correlation_style(inputs)
                ensure_directory(png.parent)
                _render_correlation_devices(inputs, title, style, (("png", png, _PREVIEW_SIZE),))
                pdf.unlink(missing_ok=True)
                cached = _CorrelationPreview(version, style)
                st.session_state[cache_key] = cached
        elif version != cached or not all(map(_plot_exists, (png, pdf))):
            ensure_directory(png.parent)
            render_correlation_heatmap(load(), title, stem)
            st.session_state[cache_key] = version
        panel.image(str(png))
        return partial(_render_correlation_pdf, load, title, cached.style) if defer_pdf else None
    except (
        ImportError,
        OSError,
        RuntimeError,
        TypeError,
        ValueError,
        KeyError,
    ) as error:
        st.session_state.pop(cache_key, None)
        for path in (png, pdf):
            path.unlink(missing_ok=True)
        panel.image("style_items/error.svg", width="stretch")
        panel.warning(f"The correlation heatmap could not be drawn. {error}")
        return None
