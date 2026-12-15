"""Draw expression heatmaps with matching TileSig preview and download settings."""

from __future__ import annotations

from contextlib import ExitStack
from dataclasses import dataclass, replace
from math import ceil, floor, log10
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Lock
from typing import TYPE_CHECKING, Literal

import numpy as np

from .heatmap_layout import cluster_titles, device_size, fit_expression, pack_legends
from .heatmap_layout import (
    fit_device as _fit_device,  # noqa: F401 - shared with correlation_heatmap
)

if TYPE_CHECKING:
    import pandas as pd

    from .heatmap_ordering import ExpressionOrder


_PNG_SIZE = 2000
_PNG_DPI = 215
_PDF_SIZE = (576, 576)
_PDF_DPI = 72
# TileSig registers shared ReportLab fonts during PDF finalization.
_PDF_FONT_LOCK = Lock()
# TileSig reserves three points around a title with a transparent fill.
_COLUMN_TITLE_PADDING = {"fill": None}
MAX_SHOWN_GENE_LABELS = 100


@dataclass(frozen=True)
class HeatmapAppearance:
    gene_labels: Literal["Auto", "Hide", "Show"] = "Auto"
    outline: bool = True
    annotation_legends: bool = True
    split_gap_mm: float = 1.0
    gene_split_gap_mm: float | None = None
    sample_cluster_track: bool = True
    gene_cluster_track: bool = True
    expression_legend: bool = True
    annotation_height_mm: float | None = None
    color_cluster_labels: bool = True
    outline_color: str = "#000000"
    outline_width: float = 1.0
    annotation_outline: bool = True
    annotation_outline_color: str = "#000000"
    annotation_outline_width: float = 0.75
    cell_outline: bool = False
    cell_outline_color: str = "#000000"
    cell_outline_width: float = 0.25
    annotation_cell_outline: bool = False
    annotation_cell_outline_color: str = "#000000"
    annotation_cell_outline_width: float = 0.25
    aspect_ratio: float | None = None
    legend_position: Literal["Auto", "Right", "Left", "Bottom", "Top"] = "Auto"
    scale_position: Literal["Above", "Below", "Left", "Right"] = "Above"
    gene_font_size: float | None = None
    sample_title_size: float = 14.
    gene_title_size: float = 14.
    annotation_font_size: float | None = None
    legend_title_size: float = 12.
    legend_label_size: float = 10.
    sample_title_rotation: int = 0
    gene_title_rotation: int | None = None
    annotation_rotation: int = 0
    sample_labels: Literal["Hide", "Show"] = "Hide"
    sample_font_size: float | None = None
    gene_name_rotation: int = 0
    sample_name_rotation: int = 90
    sample_group_label: str | None = None


DEFAULT_HEATMAP_APPEARANCE = HeatmapAppearance()


def _shown_label_style(count: int) -> dict:
    return {"fontsize": max(6., min(12., 480. / count)), "fontfamily": "Arial"}


def _row_label_style(n_rows: int, mode: str) -> dict | None:
    if mode == "Show" and n_rows > 0:
        return _shown_label_style(n_rows)
    if mode == "Auto" and 0 < n_rows <= MAX_SHOWN_GENE_LABELS:
        fontsize = max(6., 20 * (MAX_SHOWN_GENE_LABELS - n_rows) / MAX_SHOWN_GENE_LABELS)
        return {"fontsize": fontsize, "fontfamily": "Arial"}
    return None


def _name_pitch(names, style, angle):
    """Space per name in points, with the angle measured from the normal to its axis."""
    if not style:
        return 0.
    pitch = 1.15 * style["fontsize"]
    # Measuring every long, rotated ID cannot enlarge an already full page.
    if angle % 180 == 0 or len(names) * pitch >= 12_000:
        return pitch
    from tilesig import max_text_height

    return max(pitch, 1 + max(
        max_text_height(names, gp=style, rot=angle, dpi=dpi, unit="pt")
        for dpi in (_PDF_DPI, _PNG_DPI)
    ))


def _legend_ticks(breaks: tuple[float, ...]) -> np.ndarray:
    # ComplexHeatmap 2.18 uses pretty(range(breaks) inset by 5%, n=3).
    low, high = breaks[0], breaks[-1]
    inset = (high - low) * 0.05
    low, high = low + inset, high - inset
    cell = (high - low) / 3
    if cell <= 0:
        return np.asarray(breaks)
    base = 10.0 ** floor(log10(cell))
    unit = base
    for candidate, bias in ((2 * base, 1.5), (5 * base, 2.75), (10 * base, 1.5)):
        if candidate - cell < bias * (cell - unit):
            unit = candidate
    start = floor(low / unit + 1e-10)
    stop = ceil(high / unit - 1e-10)
    return np.arange(start, stop + 1, dtype=float) * unit


def _display_linkage(axis):
    from tilesig import Dendrogram, merge_dendrogram
    from tilesig.parent_dendrogram import _DisplayLinkage

    if len(axis.order) < 2:
        return None
    children = {
        str(label): Dendrogram(tree.linkage, labels=tree.original_ids)
        for label, tree in axis.slices.items()
    }
    if axis.parent is None:
        if len(children) != 1:
            raise ValueError("Every split dendrogram needs its parent linkage.")
        tree = next(iter(children.values()))
    else:
        parent = Dendrogram(axis.parent.linkage, labels=axis.parent.original_ids)
        tree = merge_dendrogram(parent, children)
    if tree.leaf_labels != tuple(map(str, axis.order)):
        raise ValueError(
            "Dendrogram leaves do not follow the supplied expression heatmap order."
        )
    display = tree.to_linkage(labels=axis.order).view(_DisplayLinkage)
    display._display_leaf_positions = 5.0 + 10.0 * np.arange(len(axis.order))
    display._display_item_tree = True
    display._preserve_item_heights = True
    if axis.parent is not None:
        display._parent_boundary = max(child.height for child in children.values())
    return display


def _slice_spans(plot, layout, axis):
    from tilesig.slice_geometry import gap_at, slice_gaps

    if axis == "row":
        start, cell = layout["heatmap_y"], layout["cell_h"]
        bounds = plot._get_bounds(layout["n_rows"], plot.row_breaks)
    else:
        start, cell = layout["heatmap_x"], layout["cell_w"]
        bounds = plot._get_bounds(layout["n_cols"], plot.col_breaks)
    gaps = slice_gaps(plot, axis)
    for index, (begin, end) in enumerate(bounds):
        length = (end - begin) * cell
        yield start, length, end - begin
        if index + 1 < len(bounds):
            start += length + gap_at(gaps, index)


def _reference_cell_size(plot, legends, position, size, style, pitch):
    # Measure once on the smaller physical device so labels fit both exports.
    # Reuse the plot's prepared matrix and trees.
    appearance = plot._appearance
    plot._appearance = replace(appearance, dpi=_PDF_DPI)
    try:
        layout = fit_expression(plot, legends, size, position=position, style=style, name_pitch=pitch)
    finally:
        plot._appearance = appearance
        plot.__dict__.pop("_shared_body", None)
    return layout["cell_w"], layout["cell_h"]


def _draw_dividers(sink, box, count, stroke, width, *, vertical, raster):
    if count < 2:
        return
    x, y, w, h = box
    step = (w if vertical else h) / count
    # Around one pixel per cell, adjacent antialiased lines can blend into a
    # uniform tint. Sample real edges far enough apart to leave visible gaps.
    # The PDF retains every edge at any zoom.
    stride = min(ceil(3 / step), count // 2) if raster and step < 1.5 else 1
    stroke_width = min(width, step * stride / 4)
    positions = range(stride, count, stride)
    offsets = (index * step for index in positions)
    segments = (
        ((x + offset, y, x + offset, y + h) for offset in offsets) if vertical
        else ((x, y + offset, x + w, y + offset) for offset in offsets)
    )
    if not raster and len(positions) >= 512:
        from matplotlib.colors import to_rgb

        # TileSig's PDF sink batches native vector line segments into one path.
        sink._append_op(("lines", list(segments), to_rgb(stroke), stroke_width))
        return
    for x1, y1, x2, y2 in segments:
        sink.write(
            f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" '
            f'stroke="{stroke}" stroke-width="{stroke_width}"/>'
        )


def _draw_annotation_borders(plot, sink, layout, appearance, *, raster):
    from tilesig.annotation_layout import ordered
    from tilesig.graphics import color

    units = plot._appearance
    stroke = color(appearance.annotation_outline_color)
    width = units.pt(appearance.annotation_outline_width)
    grid_color = color(appearance.annotation_cell_outline_color)
    grid_width = units.pt(appearance.annotation_cell_outline_width)
    for side, cursor, axis in (
        ("top", layout["heatmap_y"] - units.mm(1), "column"),
        ("left", layout["heatmap_x"] - units.mm(1), "row"),
    ):
        spans = tuple(_slice_spans(plot, layout, axis))
        for track, gap in ordered(plot, getattr(plot, f"{side}_annotations"), backwards=True):
            thickness = plot._annot_height(track)
            cursor -= thickness
            for start, length, count in spans:
                box = (start, cursor, length, thickness) if side == "top" else (cursor, start, thickness, length)
                if appearance.annotation_outline:
                    bx, by, bw, bh = box
                    sink.write(
                        f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="none" '
                        f'stroke="{stroke}" stroke-width="{min(width, thickness / 4)}"/>'
                    )
                if appearance.annotation_cell_outline:
                    _draw_dividers(sink, box, count, grid_color, grid_width, vertical=side == "top", raster=raster)
            cursor -= gap


def _draw_heatmap_cell_grid(plot, sink, layout, appearance, *, raster):
    from tilesig.graphics import color

    stroke = color(appearance.cell_outline_color)
    width = plot._appearance.pt(appearance.cell_outline_width)
    rows = tuple(_slice_spans(plot, layout, "row"))
    columns = tuple(_slice_spans(plot, layout, "column"))
    for y, h, row_count in rows:
        for x, w, column_count in columns:
            box = x, y, w, h
            _draw_dividers(sink, box, column_count, stroke, width, vertical=True, raster=raster)
            _draw_dividers(sink, box, row_count, stroke, width, vertical=False, raster=raster)


def render_tilesig_expression(
    matrix: pd.DataFrame,
    row_split: pd.Series,
    column_split: pd.Series,
    annotations: pd.DataFrame,
    annotation_colors: dict[str, dict[str, str]],
    *,
    order: ExpressionOrder,
    breaks: tuple[float, ...],
    colors: tuple[str, ...],
    name: str,
    show_row_dendrogram: bool,
    show_column_dendrogram: bool,
    png_path: Path | None = None,
    pdf_path: Path | None = None,
    annotation_size: float = 8.0,
    annotation_font_size: int = 12,
    row_title_rot: int = 0,
    pdf_size: tuple[int, int] = _PDF_SIZE,
    appearance: HeatmapAppearance = DEFAULT_HEATMAP_APPEARANCE,
    gene_colors: dict[str, str] | None = None,
) -> None:
    """Export the heatmap to the requested TileSig devices."""
    if png_path is None and pdf_path is None:
        return

    from tilesig import (
        Heatmap,
        HeatmapAnnotation,
        Legend,
        colorRamp2,
        max_text_height,
        max_text_width,
        rowAnnotation,
    )
    from tilesig.appearance import draw_body
    from tilesig.png_renderer import OrderedPngSink
    from tilesig.unicode_pdf import UnicodePdfSink

    row_label_style = _row_label_style(len(matrix), appearance.gene_labels)
    if row_label_style and appearance.gene_font_size is not None:
        row_label_style["fontsize"] = appearance.gene_font_size
    column_label_style = _shown_label_style(len(matrix.columns)) if appearance.sample_labels == "Show" else None
    if column_label_style and appearance.sample_font_size is not None:
        column_label_style["fontsize"] = appearance.sample_font_size
    # Explicit Show retains every name on either axis. Only Auto can skip rows.
    auto_rows = row_label_style is not None and appearance.gene_labels == "Auto"
    pitch = (
        _name_pitch(matrix.columns, column_label_style, appearance.sample_name_rotation - 90),
        0. if auto_rows else _name_pitch(matrix.index, row_label_style, appearance.gene_name_rotation),
    )
    png_size = device_size((_PNG_SIZE, _PNG_SIZE), appearance.aspect_ratio)
    pdf_size = device_size(pdf_size, appearance.aspect_ratio)
    width_mm = min(png_size[0] / _PNG_DPI, pdf_size[0] / _PDF_DPI) * 25.4
    height_mm = min(png_size[1] / _PNG_DPI, pdf_size[1] / _PDF_DPI) * 25.4
    scale = colorRamp2(breaks, colors, na_col="#BEBEBE")
    title_gp = {"fontfamily": "Arial", "fontface": "bold"}
    gene_palette = {
        str(label): gene_colors[str(label)]
        for label in order.rows.slices if gene_colors and str(label) in gene_colors
    }
    gene_title_gp = {**title_gp, "fontsize": appearance.gene_title_size}
    sample_title_gp = {**title_gp, "fontsize": appearance.sample_title_size}
    if appearance.gene_title_rotation is not None:
        row_title_rot = appearance.gene_title_rotation
    elif not row_title_rot:
        longest = max_text_width(list(order.rows.slices), gp=gene_title_gp, dpi=_PDF_DPI)
        if longest > min(30, .15 * width_mm):
            row_title_rot = 90
    if appearance.color_cluster_labels:
        sample_palette = annotation_colors.get("Cluster", {})
        gene_title_gp["col"] = [gene_palette.get(str(label), "black") for label in order.rows.slices]
        sample_title_gp["col"] = [sample_palette.get(str(label), "black") for label in order.columns.slices]
    display_linkages = {
        "row": _display_linkage(order.rows) if show_row_dendrogram else None,
        "col": _display_linkage(order.columns) if show_column_dendrogram else None,
    }
    annotations = annotations.reindex(matrix.columns).astype("string")
    if not appearance.sample_cluster_track:
        annotations = annotations.drop(columns="Cluster", errors="ignore")
    elif appearance.sample_group_label and "Cluster" in annotations:
        annotations = annotations.rename(columns={"Cluster": appearance.sample_group_label})
        annotation_colors = {**annotation_colors, appearance.sample_group_label: annotation_colors["Cluster"]}
    track_height = appearance.annotation_height_mm
    if track_height is None:
        n_tracks = len(annotations.columns)
        track_height = min(annotation_size, max(4.5, (0.32 * height_mm) / max(1, n_tracks)))
    track_gp = {
        **title_gp, "fontsize": appearance.annotation_font_size or min(annotation_font_size, 2.5 * track_height),
    }
    heights = None
    if appearance.annotation_rotation or appearance.annotation_font_size:
        # Keep each rotated title within its own colored track on both devices.
        heights = []
        for label in annotations:
            extent = max(
                max_text_height(str(label), gp=track_gp, rot=appearance.annotation_rotation, dpi=dpi)
                for dpi in (_PDF_DPI, _PNG_DPI)
            )
            heights.append(max(track_height, 1 + extent))
    annotation = (
        HeatmapAnnotation(
            df=annotations,
            col=annotation_colors,
            na_col="#D3D3D3",
            border=False,
            show_legend=False,
            annotation_name_side="left",
            simple_anno_size=track_height, annotation_height=heights,
            gap=25.4 / 72,
            annotation_name_gp=track_gp, annotation_name_rot=-appearance.annotation_rotation,
        )
        if len(annotations.columns)
        else None
    )
    show_gene_track = len(gene_palette) > 1 and appearance.gene_cluster_track
    gene_annotation = (
        rowAnnotation(
            df=row_split.astype("string").rename("Gene clusters").to_frame(),
            col={"Gene clusters": gene_palette}, show_legend=False,
            show_annotation_name=False, simple_anno_size=4, na_col="#D3D3D3",
        )
        if show_gene_track else None
    )
    ticks = _legend_ticks(breaks)
    legend_breaks, legend_colors = list(breaks), list(colors)
    if ticks[0] < breaks[0]:
        legend_breaks.insert(0, ticks[0])
        legend_colors.insert(0, colors[0])
    if ticks[-1] > breaks[-1]:
        legend_breaks.append(ticks[-1])
        legend_colors.append(colors[-1])
    legend_style = {
        "title_gp": {"fontsize": appearance.legend_title_size, "fontface": "bold"},
        "labels_gp": {"fontsize": appearance.legend_label_size},
    }
    color_legend = Legend(
        col_fun=colorRamp2(legend_breaks, legend_colors),
        at=ticks,
        title=name,
        **legend_style,
    )
    annotation_legends = [
        Legend(
            title=column, labels=list(mapping), colors=list(mapping.values()), ncol=2, **legend_style,
        )
        for column in annotations
        if appearance.annotation_legends and (mapping := annotation_colors.get(column))
    ]
    if appearance.annotation_legends and show_gene_track:
        annotation_legends.append(Legend(
            title="Gene clusters", labels=list(gene_palette), colors=list(gene_palette.values()), ncol=2,
            **legend_style,
        ))
    legends, position = pack_legends(color_legend, annotation_legends, width_mm, height_mm, appearance)
    gene_titles = cluster_titles(order.rows.slices, gene_title_gp)
    sample_titles = cluster_titles(order.columns.slices, sample_title_gp, sample=True)
    row_gap = appearance.split_gap_mm if appearance.gene_split_gap_mm is None else appearance.gene_split_gap_mm
    reference_size = round(width_mm * _PDF_DPI / 25.4), round(height_mm * _PDF_DPI / 25.4)
    needs_reference = auto_rows
    row_label_fontsize, row_label_stride = None, 1

    with ExitStack() as staging:
        pending = []
        for path, (width, height), dpi, device in (
            (png_path, png_size, _PNG_DPI, "png"),
            (pdf_path, pdf_size, _PDF_DPI, "pdf"),
        ):
            if path is None:
                continue
            path.parent.mkdir(parents=True, exist_ok=True)
            stage = (
                Path(
                    staging.enter_context(
                        TemporaryDirectory(prefix=".heatmap-", dir=path.parent)
                    )
                )
                / path.name
            )
            pending.append((stage, path))
            plot = Heatmap(
                matrix,
                name=name,
                col=scale,
                top_annotation=annotation,
                left_annotation=gene_annotation,
                ordering=None,
                row_order=order.rows.order,
                column_order=order.columns.order,
                row_split=row_split,
                column_split=column_split,
                cluster_rows=False,
                cluster_columns=False,
                show_row_dend=show_row_dendrogram,
                show_column_dend=show_column_dendrogram,
                show_parent_dend_line=True,
                row_dend_width=10,
                column_dend_height=10,
                row_title=gene_titles,
                column_title=sample_titles,
                row_title_rot=row_title_rot,
                column_title_rot=appearance.sample_title_rotation,
                row_title_gp=gene_title_gp,
                column_title_gp=sample_title_gp,
                show_row_names=row_label_style is not None,
                show_column_names=column_label_style is not None,
                font_family="Arial",
                label_policy="all",
                row_names_gp=row_label_style,
                column_names_gp=column_label_style,
                row_names_rot=appearance.gene_name_rotation,
                column_names_rot=appearance.sample_name_rotation,
                # The default 60 mm in TileSig abbreviates long identifiers.
                row_names_max_width=1000,
                column_names_max_height=1000,
                border=appearance.outline,
                border_gp={"col": appearance.outline_color, "lwd": appearance.outline_width},
                row_gap=row_gap,
                column_gap=appearance.split_gap_mm,
                show_heatmap_legend=False,
                dpi=dpi,
                width=100,
                height=100,
                z_score=False,
                symmetric=False,
                vmin=breaks[0],
                vmax=breaks[-1],
                use_raster=True,
                raster_resize_mat=False,
                na_col="#BEBEBE",
            )
            # TileSig 0.1.3 uses this identity-bound display slot for shared trees.
            plot._shared_display_linkages = display_linkages
            if needs_reference:
                _, cell_h = _reference_cell_size(plot, legends, position, reference_size, appearance, pitch)
                # Skip evenly spaced labels before reducing automatic type below 6 pt.
                row_label_fontsize = appearance.gene_font_size or min(
                    row_label_style["fontsize"], max(6., cell_h / 1.15),
                )
                final_style = {**row_label_style, "fontsize": row_label_fontsize}
                step = _name_pitch(matrix.index, final_style, appearance.gene_name_rotation)
                row_label_stride = max(1, ceil((step - 1e-8) / cell_h))
                needs_reference = False
            if row_label_fontsize is not None:
                plot._name_gp["row"]["fontsize"] = row_label_fontsize
            layout = fit_expression(plot, legends, (width, height), position=position, style=appearance,
                                    name_pitch=pitch)
            if row_label_stride > 1:
                layout["row_name_nodes"] = layout["row_name_nodes"][::row_label_stride]
            width, height = layout["full_w"], layout["full_h"]
            if device == "png":
                sink = OrderedPngSink(width, height)
                sink.font_family = plot._appearance.font_family
                sink.dpi = dpi
            else:
                sink = UnicodePdfSink(width, height, dpi, plot._appearance.font_family)
            draw_body(plot, sink, layout)
            if appearance.cell_outline:
                _draw_heatmap_cell_grid(plot, sink, layout, appearance, raster=device == "png")
            if appearance.annotation_outline or appearance.annotation_cell_outline:
                _draw_annotation_borders(plot, sink, layout, appearance, raster=device == "png")
            if device == "pdf":
                with _PDF_FONT_LOCK:
                    sink.finalize(stage, width, height)
            else:
                sink.finalize(stage, width, height)
        for stage, path in pending:
            stage.replace(path)
