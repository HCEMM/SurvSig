import re
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest
from PIL import Image

from survsig_remastered.heatmap_ordering import expression_order
from survsig_remastered.tilesig_expression import (
    DEFAULT_HEATMAP_APPEARANCE,
    HeatmapAppearance,
    render_tilesig_expression,
)


def _render(
    tmp_path, annotations, colors, *, appearance=DEFAULT_HEATMAP_APPEARANCE, show_gene_track=False,
    png_requested=True, pdf_requested=True,
):
    samples = annotations["Cluster"]
    roles = ["Mostly neuroendocrine", "Other genes"]
    matrix = pd.DataFrame(
        np.random.default_rng(42).normal(size=(12, len(samples))),
        index=[f"Gene {index}" for index in range(12)],
        columns=samples.index,
    )
    genes = pd.Series(roles * 6, index=matrix.index)
    gene_colors = dict(zip(roles, ("#E41A1C", "#377EB8"), strict=True)) if show_gene_track else None
    png, pdf = tmp_path / "heatmap.png", tmp_path / "heatmap.pdf"
    render_tilesig_expression(
        matrix, genes, samples, annotations, colors, order=expression_order(matrix, genes, samples),
        breaks=(-2., 0., 2.), colors=("#174F59", "#F5F2EA", "#9F4524"), name="Z-Score",
        show_row_dendrogram=True, show_column_dendrogram=True,
        png_path=png if png_requested else None, pdf_path=pdf if pdf_requested else None,
        appearance=appearance, gene_colors=gene_colors,
    )
    return png, pdf


def test_crowding_keeps_all_tracks_and_legends_with_a_wide_colored_body(tmp_path, monkeypatch):
    ts_appearance = pytest.importorskip("tilesig.appearance")
    from tilesig.name_layout import envelope

    sample_count = 81
    annotations = pd.DataFrame({
        "Cluster": np.resize(["S1", "S2"], sample_count),
        **{
            f"Detailed biospecimen characteristic {index}": np.resize(
                ["Present", "Absent", "Unknown"], sample_count,
            )
            for index in range(14)
        },
    })
    annotations.index = annotations.index.map(str)
    colors = {
        column: {label: color for label, color in zip(sorted(annotations[column].unique()), (
            "#E41A1C", "#377EB8", "#4DAF4A",
        ), strict=False)}
        for column in annotations
    }
    layouts = []
    draw = ts_appearance.draw_body

    def observe(plot, sink, layout):
        body = layout["heatmap_x"], layout["heatmap_y"], layout["heatmap_w"], layout["heatmap_h"]
        layouts.append((body, layout["top_h"]))
        assert body[2] >= .40 * layout["full_w"]
        assert body[3] >= .30 * layout["full_h"]
        assert len(plot.top_annotations) == len(annotations.columns)
        heatmap_bottom = body[1] + body[3]
        scale, annotation_legend = layout["legend_scenes"]
        assert heatmap_bottom < scale["box"][1]
        assert scale["box"][1] + scale["box"][3] < annotation_legend["box"][1]
        expected = {**{name: set(mapping) for name, mapping in colors.items()},
                    "Gene clusters": {"Mostly neuroendocrine", "Other genes"}}
        assert {legend.title: set(legend.labels) for legend, *_ in annotation_legend["layout"]["items"]} == expected
        x, y, w, h = annotation_legend["box"]
        assert x + w < layout["full_w"] and y + h < layout["full_h"]
        right_edge = body[0] - layout["left_extent"] - plot._appearance.mm(1)
        for node in layout["title_nodes"]:
            if node["component"] == "row_title":
                assert envelope(node, plot._appearance.font_family)[2] == pytest.approx(right_edge)
        draw(plot, sink, layout)

    monkeypatch.setattr(ts_appearance, "draw_body", observe)
    png, pdf = _render(tmp_path, annotations, colors, show_gene_track=True)
    assert len(layouts) == 2
    (x, y, width, _), top_height = layouts[0]
    with Image.open(png) as image:
        assert image.width == 2000
        # Inspect the actual colored bands rather than their surrounding text.
        bands = np.asarray(image.convert("RGB"))[round(y - top_height):round(y), round(x):round(x + width)]
        assert (bands.max(axis=2) < 32).mean() < .20
    assert re.search(rb"/MediaBox\s*\[\s*0\s+0\s+576\s+\d+\s*\]", pdf.read_bytes())


@pytest.mark.parametrize("outer_heatmap", [False, True])
def test_matrix_and_annotation_strokes_have_independent_switches_and_colors(tmp_path, monkeypatch, outer_heatmap):
    ts_appearance = pytest.importorskip("tilesig.appearance")
    annotations = pd.DataFrame({"Cluster": ["S1"] * 4 + ["S2"] * 4}, index=[f"S{i}" for i in range(8)])
    colors = {"Cluster": {"S1": "#E41A1C", "S2": "#377EB8"}}
    settings = replace(
        HeatmapAppearance(), outline=outer_heatmap, outline_color="#113355", outline_width=2.0,
        cell_outline=not outer_heatmap, cell_outline_color="#227744", cell_outline_width=0.5,
        annotation_outline=not outer_heatmap, annotation_outline_color="#AB1250", annotation_outline_width=1.5,
        annotation_cell_outline=outer_heatmap, annotation_cell_outline_color="#C41765", annotation_cell_outline_width=0.5,
    )
    devices = []
    draw = ts_appearance.draw_body

    def observe(plot, sink, layout):
        strings = []
        devices.append(strings)
        write = sink.write

        def capture(fragment):
            strings.append(fragment.lower())
            return write(fragment)

        sink.write = capture
        draw(plot, sink, layout)

    monkeypatch.setattr(ts_appearance, "draw_body", observe)
    _render(tmp_path, annotations, colors, appearance=settings)
    assert len(devices) == 2
    for fragments in devices:
        for color, tag, shown in (
            ("#113355", "<rect", outer_heatmap),
            ("#227744", "<line", not outer_heatmap),
            ("#ab1250", "<rect", not outer_heatmap),
            ("#c41765", "<line", outer_heatmap),
        ):
            matches = [piece for piece in fragments if f'stroke="{color}"' in piece]
            assert bool(matches) == shown
            assert all(piece.startswith(tag) for piece in matches)


def test_explicit_matrix_and_annotation_grids_render_below_old_reference_threshold(tmp_path, monkeypatch):
    ts_appearance = pytest.importorskip("tilesig.appearance")
    ts_pdf = pytest.importorskip("tilesig.unicode_pdf")

    # Stacking the scale and rotating long row titles leaves more space for cells.
    sample_count = 205
    annotations = pd.DataFrame(
        {"Cluster": np.resize(["S1", "S2"], sample_count)}, index=[f"S{i}" for i in range(sample_count)],
    )
    colors = {"Cluster": {"S1": "#E41A1C", "S2": "#377EB8"}}
    settings = replace(HeatmapAppearance(), annotation_outline=False, outline=False)
    baseline, _ = _render(tmp_path / "baseline", annotations, colors, appearance=settings, pdf_requested=False)
    forced = replace(
        settings, cell_outline=True, cell_outline_color="#123456", annotation_cell_outline=True,
        annotation_cell_outline_color="#654321",
    )
    cells = []
    strokes = []
    draw = ts_appearance.draw_body
    draw_pdf_op = ts_pdf.UnicodePdfSink._draw_op

    def observe_body(plot, sink, layout):
        pitch_pt = layout["cell_w"] / plot._appearance.pt(1)
        edge = layout["heatmap_y"] - plot._appearance.mm(1)
        cells.append((pitch_pt, layout, (round(edge - layout["top_h"]), round(edge))))
        draw(plot, sink, layout)

    def observe_pdf_op(sink, canvas, page_height, op):
        if op[0] in ("line", "lines") and op[-2] is not None:
            rgb = tuple(round(channel * 255) for channel in op[-2])
            if rgb in ((0x12, 0x34, 0x56), (0x65, 0x43, 0x21)):
                count = len(op[1]) if op[0] == "lines" else 1
                strokes.append((rgb, count, op[-1]))
        draw_pdf_op(sink, canvas, page_height, op)

    monkeypatch.setattr(ts_appearance, "draw_body", observe_body)
    monkeypatch.setattr(ts_pdf.UnicodePdfSink, "_draw_op", observe_pdf_op)
    png, _ = _render(tmp_path, annotations, colors, appearance=forced, pdf_requested=False)
    _, pdf = _render(tmp_path, annotations, colors, appearance=forced, png_requested=False)
    (png_pitch, layout, (a0, a1)), (pdf_pitch, _, _) = cells
    assert pdf_pitch < 2 <= png_pitch
    assert pdf.read_bytes().startswith(b"%PDF-")
    assert sum(count for rgb, count, _ in strokes if rgb == (0x65, 0x43, 0x21)) == sample_count - 2
    assert sum(count for rgb, count, _ in strokes if rgb == (0x12, 0x34, 0x56)) > sample_count
    assert all(0 < width <= .25 for _, _, width in strokes)

    with Image.open(baseline) as off, Image.open(png) as on:
        original, with_grid = np.asarray(off.convert("RGB")), np.asarray(on.convert("RGB"))
    changed = (original != with_grid).any(axis=2)
    x0 = round(layout["heatmap_x"])
    x1 = round(layout["heatmap_x"] + layout["heatmap_w"])
    y0 = round(layout["heatmap_y"])
    y1 = round(layout["heatmap_y"] + layout["heatmap_h"])
    for band in (changed[y0:y1, x0:x1], changed[a0:a1, x0:x1]):
        assert .05 < band.mean() < .5


def test_subpixel_preview_samples_boundaries_but_pdf_batches_all(tmp_path):
    pytest.importorskip("tilesig")
    from tilesig.png_renderer import OrderedPngSink

    from survsig_remastered.tilesig_expression import _draw_dividers

    class Sink:
        def __init__(self):
            self.fragments = []
            self.operations = []

        def write(self, fragment):
            self.fragments.append(fragment)

        def _append_op(self, op):
            self.operations.append(op)

    box, count = (0, 0, 120, 25), 6_000
    preview, pdf = Sink(), Sink()
    _draw_dividers(preview, box, count, "#000000", .75, vertical=True, raster=True)
    _draw_dividers(pdf, box, count, "#000000", .75, vertical=True, raster=False)
    assert 20 < len(preview.fragments) <= box[2] // 2
    assert not preview.operations and not pdf.fragments
    (kind, lines, stroke, width), = pdf.operations
    assert kind == "lines" and len(lines) == count - 1
    assert stroke == (0., 0., 0.) and width == pytest.approx((box[2] / count) / 4)

    # At exactly one pixel per cell, lines centered on every pixel edge would
    # produce a uniform gray tint. Check the preview leaves visible spaces.
    raster = OrderedPngSink(120, 25)
    _draw_dividers(raster, box, 120, "#000000", .75, vertical=True, raster=True)
    path = tmp_path / "one-pixel-grid.png"
    raster.finalize(path, 120, 25)
    with Image.open(path) as image:
        middle = np.asarray(image.convert("RGB"))[12, 4:116, 0]
    assert (middle < 230).any() and (middle == 255).any()
