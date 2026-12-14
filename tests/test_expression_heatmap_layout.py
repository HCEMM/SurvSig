"""Verify label and legend geometry on both native expression heatmap devices."""

import re
from itertools import combinations

import numpy as np
import pandas as pd
import pytest
from PIL import Image

from survsig_remastered.heatmap_ordering import expression_order
from survsig_remastered.tilesig_expression import (
    HeatmapAppearance,
    render_tilesig_expression,
)


@pytest.fixture(scope="module")
def split_data():
    # A narrow S5 split used to be replaced by an ellipsis.
    matrix = pd.DataFrame(
        np.random.default_rng(42).normal(size=(50, 81)),
        index=[f"GENE{i}" for i in range(50)], columns=[f"Sample{i}" for i in range(81)],
    )
    rows = pd.Series(np.repeat(["NON-NE GENES", "NE GENES"], 25), index=matrix.index)
    columns = pd.Series(np.repeat(["S1", "S2", "S3", "S4", "S5"], [24, 21, 19, 16, 1]), index=matrix.columns)
    tracks = pd.DataFrame({
        "Cluster": columns,
        "NAPY": np.resize(["ASCL1", "YAP1"], 81),
        "EMT": np.resize(["Epithelial", "Mesenchymal"], 81),
    })
    colors = {
        "Cluster": dict(zip(columns.unique(), ["red", "blue", "green", "purple", "orange"], strict=True)),
        "NAPY": {"ASCL1": "red", "YAP1": "yellow"},
        "EMT": {"Epithelial": "green", "Mesenchymal": "magenta"},
    }
    return matrix, rows, columns, tracks, colors, expression_order(matrix, rows, columns)


@pytest.fixture
def render(tmp_path, monkeypatch, split_data):
    native = pytest.importorskip("tilesig.appearance")
    from tilesig.name_layout import envelope

    matrix, rows, columns, tracks, colors, order = split_data
    captured = []
    draw = native.draw_body
    paint = native._text

    def observe(plot, sink, layout):
        labels = {}

        def capture(target, x, y, text, size, anchor="start", bold=False, rotation=None, **kwargs):
            # The annotation labels are drawn before the identically named legends.
            if text in tracks.columns and text not in labels:
                labels[text] = {
                    "x": x, "y": y, "text": text, "size": size, "anchor": anchor, "bold": bold, "rotation": rotation,
                }
            return paint(target, x, y, text, size, anchor, bold=bold, rotation=rotation, **kwargs)

        with monkeypatch.context() as patch:
            patch.setattr(native, "_text", capture)
            draw(plot, sink, layout)
        legends = {}
        for scene in layout["legend_scenes"]:
            x, y, _, _ = scene["box"]
            for legend, dx, dy, item in scene["layout"]["items"]:
                legends[legend.title] = (
                    (x + dx, y + dy, x + dx + item["width"], y + dy + item["height"]), legend,
                )
        units = plot._appearance
        boxes = [envelope(node, units.font_family) for node in (*layout["title_nodes"], *labels.values())]
        for left, top, right, bottom in boxes + [box for box, _ in legends.values()]:
            assert 0 <= left < right <= layout["full_w"]
            assert 0 <= top < bottom <= layout["full_h"]
        captured.append((units, layout, labels, legends))

    monkeypatch.setattr(native, "draw_body", observe)

    def draw_heatmap(appearance, *, pdf_only=False):
        png = tmp_path / "heatmap.png"
        pdf = tmp_path / "heatmap.pdf"
        render_tilesig_expression(
            matrix, rows, columns, tracks, colors, order=order,
            breaks=(-2., 0., 2.), colors=("blue", "white", "red"), name="Exp(log2)",
            show_row_dendrogram=True, show_column_dendrogram=True, appearance=appearance,
            gene_colors={"NON-NE GENES": "blue", "NE GENES": "red"},
            png_path=None if pdf_only else png, pdf_path=pdf,
        )
        if not pdf_only:
            with Image.open(png) as image:
                assert image.size == (captured[0][1]["full_w"], captured[0][1]["full_h"])
        width, height = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)\s*\]", pdf.read_bytes()).groups()
        assert (float(width), float(height)) == pytest.approx((captured[-1][1]["full_w"], captured[-1][1]["full_h"]))
        assert len(captured) == (1 if pdf_only else 2)
        return captured

    return draw_heatmap


def test_default_preserves_narrow_split_and_long_titles_with_scale_above_annotations(render):
    for _, layout, _, legends in render(HeatmapAppearance()):
        assert layout["full_w"] == layout["full_h"]
        titles = {node["text"]: node for node in layout["title_nodes"]}
        assert set(titles) == {"S1", "S2", "S3", "S4", "S5", "NON-NE GENES", "NE GENES"}
        assert abs(titles["NON-NE GENES"]["rotation"]) == 90
        assert set(legends) == {"Exp(log2)", "Cluster", "NAPY", "EMT", "Gene clusters"}
        scale, _ = legends.pop("Exp(log2)")
        assert scale[3] < min(box[1] for box, _ in legends.values())


def test_manual_type_and_angles_reach_both_devices_without_overlapping_track_names(render):
    from tilesig.name_layout import envelope

    style = HeatmapAppearance(
        sample_title_size=11., gene_title_size=10., gene_font_size=5.,
        annotation_font_size=9., legend_title_size=11., legend_label_size=8.,
        sample_title_rotation=45, gene_title_rotation=0, annotation_rotation=90,
    )
    for units, layout, labels, legends in render(style):
        assert layout["row_name_nodes"]
        assert all(node["size"] == pytest.approx(units.pt(5)) for node in layout["row_name_nodes"])
        for node in layout["title_nodes"]:
            sample = node["component"] == "column_title"
            assert node["size"] == pytest.approx(units.pt(11 if sample else 10))
            assert abs(node["rotation"]) == (45 if sample else 0)
        assert set(labels) == {"Cluster", "NAPY", "EMT"}
        for label in labels.values():
            assert abs(label["rotation"]) == 90
            assert label["size"] == pytest.approx(units.pt(9))
        for a, b in combinations([envelope(n, units.font_family) for n in labels.values()], 2):
            assert min(a[2], b[2]) <= max(a[0], b[0]) or min(a[3], b[3]) <= max(a[1], b[1])
        assert legends and all((legend.title_size, legend.label_size) == (11, 8) for _, legend in legends.values())


@pytest.mark.parametrize("side,position,ratio", [
    ("Left", "Above", 16 / 9), ("Right", "Below", 3 / 4),
    ("Top", "Left", 16 / 9), ("Bottom", "Right", 3 / 4),
])
def test_legend_positions_and_aspect_ratio(render, side, position, ratio):
    style = HeatmapAppearance(legend_position=side, scale_position=position, aspect_ratio=ratio)
    for _, layout, _, legends in render(style):
        assert layout["full_w"] / layout["full_h"] == pytest.approx(ratio, rel=.003)
        x, y = layout["heatmap_x"], layout["heatmap_y"]
        right, bottom = x + layout["heatmap_w"], y + layout["heatmap_h"]
        for box, _ in legends.values():
            assert {"Left": box[2] < x, "Right": box[0] > right,
                    "Top": box[3] < y, "Bottom": box[1] > bottom}[side]
        scale, _ = legends.pop("Exp(log2)")
        assert legends
        for box, _ in legends.values():
            assert {"Above": scale[3] < box[1], "Below": scale[1] > box[3],
                    "Left": scale[2] < box[0], "Right": scale[0] > box[2]}[position]


@pytest.mark.parametrize("scale,annotations", [(True, False), (False, True), (False, False)])
def test_optional_legend_groups(render, scale, annotations):
    style = HeatmapAppearance(expression_legend=scale, annotation_legends=annotations, legend_position="Left")
    (_, layout, _, legends), = render(style, pdf_only=True)
    assert ("Exp(log2)" in legends) == scale
    assert ("Cluster" in legends) == annotations
    assert all(box[2] < layout["heatmap_x"] for box, _ in legends.values())
