from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from PIL import Image

from survsig_remastered.heatmap_ordering import expression_order
from survsig_remastered.tilesig_expression import (
    _COLUMN_TITLE_PADDING,
    _fit_device,
    _legend_ticks,
    _row_label_style,
    HeatmapAppearance,
    render_tilesig_expression,
)


def test_auto_name_threshold_and_explicit_large_gene_list():
    assert _row_label_style(100, "Auto")["fontsize"] == 6.
    assert _row_label_style(101, "Auto") is None
    assert _row_label_style(101, "Show")["fontsize"] == 6.
    assert _row_label_style(1, "Hide") is None


@pytest.mark.parametrize("gene_count,angles", [(120, (0, 90)), (13, (-45, 45)), (8, (90, 0))])
def test_explicit_names_follow_heatmap_order_and_fit_native_devices(tmp_path, monkeypatch, gene_count, angles):
    native = pytest.importorskip("tilesig.appearance")
    from tilesig.name_layout import envelope

    sample_count = 12
    matrix = pd.DataFrame(
        np.random.default_rng(42).normal(size=(gene_count, sample_count)),
        index=[f"GENE-{i}" for i in range(gene_count)],
        columns=[f"TCGA-EX-{i:04d}-01A" for i in range(sample_count)],
    )
    # This ID exceeds TileSig's original 60 mm name limit on both devices.
    matrix.columns = [*matrix.columns[:-1], "Sample-with-a-long-identifier-" * 3]
    rows = pd.Series(np.resize(["G1", "G2"], gene_count), index=matrix.index)
    columns = pd.Series(np.resize(["S1", "S2"], sample_count), index=matrix.columns)
    order = expression_order(matrix, rows, columns)
    draw = native.draw_body
    devices = []

    def observe(plot, sink, layout):
        units = plot._appearance
        devices.append(units.dpi)
        for axis, ids, angle, size in (
            ("row", order.rows.order, angles[0], 5.),
            ("column", order.columns.order, angles[1], 6.5),
        ):
            nodes = layout[f"{axis}_name_nodes"]
            assert [node["text"] for node in nodes] == list(ids)
            assert all(node["rotation"] == -angle for node in nodes)
            assert all(node["size"] == pytest.approx(units.pt(size)) for node in nodes)
            boxes = [envelope(node, units.font_family) for node in nodes]
            for left, top, right, bottom in boxes:
                assert 0 <= left < right <= layout["full_w"]
                assert 0 <= top < bottom <= layout["full_h"]
            along = 1 if axis == "row" else 0
            assert all(a[along + 2] < b[along] for a, b in zip(boxes, boxes[1:]))
        draw(plot, sink, layout)

    monkeypatch.setattr(native, "draw_body", observe)
    render_tilesig_expression(
        matrix, rows, columns, pd.DataFrame(index=matrix.columns), {},
        order=order, breaks=(-2., 0., 2.), colors=("blue", "white", "red"), name="Z-Score",
        show_row_dendrogram=True, show_column_dendrogram=True,
        png_path=tmp_path / "labels.png", pdf_path=tmp_path / "labels.pdf",
        appearance=HeatmapAppearance(
            gene_labels="Show", sample_labels="Show", gene_font_size=5., sample_font_size=6.5,
            gene_name_rotation=angles[0], sample_name_rotation=angles[1],
        ),
    )
    assert devices == [215, 72]


@pytest.mark.parametrize("gene_count", [100, 101])
def test_large_expression_exports_do_not_send_zero_font_size_to_tilesig(tmp_path, gene_count):
    pytest.importorskip("tilesig")
    matrix = pd.DataFrame(
        np.random.default_rng(42).normal(size=(gene_count, 4)),
        index=[f"gene{i}" for i in range(gene_count)],
        columns=["a", "b", "c", "d"],
    )
    rows = pd.Series("Genes", index=matrix.index)
    columns = pd.Series(["S1", "S1", "S2", "S2"], index=matrix.columns)
    png = tmp_path / "heatmap.png"
    pdf = tmp_path / "heatmap.pdf"
    render_tilesig_expression(
        matrix, rows, columns, pd.DataFrame(index=matrix.columns), {},
        order=expression_order(matrix, rows, columns),
        breaks=(-1, 0, 1),
        colors=("blue", "white", "red"),
        name="Expression",
        show_row_dendrogram=False,
        show_column_dendrogram=True,
        png_path=png,
        pdf_path=pdf,
    )
    assert png.is_file() and pdf.is_file()


def test_legend_ticks_follow_legacy_range_and_spacing():
    assert _legend_ticks(
        (-2.4293006, -0.6496953, 0.0, 0.6579795, 2.3848705)
    ).tolist() == [-4, -2, 0, 2, 4]


@pytest.mark.parametrize("angle", [0, 45])
def test_annotation_dense_heatmap_labels_are_readable_in_both_exports(tmp_path, monkeypatch, angle):
    pytest.importorskip("tilesig")
    from tilesig import appearance as tilesig_appearance
    from tilesig.name_layout import envelope

    matrix = pd.DataFrame(
        np.random.default_rng(42).normal(size=(48, 36)),
        index=[f"GENE{i}" for i in range(48)],
        columns=[f"Sample{i}" for i in range(36)],
    )
    rows = pd.Series(np.repeat(["G1", "G2"], 24), index=matrix.index)
    columns = pd.Series(np.repeat(["S1", "S2"], 18), index=matrix.columns)
    annotations = pd.DataFrame({
        f"Annotation {index}": np.tile(["Group A", "Group B", "Group C"], 12)
        for index in range(16)
    }, index=matrix.columns)
    colors = dict.fromkeys(annotations, {"Group A": "#008800", "Group B": "#888800", "Group C": "#880088"})
    labels = []
    original_draw = tilesig_appearance.draw_body

    def report(plot, sink, layout):
        names = layout["row_name_nodes"]
        assert not layout["column_name_nodes"]
        assert all(name["rotation"] == -angle for name in names)
        boxes = [envelope(name, plot._appearance.font_family) for name in names]
        assert all(previous[3] < following[1] for previous, following in zip(boxes, boxes[1:]))
        assert all(name["size"] >= plot._appearance.pt(6) for name in names)
        labels.append([name["text"] for name in names])
        return original_draw(plot, sink, layout)

    monkeypatch.setattr(tilesig_appearance, "draw_body", report)
    render_tilesig_expression(
        matrix, rows, columns, annotations, colors, order=expression_order(matrix, rows, columns),
        breaks=(-2.0, 0.0, 2.0), colors=("blue", "white", "red"), name="Expression",
        show_row_dendrogram=True, show_column_dendrogram=True,
        appearance=HeatmapAppearance(gene_name_rotation=angle),
        png_path=tmp_path / "dense.png", pdf_path=tmp_path / "dense.pdf",
    )
    assert labels[0] == labels[1]
    assert (2 if angle else 20) <= len(labels[0]) <= 48


@pytest.mark.parametrize("dpi", [72, 215])
@pytest.mark.parametrize("tree_height", [0, 6, 16])
def test_column_titles_keep_a_fixed_clearance_from_visible_top(dpi, tree_height):
    tilesig = pytest.importorskip("tilesig")
    from tilesig.name_layout import envelope

    matrix = pd.DataFrame(
        [[-1.0, 0.0, 1.0, 2.0], [1.0, 0.5, 0.0, 1.5]],
        index=["Gene A", "Gene B"],
        columns=["a", "b", "c", "d"],
    )
    annotations = tilesig.HeatmapAnnotation(
        df=pd.DataFrame({"Cluster": ["Low", "Low", "High", "High"]}, index=matrix.columns)
    )
    plot = tilesig.Heatmap(
        matrix,
        column_split=["Low", "Low", "High", "High"],
        column_dend_height=tree_height,
        show_column_dend=bool(tree_height),
        column_title_gp=_COLUMN_TITLE_PADDING,
        top_annotation=annotations,
        show_heatmap_legend=False,
        dpi=dpi,
    )
    legend = tilesig.PackedLegends(tilesig.Legend(labels=["A"], colors=["blue"]))
    size = plot._appearance.mm(160)
    layout = _fit_device(plot, [legend], (size, size))
    boxes = [
        envelope({**title, "title_padding": 0.0}, plot._appearance.font_family)
        for title in layout["title_nodes"]
        if title["component"] == "column_title"
    ]

    assert len(boxes) == 2
    _, visible_top, _, dendrogram_height = layout["column_dend_box"]
    assert dendrogram_height == pytest.approx(plot._appearance.mm(tree_height))
    assert visible_top - max(box[3] for box in boxes) == pytest.approx(
        plot._appearance.mm(1) + plot._appearance.pt(3)
    )
    assert min(box[1] for box in boxes) >= plot._appearance.mm(2) - 1e-8
    assert layout["heatmap_y"] + layout["heatmap_h"] == pytest.approx(
        size - plot._appearance.mm(2)
    )


@pytest.mark.parametrize("pdf_size", [(576, 576), (1008, 1152)])
def test_legacy_expression_export_preserves_device_and_stages_both_formats(
    tmp_path, monkeypatch, pdf_size
):
    pytest.importorskip("tilesig")
    from tilesig.png_renderer import OrderedPngSink
    from tilesig.unicode_pdf import UnicodePdfSink

    genes = pd.Index(["B", "A"])
    samples = pd.Index(["s2", "s1", "s3"])
    matrix = pd.DataFrame(
        [[-1.0, 0.0, 1.0], [1.0, 0.5, 0.0]], index=genes, columns=samples
    )
    empty_tree = np.empty((0, 4))
    gene_tree = SimpleNamespace(
        original_ids=genes,
        ordered_ids=genes[::-1],
        linkage=np.array([[1.0, 0.0, 1.0, 2.0]]),
    )
    group_one = SimpleNamespace(
        original_ids=samples[:2],
        ordered_ids=samples[:2],
        linkage=np.array([[0.0, 1.0, 1.0, 2.0]]),
    )
    group_two = SimpleNamespace(
        original_ids=samples[2:], ordered_ids=samples[2:], linkage=empty_tree
    )
    parent_ids = pd.Index(["S1", "S2"])
    parent = SimpleNamespace(
        original_ids=parent_ids,
        ordered_ids=parent_ids[::-1],
        linkage=np.array([[1.0, 0.0, 2.0, 2.0]]),
    )
    order = SimpleNamespace(
        rows=SimpleNamespace(
            order=genes[::-1], slices={"Genes": gene_tree}, parent=None
        ),
        columns=SimpleNamespace(
            order=samples[[2, 0, 1]],
            slices={"S2": group_two, "S1": group_one},
            parent=parent,
        ),
    )
    png = tmp_path / "heatmap.png"
    pdf = tmp_path / "heatmap.pdf"

    def render(*, png_path=png, pdf_path=pdf):
        render_tilesig_expression(
            matrix,
            pd.Series("Genes", index=genes),
            pd.Series(["S1", "S1", "S2"], index=samples),
            pd.DataFrame(
                {"Cluster": ["S1", "S1", "S2"], "Subtype": ["A", None, "B"]},
                index=samples,
            ),
            {
                "Cluster": {"S1": "#112233", "S2": "#332211"},
                "Subtype": {"A": "#336699", "B": "#996633"},
            },
            order=order,
            breaks=(-1.0, -0.5, 0.0, 0.5, 1.0),
            colors=("#31336D", "#62829E", "#F1F1F1", "#79141F", "#D60A0D"),
            name="Z-Score",
            show_row_dendrogram=True,
            show_column_dendrogram=True,
            png_path=png_path,
            pdf_path=pdf_path,
            pdf_size=pdf_size,
        )

    render()
    with Image.open(png) as result:
        assert result.size == (2000, 2000)
        assert result.info["dpi"] == pytest.approx((215, 215), abs=0.02)
        colors = {
            color for _, color in result.convert("RGB").getcolors(maxcolors=65536)
        }
        assert (
            51,
            34,
            17,
        ) in colors  # Leftmost split S2 is included in the cluster track.
        assert (
            211,
            211,
            211,
        ) in colors  # Missing subtype uses the legacy light-grey fill.
    data = pdf.read_bytes()
    width, height = pdf_size
    assert f"/MediaBox [ 0 0 {width} {height} ]".encode() in data
    assert b"/Font" in data

    previous_png = png.read_bytes()

    def fail_pdf(*_args):
        raise OSError("simulated PDF error")

    def fail_png(*_args):
        raise OSError("simulated PNG error")

    png_only = tmp_path / "separate" / png.name
    pdf_only = tmp_path / "separate" / pdf.name
    with monkeypatch.context() as patch:
        patch.setattr(UnicodePdfSink, "finalize", fail_pdf)
        render(png_path=png_only, pdf_path=None)
    with monkeypatch.context() as patch:
        patch.setattr(OrderedPngSink, "finalize", fail_png)
        render(png_path=None, pdf_path=pdf_only)
    assert png_only.read_bytes() == previous_png
    assert pdf_only.read_bytes() == data

    monkeypatch.setattr(UnicodePdfSink, "finalize", fail_pdf)
    with pytest.raises(OSError, match="simulated PDF error"):
        render()
    assert png.read_bytes() == previous_png
    assert pdf.read_bytes() == data
    assert sorted(item.name for item in tmp_path.iterdir()) == [
        "heatmap.pdf",
        "heatmap.png",
        "separate",
    ]


def test_custom_appearance_reaches_native_png_and_pdf(tmp_path, monkeypatch):
    pytest.importorskip("tilesig")
    from tilesig import appearance as tilesig_appearance

    from survsig_remastered.heatmap_ordering import expression_order

    matrix = pd.DataFrame(
        [[-2.0, 0.0, 1.0, 3.0], [1.0, 0.5, 0.0, 3.0], [0.0, 1.0, 2.0, 3.0]],
        index=["GENE-A", "GENE-B", "GENE-C"],
        columns=["a", "b", "c", "d"],
    )
    rows = pd.Series(["Left", "Left", "Right"], index=matrix.index)
    columns = pd.Series(["Low", "Low", "High", "High"], index=matrix.columns)
    annotations = columns.rename("Group").to_frame()
    order = expression_order(matrix, rows, columns)
    draws = []
    original_draw = tilesig_appearance.draw_body

    def report(plot, sink, layout):
        draws.append((
            plot._appearance.dpi,
            plot._visual_options["body_border"],
            plot.row_gap_pixels,
            plot.col_gap_pixels,
            tuple(node["text"] for node in layout["row_name_nodes"]),
            len(layout["legend_scenes"]),
            len(plot.top_annotations),
        ))
        return original_draw(plot, sink, layout)

    monkeypatch.setattr(tilesig_appearance, "draw_body", report)
    for mode in ("Hide", "Show"):
        png = tmp_path / f"{mode}.png"
        pdf = tmp_path / f"{mode}.pdf"
        render_tilesig_expression(
            matrix, rows, columns, annotations, {"Group": {"Low": "#789abc", "High": "#efcd9a"}},
            order=order,
            breaks=(-2.0, 0.0, 3.0), colors=("#4269a1", "#ffffff", "#d4362a"),
            name="Expression", show_row_dendrogram=False, show_column_dendrogram=False,
            png_path=png, pdf_path=pdf,
            appearance=HeatmapAppearance(mode, False, False, 2.5),
        )
        with Image.open(png) as result:
            assert result.size == (2000, 2000)
        assert pdf.read_bytes().startswith(b"%PDF")

    assert [item[0] for item in draws] == [215, 72, 215, 72]
    for dpi, outlined, row_gap, column_gap, names, legends, tracks in draws:
        assert not outlined
        assert row_gap == column_gap == pytest.approx(2.5 * dpi / 25.4)
        assert legends == tracks == 1
    assert all(not item[4] for item in draws[:2])
    assert all(item[4] == tuple(order.rows.order) for item in draws[2:])


@pytest.mark.parametrize("color_cluster_labels", [True, False])
def test_cluster_track_palettes_and_independent_gaps_match_across_devices(tmp_path, monkeypatch, color_cluster_labels):
    pytest.importorskip("tilesig")
    from tilesig import appearance as tilesig_appearance


    matrix = pd.DataFrame(np.arange(16).reshape(4, 4), index=list("abcd"), columns=list("wxyz"))
    rows = pd.Series(["G1", "G1", "G2", "G2"], index=matrix.index)
    columns = pd.Series(["S1", "S1", "S2", "S2"], index=matrix.columns)
    annotations = pd.DataFrame({"Cluster": columns, "Gender": ["X", "X", "Y", "Y"]})
    sample_colors = {"S1": "#bb1122", "S2": "#2244bb"}
    colors = {"Cluster": sample_colors, "Gender": {"X": "black", "Y": "red"}}
    gene_colors = {"G1": "#123456", "G2": "#654321"}
    draws = []
    draw_body = tilesig_appearance.draw_body

    def report(plot, sink, layout):
        dpmm = plot._appearance.dpi / 25.4
        draws.append((
            plot.row_gap_pixels / dpmm, plot.col_gap_pixels / dpmm,
            tuple(item.df.columns[0] for item in plot.top_annotations),
            tuple(item.df.columns[0] for item in plot.left_annotations),
            {node["full_text"]: node["color"] for node in layout["title_nodes"]},
            len(layout["legend_scenes"]),
        ))
        return draw_body(plot, sink, layout)

    monkeypatch.setattr(tilesig_appearance, "draw_body", report)
    png, pdf = tmp_path / "painted.png", tmp_path / "painted.pdf"
    render_tilesig_expression(
        matrix, rows, columns, annotations, colors, order=expression_order(matrix, rows, columns),
        breaks=(0.0, 7.5, 15.0), colors=("blue", "white", "red"), name="Expression",
        show_row_dendrogram=True, show_column_dendrogram=True, png_path=png, pdf_path=pdf,
        gene_colors=gene_colors,
        appearance=HeatmapAppearance(
            annotation_legends=False, expression_legend=False, sample_cluster_track=False,
            split_gap_mm=1.5, gene_split_gap_mm=2.5, annotation_height_mm=5,
            color_cluster_labels=color_cluster_labels,
        ),
    )
    assert len(draws) == 2
    title_palette = {**gene_colors, **sample_colors}
    if not color_cluster_labels:
        title_palette = dict.fromkeys(title_palette, "#000000")
    for row_gap, column_gap, top, left, title_colors, legend_count in draws:
        assert (row_gap, column_gap) == pytest.approx((2.5, 1.5))
        assert top == ("Gender",) and left == ("Gene clusters",)
        assert title_colors == title_palette
        assert legend_count == 0
    assert pdf.read_bytes().startswith(b"%PDF")
    with Image.open(png) as result:
        assert result.size == (2000, 2000)
