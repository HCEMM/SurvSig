import re

import pytest
from PIL import Image


def test_ssgsea_uses_the_current_expression_palette_with_legacy_defaults():
    from survsig_remastered.ssgsea_heatmap import _color_settings

    assert _color_settings({}) == (
        (1, 50, 99),
        ("#31336D", "#62829E", "#F1F1F1", "#79141F", "#D60A0D"),
    )
    assert _color_settings(
        {"perc_setting": (5, 94), "top_color_hm": "#B32145", "middle_color_hm": "#FFFAFA"}
    ) == (
        (5, 49, 94),
        ("#31336D", "#62829E", "#FFFAFA", "#79141F", "#B32145"),
    )


def _heatmap_fragment(*, at_threshold=False):
    from types import SimpleNamespace

    import pandas as pd

    from survsig_remastered.ssgsea_heatmap import render_survival_heatmap

    groups = pd.Series(["Low", "Low", "High", "High"], index=["S1", "S2", "S3", "S4"])
    matrix = pd.DataFrame([[2., 4., 1., 3.], [4., 3., 6., 5.]], columns=groups.index, index=["A", "B"])
    if at_threshold:
        matrix = pd.DataFrame(
            [[i, 2., 3., 4.] for i in range(100)] + [[1.] * 4],
            columns=groups.index, index=[f"Gene{i}" for i in range(101)],
        )
        matrix["Intermediate"] = 1.
    data = SimpleNamespace(cohort="George-SCLC", cache_token="layout-test", expression=matrix)
    render_survival_heatmap(
        data, matrix.index, matrix.columns, groups, pd.DataFrame(index=groups.index),
        {"Low": "#377EB8", "High": "#E41A1D"}, None,
    )


def test_ssgsea_heatmap_exports_current_layout_and_reset_is_local(monkeypatch):
    from dataclasses import replace
    from unittest.mock import Mock

    from streamlit.testing.v1 import AppTest

    from survsig_remastered import ssgsea_heatmap as module
    from survsig_remastered.tilesig_expression import DEFAULT_HEATMAP_APPEARANCE

    order = Mock(wraps=module.expression_order)
    draw = Mock(wraps=module.render_tilesig_expression)
    download = Mock()
    monkeypatch.setattr(module, "expression_order", order)
    monkeypatch.setattr(module, "render_tilesig_expression", draw)
    monkeypatch.setattr(module, "render_plot_downloads", download)
    app = AppTest.from_function(_heatmap_fragment, default_timeout=15)
    app.session_state.heatmap_gene_title_rotation = -45
    app.session_state.heatmap_gene_labels = "Hide"
    app.session_state.heatmap_sample_labels = "Show"
    app.run()
    assert not app.exception and not app.error
    assert draw.call_args.kwargs["appearance"] == DEFAULT_HEATMAP_APPEARANCE
    assert app.selectbox(key="ssgsea_heatmap_gene_title_rotation").value == 90
    assert app.selectbox(key="ssgsea_heatmap_gene_labels").value == "Auto"
    assert app.selectbox(key="ssgsea_heatmap_sample_labels").value == "Hide"
    assert app.number_input(key="ssgsea_heatmap_sample_font_size").disabled
    assert any(box.value == "2 genes · 4 samples" for box in app.caption)
    app.selectbox(key="ssgsea_heatmap_gene_labels").select("Show")
    app.selectbox(key="ssgsea_heatmap_sample_labels").select("Show").run()
    app.number_input(key="ssgsea_heatmap_gene_font_size").set_value(7.)
    app.number_input(key="ssgsea_heatmap_sample_font_size").set_value(6.)
    app.selectbox(key="ssgsea_heatmap_gene_name_rotation").select(45)
    app.selectbox(key="ssgsea_heatmap_sample_name_rotation").select(-45)
    app.selectbox(key="ssgsea_heatmap_aspect_ratio").select("4:3")
    app.selectbox(key="ssgsea_heatmap_scale_position").select("Below")
    app.selectbox(key="ssgsea_heatmap_gene_title_rotation").select(0)
    app.number_input(key="ssgsea_heatmap_legend_title_size").set_value(10.)
    app.toggle(key="ssgsea_heatmap_cell_outline").set_value(True).run()
    assert not app.exception and not app.error
    expected = replace(DEFAULT_HEATMAP_APPEARANCE, aspect_ratio=4/3, scale_position="Below",
                       gene_labels="Show", sample_labels="Show", gene_font_size=7., sample_font_size=6.,
                       gene_name_rotation=45, sample_name_rotation=-45,
                       gene_title_rotation=0, legend_title_size=10., cell_outline=True)
    assert draw.call_count == 3 and draw.call_args.kwargs["appearance"] == expected
    app.run()
    assert draw.call_count == 3
    callbacks = download.call_args.kwargs["render_on_download"]
    assert callbacks["Download PNG"]().startswith(b"\x89PNG")
    assert callbacks["Download PDF"]().startswith(b"%PDF")
    assert draw.call_count == 4 and draw.call_args.kwargs["appearance"] == expected
    app.button(key="ssgsea_heatmap_reset").click().run()
    assert not app.exception and not app.error
    assert draw.call_args.kwargs["appearance"] == DEFAULT_HEATMAP_APPEARANCE
    assert app.session_state.heatmap_gene_title_rotation == -45
    assert app.session_state.heatmap_gene_labels == "Hide"
    assert app.session_state.heatmap_sample_labels == "Show"
    assert order.call_count == 1


def test_ssgsea_label_controls_count_displayed_rows_and_samples():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_function(_heatmap_fragment, kwargs={"at_threshold": True}, default_timeout=15).run()
    assert not app.exception and not app.error
    assert app.number_input(key="ssgsea_heatmap_gene_font_size").disabled
    assert any("101 genes · 4 samples" in box.value and "Show" in box.value for box in app.caption)
    app.selectbox(key="ssgsea_surv_scale").select("Z-Scored").run()
    assert not app.exception and not app.error
    assert any(box.value == "100 genes · 4 samples" for box in app.caption)
    assert not app.number_input(key="ssgsea_heatmap_gene_font_size").disabled
    assert app.number_input(key="ssgsea_heatmap_sample_font_size").disabled


def test_ssgsea_renders_groups_and_rectangular_pdf_with_native_tilesig(tmp_path, monkeypatch):
    pytest.importorskip("tilesig")
    from survsig_remastered import ssgsea_heatmap

    expression = tmp_path / "hm_exp.csv"
    expression.write_text(
        "gene,004,003,001,002,skip\n"
        "A,2,5,4,0,9\nB,1,7,2,4,9\nC,8,2,3,7,9\nD,4,3,6,5,9\n"
    )
    column_groups = tmp_path / "patient_groups.csv"
    column_groups.write_text("sample,Groups\n003,Low\n002,High\n001,Low\n004,High\n")
    row_groups = tmp_path / "gene_clusters.csv"
    row_groups.write_text(
        "Names,Cluster\nC,Signature\nConstantGene,Signature\n"
        "A,Signature\nB,Signature\nD,Signature\n"
    )
    annotations = tmp_path / "anno.csv"
    annotations.write_text(
        "Samples,NAPY,Cluster\n004,A,High\n003,N,Low\n002,A,High\n001,N,Low\nskip,N,\n"
    )
    palette = tmp_path / "colors.csv"
    palette.write_text(
        "column,type,color\nNAPY,A,#FD8A8A\nNAPY,N,#8FEBC8\n"
        "Cluster,Low,#377EB8\nCluster,High,#E41A1D\nCluster,Unused,#444444\n"
    )
    png = tmp_path / "ssgsea.png"
    pdf = tmp_path / "ssgsea.pdf"

    render = ssgsea_heatmap.render_tilesig_expression

    def check_legend_order(
        matrix, row_split, column_split, annotations, annotation_colors, **kwargs
    ):
        assert list(annotation_colors["Cluster"]) == ["High", "Low"]
        return render(matrix, row_split, column_split, annotations, annotation_colors, **kwargs)

    monkeypatch.setattr(ssgsea_heatmap, "render_tilesig_expression", check_legend_order)
    ssgsea_heatmap.py_hm_ssgsea_surv(
        ht_name="Expression",
        ht_top_annotation_color=str(palette),
        ht_expression_path=str(expression),
        column_cluster_path=str(column_groups),
        ht_top_annotation_path=str(annotations),
        ht_png=str(png),
        ht_pdf=str(pdf),
        user_id="test-session",
        ht_row_cluster_path=str(row_groups),
        dataset_option="George-SCLC",
        dendrogram_display=False,
        dendrogram_display_gene=True,
    )

    with Image.open(png) as image:
        assert image.size == (2000, 2000)
        assert image.info["dpi"] == pytest.approx((215, 215), abs=0.1)
    assert re.search(rb"/MediaBox\s*\[\s*0\s+0\s+1008\s+1152\s*\]", pdf.read_bytes())
