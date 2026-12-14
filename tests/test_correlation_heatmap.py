import numpy as np
import pandas as pd
import pytest
from PIL import Image

from survsig_remastered.correlation_heatmap import (
    correlation_color_scale,
    read_correlation_inputs,
    render_correlation_heatmap,
)


@pytest.fixture
def correlation_inputs(tmp_path):
    matrix = tmp_path / "embedding.csv"
    matrix.write_text("s1,s2,s3,row_id\n1,-0.5,0.2,s1\n-0.5,1,0.3,s2\n0.2,0.3,1,s3\n")
    clusters = tmp_path / "clusters.csv"
    clusters.write_text("Samples,Cluster\ns3,10\nexcluded,1\ns2,2\ns1,2\n")
    colors = tmp_path / "colors.csv"
    colors.write_text("column,type,color\nCluster,2,#2468AC\nCluster,10,#964321\n")
    return read_correlation_inputs(matrix, clusters, colors)


def test_correlation_csv_alignment_uses_cluster_order_and_last_id_column(
    correlation_inputs,
):
    assert correlation_inputs.matrix.index.tolist() == ["s3", "s2", "s1"]
    assert correlation_inputs.matrix.columns.tolist() == ["s3", "s2", "s1"]
    assert correlation_inputs.matrix.loc["s1", "s2"] == -0.5
    assert correlation_inputs.split.cat.categories.tolist() == ["2", "10"]
    assert correlation_inputs.annotations["Cluster"].tolist() == ["10", "2", "2"]
    assert correlation_inputs.annotation_colors["Cluster"]["10"] == "#964321"


def test_gene_correlation_preserves_numeric_looking_uploaded_labels(tmp_path):
    matrix = tmp_path / "embedding.csv"
    matrix.write_text("g1,g2,row_id\n1,0.2,g1\n0.2,1,g2\n")
    clusters = tmp_path / "clusters.csv"
    clusters.write_text("Samples,Cluster\ng2,01\ng1,1\n")
    colors = tmp_path / "colors.csv"
    colors.write_text("column,type,color\nCluster,01,#2468AC\nCluster,1,#964321\n")

    inputs = read_correlation_inputs(matrix, clusters, colors, preserve_cluster_labels=True)

    assert inputs.split.tolist() == ["01", "1"]
    assert inputs.annotations["Cluster"].tolist() == ["01", "1"]
    assert inputs.annotation_colors["Cluster"] == {"01": "#2468AC", "1": "#964321"}


def test_correlation_color_scale_matches_r_automatic_domains():
    symmetric = pd.DataFrame(np.linspace(-1, 0.8, 120).reshape(10, 12))
    limit = np.quantile(np.abs(symmetric.to_numpy()), 0.99)
    breaks, colors = correlation_color_scale(symmetric)
    assert breaks == pytest.approx((-limit, 0, limit))
    assert colors == ("#0000FF", "#EEEEEE", "#FF0000")
    positive = pd.DataFrame([[0.1, 0.2], [0.2, 1.0]])
    assert correlation_color_scale(positive)[0] == pytest.approx((0.1, 0.55, 1.0))


def test_fixed_correlation_exports(correlation_inputs, tmp_path):
    pytest.importorskip("tilesig")
    png, pdf = render_correlation_heatmap(
        correlation_inputs, "Samples", tmp_path / "corr_hm_samplesexample"
    )
    assert png.name == "corr_hm_samplesexample.png"
    assert pdf.name == "corr_hm_samplesexample.pdf"
    with Image.open(png) as result:
        assert result.size == (800, 800)
        seen = {color for _, color in result.convert("RGB").getcolors(maxcolors=65536)}
        assert (36, 104, 172) in seen
        assert (150, 67, 33) in seen
    assert b"/MediaBox [ 0 0 504 504 ]" in pdf.read_bytes()


def test_in_memory_correlation_draws_legacy_plot_without_csv(
    monkeypatch, tmp_path, correlation_inputs
):
    pytest.importorskip("tilesig")
    from streamlit.testing.v1 import AppTest

    from survsig_remastered import correlation_heatmap

    monkeypatch.chdir(tmp_path)
    expected_png, _ = render_correlation_heatmap(
        correlation_inputs, "Samples", tmp_path / "expected"
    )
    orders = []
    layouts = []
    palettes = []
    order_expression = correlation_heatmap.expression_order
    fit_device = correlation_heatmap._fit_device
    render_devices = correlation_heatmap._render_correlation_devices

    def record_order(*args):
        order = order_expression(*args)
        orders.append(order)
        return order

    def record_layout(plot, legends, size):
        layout = fit_device(plot, legends, size)
        layouts.append(tuple(layout[key] for key in (
            "full_w", "full_h", "heatmap_x", "heatmap_y", "heatmap_w", "heatmap_h", "column_dend_box",
        )))
        return layout

    def record_palette(inputs, title, style, devices):
        palettes.append((devices[0][0], inputs.annotation_colors["Cluster"]))
        return render_devices(inputs, title, style, devices)

    monkeypatch.setattr(correlation_heatmap, "expression_order", record_order)
    monkeypatch.setattr(correlation_heatmap, "_fit_device", record_layout)
    monkeypatch.setattr(correlation_heatmap, "_render_correlation_devices", record_palette)
    app = AppTest.from_string("""
import pandas as pd
import streamlit as st
from survsig_remastered.correlation_heatmap import show_correlation_heatmap

ids = ["s1", "s2", "s3"]
matrix = pd.DataFrame([[1, -0.5, 0.2], [-0.5, 1, 0.3], [0.2, 0.3, 1]], ids, ids)
clusters = pd.Series([10, 1, 2, 2], index=["s3", "excluded", "s2", "s1"], name="Cluster")
colors = pd.DataFrame({"column": ["Cluster"] * 2, "type": [2, 10], "color": ["#2468AC", "#964321"]})
if st.toggle("Change color"):
    colors.loc[0, "color"] = "#20D9AD"
st.session_state["pdf_download"] = show_correlation_heatmap(
    "native", matrix, clusters, "Samples", colors, st.columns(2), True, matrix_revision=1
)
""").run()

    assert not app.exception
    result = tmp_path / "result_data" / "result_data_native"
    png = result / "corr_hm_samplesnative.png"
    assert sorted(result.iterdir()) == [png]
    original = png.read_bytes()
    assert original == expected_png.read_bytes()
    modified_at = png.stat().st_mtime_ns
    app.run()
    assert png.stat().st_mtime_ns == modified_at
    assert len(orders) == len(layouts) == 1
    download = app.session_state["pdf_download"]
    pdf = download()
    assert b"/MediaBox [ 0 0 800 800 ]" in pdf and b"/Font" in pdf
    assert len(orders) == 1 and layouts[0] == layouts[1]
    assert sorted(result.iterdir()) == [png]

    app.toggle[0].set_value(True).run()
    assert png.read_bytes() != original
    assert len(orders) == 2
    assert app.session_state["pdf_download"]() != pdf
    download()
    initial = {"2": "#2468AC", "10": "#964321"}
    changed = {"2": "#20D9AD", "10": "#964321"}
    assert palettes == [
        ("png", initial), ("pdf", initial), ("png", changed), ("pdf", changed), ("pdf", initial),
    ]


@pytest.mark.parametrize(
    ("title", "cluster_toggle", "panel_index", "subject"),
    [
        ("Samples", False, 1, "samples"),
        ("Samples", True, 0, "samples"),
        ("Genes", True, 1, "genes"),
    ],
)
def test_legacy_callback_paths_and_panels(
    monkeypatch, tmp_path, correlation_inputs, title, cluster_toggle, panel_index, subject
):
    from pathlib import Path
    from unittest.mock import Mock

    import streamlit as st

    from survsig_remastered import correlation_heatmap

    monkeypatch.chdir(tmp_path)
    for name in ("embedding.csv", "cluster.csv", "color.csv"):
        Path(name).write_text("unchanged inputs")
    monkeypatch.setattr(st, "session_state", {})
    panels = [Mock(), Mock(), Mock()]
    columns = Mock(return_value=panels)
    read = Mock(return_value=correlation_inputs)

    def fake_render(_, title, stem):
        stem.parent.mkdir(parents=True, exist_ok=True)
        outputs = stem.with_suffix(".png"), stem.with_suffix(".pdf")
        for path in outputs:
            path.write_bytes(b"synthetic correlation")
        return outputs

    render = Mock(side_effect=fake_render)
    monkeypatch.setattr(st, "columns", columns)
    monkeypatch.setattr(correlation_heatmap, "read_correlation_inputs", read)
    monkeypatch.setattr(correlation_heatmap, "render_correlation_heatmap", render)

    correlation_heatmap.corr_heatmap(
        "abc",
        "embedding.csv",
        "cluster.csv",
        title,
        "color.csv",
        panels,
        cluster_toggle,
    )

    stem = Path("result_data/result_data_abc") / f"corr_hm_{subject}abc"
    read.assert_called_once_with(
        Path("embedding.csv"), Path("cluster.csv"), Path("color.csv"),
        preserve_cluster_labels=title == "Genes",
    )
    render.assert_called_once_with(correlation_inputs, title, stem)
    panels[panel_index].image.assert_called_once_with(str(stem.with_suffix(".png")))
    assert columns.call_count == int(not cluster_toggle)

    correlation_heatmap.corr_heatmap(
        "abc", "embedding.csv", "cluster.csv", title, "color.csv", panels, cluster_toggle
    )
    assert render.call_count == 1

    stem.with_suffix(".png").unlink()
    correlation_heatmap.corr_heatmap(
        "abc", "embedding.csv", "cluster.csv", title, "color.csv", panels, cluster_toggle
    )
    assert render.call_count == 2
    assert stem.with_suffix(".png").is_file()

    Path("embedding.csv").write_text("changed inputs")
    render.side_effect = ValueError("invalid input")
    correlation_heatmap.corr_heatmap(
        "abc", "embedding.csv", "cluster.csv", title, "color.csv", panels, cluster_toggle
    )
    assert render.call_count == 3
    assert not stem.with_suffix(".png").exists()
    assert not stem.with_suffix(".pdf").exists()
