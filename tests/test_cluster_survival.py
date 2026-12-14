import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from PIL import Image


@pytest.fixture
def tied_survival():
    return pd.DataFrame(
        {
            "time": [1, 2, 2, 3, 5, 6, 6, 1, 1, 2, 4, 4, 6, 7],
            "status": [1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 0, 1, 1, 0],
            "cluster": ["S1"] * 7 + ["S2"] * 7,
        }
    )


def test_cluster_survival_preserves_legacy_small_group_exact_cox(tied_survival):
    from survsig_remastered.cluster_survival import _cox_wald

    # survival::coxph with exact partial likelihood on the tied fixture.
    log_hr, se = _cox_wald(tied_survival)
    assert log_hr == pytest.approx(0.05557197233665268, abs=1e-8)
    assert se == pytest.approx(0.6819074357736361, abs=1e-8)

    larger = pd.concat(
        [
            tied_survival,
            tied_survival,
            tied_survival.assign(time=lambda x: x.time * 1.5),
        ]
    )
    # The legacy switch uses Efron once there are 25 observations.
    log_hr, se = _cox_wald(larger)
    assert log_hr == pytest.approx(0.05074028940091554, abs=2e-6)
    assert se == pytest.approx(0.3658522993549354, abs=2e-6)


@pytest.mark.parametrize(("n", "direction", "expected"), [
    (24, "S2 vs S1", "1.6 (0.56-4.69)\nCox Wald p = 0.38"),
    (25, "S1 vs S2", "1.4 (0.53-3.45)\nCox Wald p = 0.52"),
])
def test_cluster_survival_names_wald_test_and_displayed_hr_direction(tied_survival, n, direction, expected):
    from survsig_remastered.cluster_survival import prepare_cluster_survival_plot

    rows = pd.concat([tied_survival] * 2, ignore_index=True).iloc[:n].copy()
    if n == 25:
        rows["cluster"] = rows["cluster"].map({"S1": "S2", "S2": "S1"})
    # Clustering uses label order even when the palette is reversed.
    plot = prepare_cluster_survival_plot(rows, {"S2": "red", "S1": "blue"})
    assert plot.groups == ("S1", "S2")
    assert plot.colors == ("blue", "red")
    assert plot.annotation == f"HR ({direction}) = {expected}"


def test_cluster_survival_unestimable_hr_does_not_invent_direction(tied_survival):
    from survsig_remastered.cluster_survival import prepare_cluster_survival_plot

    plot = prepare_cluster_survival_plot(tied_survival.assign(status=0), {"S1": "blue", "S2": "red"})
    assert plot.annotation == "HR = NA (NA-NA)\nCox Wald p = NA"


def test_cluster_survival_counts_censors_at_their_recorded_time():
    from survsig_remastered.cluster_survival import _curve, _time_ticks

    cohort = pd.DataFrame({"time": [0, 1, 1, 2, 2], "status": [0, 1, 0, 1, 0]})
    time, survival, censor_times, censor_survival, risk = _curve(cohort, np.arange(4))
    np.testing.assert_array_equal(time, [0, 1, 2])
    np.testing.assert_allclose(survival, [1, 0.75, 0.375])
    np.testing.assert_array_equal(censor_times, [0, 1, 2])
    np.testing.assert_allclose(censor_survival, [1, 0.75, 0.375])
    np.testing.assert_array_equal(risk, [5, 4, 2, 0])
    np.testing.assert_array_equal(_time_ticks(164), [0, 40, 80, 120, 160])
    np.testing.assert_array_equal(_time_ticks(24), [0, 5, 10, 15, 20, 25])


def test_cluster_survival_exports_historical_devices(tied_survival, tmp_path: Path):
    from survsig_remastered.cluster_survival import (
        normalize_survival_rows,
        render_cluster_survival,
        render_cluster_survival_rows,
    )

    survival_path = tmp_path / "survival.csv"
    color_path = tmp_path / "colors.csv"
    tied_survival.rename_axis("sample").to_csv(survival_path)
    color_path.write_text("cluster,color\nS2,#377EB8\nS1,#E41A1C\nS3,#4DAF4A\n")
    png = tmp_path / "survival.png"
    pdf = tmp_path / "survival.pdf"

    render_cluster_survival(survival_path, color_path, png, pdf)

    with Image.open(png) as image:
        assert image.size == (1800, 1800)
        assert image.info["dpi"] == pytest.approx((150, 150), abs=0.1)
    data = pdf.read_bytes()
    assert re.search(rb"/MediaBox\s*\[\s*0\s+0\s+1008\s+1008\s*\]", data)
    assert re.search(rb"/Type\s*/Pages\b[^>]+/Count\s+1\b", data)

    direct_png = tmp_path / "direct.png"
    direct_pdf = tmp_path / "direct.pdf"
    render_cluster_survival_rows(
        normalize_survival_rows(tied_survival.rename(columns=str.capitalize)),
        {"S2": "#377EB8", "S1": "#E41A1C", "S3": "#4DAF4A"}, direct_png, direct_pdf,
    )
    assert direct_png.read_bytes() == png.read_bytes()
    assert re.search(rb"/MediaBox\s*\[\s*0\s+0\s+1008\s+1008\s*\]", direct_pdf.read_bytes())


def test_survival_pdf_reuses_preview_geometry_and_does_not_refit(tied_survival, tmp_path, monkeypatch):
    from matplotlib.lines import Line2D

    from survsig_remastered import cluster_survival

    rows = tied_survival.rename(columns=str.capitalize).iloc[::-1]
    colors = {"S2": "#BD23DB", "S1": "#20D9AD"}
    legacy_png = tmp_path / "legacy.png"
    cluster_survival.render_cluster_survival_rows(rows, colors, legacy_png, tmp_path / "legacy.pdf")
    plot = cluster_survival.prepare_cluster_survival_plot(rows, colors)
    rows.loc[:, "Time"] = 0
    colors["S1"] = "black"

    def unexpected_fit(*args):
        pytest.fail("Rendering a prepared plot must reuse its survival fits.")

    monkeypatch.setattr(cluster_survival, "_curve", unexpected_fit)
    monkeypatch.setattr(cluster_survival, "_plot_annotation", unexpected_fit)

    figures = []
    build_figure = cluster_survival._figure

    def record_figure(*args):
        figure = build_figure(*args)
        figures.append((tuple(figure.get_size_inches()), tuple(ax.get_position().bounds for ax in figure.axes)))
        main, risk = figure.axes
        line_colors = ["#20D9AD", "#20D9AD", "#BD23DB", "#BD23DB"]
        assert [line.get_color() for line in main.lines] == line_colors
        assert [line.get_markersize() for line in main.lines if line.get_marker() == "+"] == [8., 8.]
        assert [line.get_color() for line in figure.artists[0].findobj(Line2D)] == line_colors
        assert [(label.get_text(), label.get_color()) for label in risk.get_yticklabels()] == [
            ("S1", "#20D9AD"), ("S2", "#BD23DB"),
        ]
        assert {text.get_color() for text in risk.texts} == {"black"}
        return figure

    monkeypatch.setattr(cluster_survival, "_figure", record_figure)
    preview = tmp_path / "preview.png"
    cluster_survival.render_cluster_survival_preview(plot, preview)
    assert preview.read_bytes() == legacy_png.read_bytes()
    assert not (tmp_path / "preview.pdf").exists()

    pdf = cluster_survival.cluster_survival_pdf(plot)
    assert figures[0] == figures[1]
    assert figures[0][0] == (12.0, 12.0)
    assert re.search(rb"/MediaBox\s*\[\s*0\s+0\s+864\s+864\s*\]", pdf)
    assert b"/FontFile2" in pdf and b"/Subtype /Image" not in pdf
    assert sorted(path.name for path in tmp_path.iterdir()) == ["legacy.pdf", "legacy.png", "preview.png"]


def test_survival_normalization_keeps_sample_order_codes_and_near_ties(tmp_path):
    from survsig_remastered.cluster_survival import (
        normalize_survival_rows,
        read_survival_data,
    )

    raw = pd.DataFrame(
        {
            "Time": [2 + 1e-10, 2, "", 12],
            "Status": ["2", "1", "2", "2"],
            "Cluster": ["S2", "S1", "S2", "NA"],
        },
        index=["003", "001", "002", "004"],
    )
    path = tmp_path / "survival.csv"
    raw.to_csv(path)
    direct = normalize_survival_rows(raw)
    pd.testing.assert_frame_equal(direct, read_survival_data(path))
    assert direct.index.tolist() == ["003", "001"]
    assert direct["Time"].tolist() == [2.0, 2.0]
    assert direct["Status"].tolist() == [1, 0]


def test_survival_positions_and_tick_visibility_reach_both_exports(tied_survival, monkeypatch):
    from dataclasses import replace

    from survsig_remastered import cluster_survival

    plot = cluster_survival.prepare_cluster_survival_plot(tied_survival, {"S1": "blue", "S2": "green"})
    assert plot.show_axis_ticks and plot.p_position == plot.hr_position == "Top right"
    styled = replace(plot, show_axis_ticks=False, hr_position="Bottom left", p_position="Top left",
                     curve_width=3., censor_size=0.)
    figures = []
    build = cluster_survival._figure

    def record(*args):
        figure = build(*args)
        figures.append(figure)
        return figure

    monkeypatch.setattr(cluster_survival, "_figure", record)
    assert cluster_survival.cluster_survival_png(styled).startswith(b"\x89PNG")
    assert cluster_survival.cluster_survival_pdf(styled).startswith(b"%PDF")
    assert len(figures) == 2
    hr, p = plot.annotation.split("\n")
    assert hr == "HR (S2 vs S1) = 1.1 (0.28-4.02)"
    assert p == "Cox Wald p = 0.94"
    for figure in figures:
        main, risk = figure.axes
        assert {t.get_text(): (t.get_position(), t.get_ha(), t.get_va()) for t in main.texts} == {
            hr: ((0, 0), "left", "bottom"),
            p: ((0, 1), "left", "top"),
        }
        assert [line.get_linewidth() for line in main.lines] == [3., 3.]
        for ax in (main, risk):
            for axis in (ax.xaxis, ax.yaxis):
                assert not any(line.get_visible() for line in axis.get_ticklines())
                assert any(label.get_text() for label in axis.get_ticklabels())
        assert [t.get_text() for t in risk.texts] == [str(count) for curve in plot.curves for count in curve[-1]]


@pytest.mark.parametrize(("groups", "corner", "xy"), [
    (1, "Top right", (1, 1)), (2, "Top right", (1, 1)), (2, "Bottom left", (0, 0)), (3, "Bottom right", (1, 0)),
])
def test_survival_statistics_share_an_anchor_unless_separated(tied_survival, groups, corner, xy):
    from survsig_remastered import cluster_survival

    rows = tied_survival.assign(cluster=[f"S{i % groups}" for i in range(len(tied_survival))])
    plot = cluster_survival.prepare_cluster_survival_plot(rows, {"S0": "red", "S1": "blue", "S2": "green"})
    figure = cluster_survival._figure(
        12, plot.groups, dict(zip(plot.groups, plot.colors, strict=True)), plot.ticks, plot.curves, plot.annotation,
        plot.time_unit, p_position=corner, hr_position=corner if groups == 2 else "Top left",
    )
    figure.canvas.draw()
    main, risk = figure.axes
    texts = [(t.get_position(), t.get_text()) for t in main.texts]
    assert texts == ([(xy, plot.annotation)] if groups > 1 else [])
    if groups == 2 and corner == "Top right":
        assert main.texts[0].get_window_extent().y0 > main.transData.transform((0, 1))[1]
    if groups == 3:
        assert plot.annotation.startswith("logrank p = ")
    for ax in (main, risk):
        assert any(line.get_visible() for line in ax.xaxis.get_ticklines())
        assert any(line.get_visible() for line in ax.yaxis.get_ticklines())
