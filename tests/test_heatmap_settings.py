from textwrap import dedent

from streamlit.testing.v1 import AppTest


def _heatmap_app(tmp_path, *, shared_colors=False):
    script = dedent(
        f"""
        import pandas as pd
        import streamlit as st
        from pathlib import Path
        from types import SimpleNamespace
        from unittest.mock import patch
        from survsig_remastered import heatmap_settings
        from survsig_remastered.cluster_colors import cluster_palette, commit_cluster_colors, render_cluster_color_editor
        from survsig_remastered.cluster_survival import ClusterSurvivalPlot

        root = Path({str(tmp_path)!r})
        shared_colors = {shared_colors!r}
        st.toggle("Unrelated", key="unrelated")
        st.toggle("Fail render", key="fail_render")
        st.toggle("Stage available", key="stage_present")
        st.toggle("PanCancer mode", key="pancancer")
        st.toggle("Change expression", key="changed_expression")
        st.toggle("Invalid groups", key="invalid_groups")
        st.session_state["tcga_tumor_type"] = (
            "PanCancer" if st.session_state.pancancer else "CHOL"
        )
        labels = ["0", "0", "0"] if st.session_state.invalid_groups else ["0", "1", "2"]
        samples = pd.Series(labels, index=["1", "2", "3"])
        genes = pd.Series(["G1", "G2"] if shared_colors else ["Genes", "Genes"], index=["A", "B"])
        values = [-2, 0, 2] if st.session_state.changed_expression else [0, 1, 2]
        matrix = pd.DataFrame([values, [2, 3, 7]], index=genes.index, columns=samples.index)
        annotations = pd.DataFrame({{"Gender": [0, 1, 2], "ST-DNAmeth": [None] * 3}}, index=samples.index)
        if st.session_state.stage_present:
            annotations["AJCC Stage"] = ["I", "II", "III"]
        survival = pd.DataFrame(
            {{"Time": [12, 30], "Status": [1, 0], "Cluster": ["0", "1"]}}, index=["1", "2"],
        )
        sample_palette = cluster_palette(samples, axis="sample") if shared_colors else None
        gene_palette = cluster_palette(genes, axis="gene") if shared_colors else None
        if shared_colors:
            scatter = st.form("scatter")
            editors = (
                render_cluster_color_editor(scatter, sample_palette, axis="sample", editor="scatter"),
                render_cluster_color_editor(scatter, gene_palette, axis="gene", editor="scatter"),
            )
            scatter.form_submit_button("Apply Scatter Settings", on_click=commit_cluster_colors, args=editors)

        def fake_heatmap(inputs, *, png_path, appearance, order_revision, name, **options):
            st.session_state["render_calls"] = st.session_state.get("render_calls", 0) + 1
            st.session_state["render_appearance"] = appearance
            st.session_state["render_percentiles"] = options["percentiles"]
            st.session_state["render_expression_colors"] = options["colors"]
            st.session_state["order_revision"] = order_revision
            if st.session_state.fail_render:
                raise ValueError("Synthetic failure")
            png_path.write_bytes(b"synthetic heatmap")

            def replay(pdf_inputs, *, png_path=None, pdf_path=None):
                if png_path is not None:
                    st.session_state["recolor_calls"] = st.session_state.get("recolor_calls", 0) + 1
                    png_path.write_bytes(str((pdf_inputs.annotation_colors, pdf_inputs.gene_colors)).encode())
                    return
                content = f"{{name}}:{{pdf_inputs.matrix.iloc[0, 0]}}"
                if shared_colors:
                    content += str((pdf_inputs.annotation_colors, pdf_inputs.gene_colors))
                pdf_path.write_bytes(content.encode())

            return SimpleNamespace(render=replay, order="saved order", appearance=appearance)

        def fake_survival_plan(rows, colors):
            st.session_state["survival_calls"] = st.session_state.get("survival_calls", 0) + 1
            if shared_colors:
                return ClusterSurvivalPlot(tuple(colors), tuple(colors.values()), (), (), "", "Months")
            return dict(colors)

        def fake_survival_preview(plan, png_path):
            png_path.write_bytes(b"synthetic survival")

        def fake_survival_pdf(plan):
            if shared_colors:
                return dict(zip(plan.groups, plan.colors))["0"].encode()
            return plan["0"].encode()

        with (
            patch.object(heatmap_settings, "render_expression_heatmap", fake_heatmap),
            patch.object(heatmap_settings, "prepare_cluster_survival_plot", fake_survival_plan),
            patch.object(heatmap_settings, "render_cluster_survival_preview", fake_survival_preview),
            patch.object(heatmap_settings, "cluster_survival_pdf", fake_survival_pdf),
            patch.object(pd, "read_csv", side_effect=AssertionError("Unexpected CSV read")),
            patch.object(pd.DataFrame, "to_csv", side_effect=AssertionError("Unexpected CSV write")),
        ):
            tables, download_pdf, download_survival_pdf = heatmap_settings.show_expression_heatmap(
                matrix=matrix, samples=samples, genes=genes, annotations=annotations,
                survival=survival, user_id="test-user", cohort="TCGA",
                cancer_type=st.session_state.tcga_tumor_type,
                output_files=tuple(str(root / name) for name in (
                    "heatmap.png", "heatmap.pdf", "survival.png", "survival.pdf"
                )),
                matrix_revision=(st.session_state.changed_expression,),
                sample_palette=sample_palette,
                gene_palette=gene_palette,
            )
            st.session_state["tables"] = tables
            st.session_state["download_pdf"] = download_pdf
            st.session_state["download_survival_pdf"] = download_survival_pdf
        """
    )
    return AppTest.from_string(script)


def test_expression_presets_fill_editable_colors_and_update_preview(tmp_path):
    from tilesig import heatmap_palettes

    app = _heatmap_app(tmp_path).run()
    preset = "heatmap_expression_palette"
    original = "blue-white-red"
    keys = ("bot_color_hm", "middle_min_color_hm", "middle_color_hm", "middle_max_color_hm", "top_color_hm")
    named_palettes = heatmap_palettes()
    assert app.selectbox(key=preset).value == "garnet"
    assert set(app.selectbox(key=preset).options) == {*named_palettes, original, "Custom"}

    initial_pdf = app.session_state.download_pdf
    app.selectbox(key=preset).select("verdigris").run()
    assert not app.exception and not app.warning
    assert tuple(app.color_picker(key=key).value for key in keys) == named_palettes["verdigris"]
    assert app.session_state.render_calls == 2
    assert app.session_state.render_expression_colors == named_palettes["verdigris"]
    assert app.session_state.download_pdf.args[1] is not initial_pdf.args[1]

    app.color_picker(key="middle_color_hm").set_value("#10ab20").run()
    assert app.session_state.render_calls == 3
    assert app.session_state.render_expression_colors == (
        *named_palettes["verdigris"][:2], "#10AB20", *named_palettes["verdigris"][3:],
    )
    assert app.selectbox(key=preset).value == "custom"

    app.selectbox(key=preset).select(original).run()
    app.toggle(key="unrelated").set_value(True).run()
    legacy = ("#0000FF", "#B3B3FF", "#FFFFFF", "#FFB3B3", "#FF0000")
    assert tuple(app.color_picker(key=key).value for key in keys) == legacy
    assert app.session_state.render_calls == 4
    assert app.session_state.render_expression_colors == legacy
    assert app.selectbox(key=preset).value == original


def test_legacy_expression_palette_label_survives_a_rerun(tmp_path):
    app = _heatmap_app(tmp_path)
    app.session_state["heatmap_expression_palette"] = "Original SurvSig (blue-white-red)"
    app.run()
    assert not app.exception
    assert app.selectbox(key="heatmap_expression_palette").value == "blue-white-red"
    assert app.session_state.render_expression_colors == (
        "#0000FF", "#B3B3FF", "#FFFFFF", "#FFB3B3", "#FF0000",
    )


def test_pancancer_expression_preset_and_percentiles_redraw_automatically(tmp_path):
    app = _heatmap_app(tmp_path)
    app.session_state["pancancer"] = True
    app.run()
    png = tmp_path / "heatmap.png"
    assert app.session_state.render_calls == 1
    assert app.session_state.render_percentiles == (1, 50, 99)
    app.selectbox(key="heatmap_expression_palette").select("fjord").run()
    assert png.is_file()
    assert callable(app.session_state.download_pdf)
    assert app.session_state.render_calls == 2
    assert app.session_state.render_expression_colors == ("#394150", "#959DAA", "#F2F2EE", "#77C0B7", "#00776E")
    app.slider(key="perc_setting").set_value((5, 95)).run()
    assert app.session_state.render_percentiles == (5, 50, 95)
    assert app.session_state.render_calls == 3
    assert app.session_state.survival_calls == 1


def test_auto_heatmap_uses_effective_inputs_and_protects_cluster_colors(tmp_path):
    app = _heatmap_app(tmp_path).run()
    assert not app.exception
    assert not app.error
    assert app.get("popover")[0].proto.popover.label == "Advanced heatmap settings"
    assert app.session_state.render_calls == 1
    assert app.multiselect(key="heatmap_tracks:TCGA:CHOL").options == ["Gender"]
    assert [button.key for button in app.button] == ["cluster_heatmap_reset"]
    assert not app.info
    assert (tmp_path / "heatmap.png").read_bytes() == b"synthetic heatmap"
    assert not (tmp_path / "heatmap.pdf").exists()
    assert (tmp_path / "survival.png").is_file()
    assert not (tmp_path / "survival.pdf").exists()

    app.toggle(key="unrelated").set_value(True).run()
    assert app.session_state.render_calls == 1

    app.multiselect(key="heatmap_tracks:TCGA:CHOL").select("Gender").run()
    assert app.session_state.render_calls == 2
    colors = app.session_state.tables["annotation_colors"].set_index(["column", "type"])
    assert colors.loc[("Cluster", "2"), "color"] == "#4DAF4A"
    assert colors.loc[("Gender", "2"), "color"] == "#A9A9AB"
    survival_colors = app.session_state.tables["cluster_colors"].set_index("cluster")
    assert survival_colors["color"].to_dict() == {"0": "#E41A1C", "1": "#377EB8"}

    key = "heatmap_annotation_color:'Gender':'0'"
    app.color_picker(key=key).set_value("#10ab20").run()
    assert app.session_state.render_calls == 2 and app.session_state.recolor_calls == 1
    chosen = app.session_state.tables["annotation_colors"].set_index(["column", "type"])
    assert chosen.loc[("Gender", "0"), "color"] == "#10AB20"
    assert app.session_state.tables["cluster_colors"].iloc[0, 1] == "#E41A1C"

    app.toggle(key="stage_present").set_value(True).run()
    assert app.session_state.render_calls == 2
    assert app.multiselect(key="heatmap_tracks:TCGA:CHOL").value == ["Gender"]
    app.toggle(key="changed_expression").set_value(True).run()
    assert app.session_state.render_calls == 3
    assert app.text_input(key="hm_name").value == "Z-Score"

    app.toggle(key="fail_render").set_value(True)
    app.toggle(key="dendrogram_sample").set_value(False).run()
    assert app.session_state.render_calls == 4
    assert app.error
    assert not (tmp_path / "heatmap.png").exists()
    assert not (tmp_path / "heatmap.pdf").exists()
    app.run()
    assert app.session_state.render_calls == 4


def test_cluster_survival_menu_reuses_fitted_curves_and_resets_to_original_preview(tmp_path, monkeypatch):
    from survsig_remastered import heatmap_settings

    exports = {}

    def downloads(files, *, key, render_on_download):
        assert key == "cluster-survival"
        exports.clear()
        exports.update(render_on_download)

    monkeypatch.setattr(heatmap_settings, "render_plot_downloads", downloads)
    app = AppTest.from_string(f"""
from functools import partial
from pathlib import Path
import pandas as pd
import streamlit as st
from survsig_remastered import heatmap_settings as hm

png = Path({str(tmp_path / 'survival.png')!r})
count = 3 if st.toggle("Three groups") else 2
if st.session_state.get("count") != count:
    rows = pd.DataFrame(dict(Time=range(1, 13), Status=[1, 1, 0, 0] * 3,
                             Cluster=[f"S{{i % count}}" for i in range(12)]))
    plan = hm.prepare_cluster_survival_plot(rows, {{"S0": "red", "S1": "blue", "S2": "green"}})
    hm.render_cluster_survival_preview(plan, png)
    st.session_state[hm._SURVIVAL_STATE] = count, plan
    st.session_state["count"] = count
_, plan = st.session_state[hm._SURVIVAL_STATE]
hm.show_cluster_survival(str(png), str(png.with_suffix(".pdf")), partial(hm.cluster_survival_pdf, plan))
""").run(timeout=20)
    assert not app.exception
    initial = app.get("image")[0].proto.imgs[0].url
    original = exports["Download PDF"].args[0]
    assert app.toggle(key="cluster_km_ticks").value and app.toggle(key="cluster_km_censors").value
    assert app.selectbox(key="cluster_km_p_position").value == app.selectbox(key="cluster_km_hr_position").value == "Top right"
    size_key = "cluster_km_censor_size"
    assert app.number_input(key=size_key).value == 8.
    app.number_input(key=size_key).set_value(11.5).run()
    assert not app.exception
    resized = exports["Download PDF"].args[0]
    assert resized.curves is original.curves and resized.censor_size == 11.5
    assert exports["Download PNG"]() == heatmap_settings.cluster_survival_png(resized)
    assert exports["Download PNG"]() != (tmp_path / "survival.png").read_bytes()

    app.toggle(key="cluster_km_ticks").set_value(False)
    app.toggle(key="cluster_km_censors").set_value(False)
    app.number_input(key="cluster_km_width").set_value(3.)
    app.selectbox(key="cluster_km_p_position").select("Bottom right")
    app.selectbox(key="cluster_km_hr_position").select("Top left").run()
    assert not app.exception
    styled = exports["Download PDF"].args[0]
    assert styled.curves is original.curves and styled.annotation == original.annotation
    assert not styled.show_axis_ticks and styled.censor_size == 0 and styled.curve_width == 3.
    assert styled.p_position == "Bottom right" and styled.hr_position == "Top left"
    assert exports["Download PNG"]() != (tmp_path / "survival.png").read_bytes()
    assert app.get("image")[0].proto.imgs[0].url != initial
    app.toggle(key="cluster_km_censors").set_value(True).run()
    assert exports["Download PDF"].args[0].censor_size == 11.5
    app.number_input(key=size_key).set_value(0.).run()
    assert not app.toggle(key="cluster_km_censors").value
    assert app.number_input(key=size_key).value == 0.
    assert exports["Download PDF"].args[0].censor_size == 0.
    app.toggle(key="cluster_km_censors").set_value(True).run()
    assert exports["Download PDF"].args[0].censor_size == 8.
    app.number_input(key=size_key).set_value(14.).run()
    app.button(key="cluster_km_reset").click().run()
    assert not app.exception and app.get("image")[0].proto.imgs[0].url == initial
    assert app.number_input(key=size_key).value == 8.
    assert exports["Download PDF"].args[0] is original
    app.toggle[0].set_value(True).run()
    assert not app.exception
    assert [s.label for s in app.selectbox] == ["p-value position"]


def test_pancancer_draws_automatically_and_reuses_unchanged_plots(tmp_path):
    app = _heatmap_app(tmp_path)
    app.session_state["pancancer"] = True
    app.run()
    png = tmp_path / "heatmap.png"
    assert not app.exception
    assert not any(button.key == "hm_drawer" for button in app.button)
    assert not app.info
    assert app.session_state.render_calls == app.session_state.survival_calls == 1
    assert png.is_file()
    assert (tmp_path / "survival.png").is_file()
    assert callable(app.session_state.download_pdf)
    assert callable(app.session_state.download_survival_pdf)
    assert not (tmp_path / "heatmap.pdf").exists()
    app.toggle(key="unrelated").set_value(True).run()
    assert app.session_state.render_calls == app.session_state.survival_calls == 1
    assert png.is_file()

    app.toggle(key="dendrogram_sample").set_value(False)
    app.slider(key="heatmap_split_gap").set_value(2.0).run()
    assert app.session_state.render_calls == 2
    assert app.session_state.survival_calls == 1
    assert png.is_file()
    assert callable(app.session_state.download_pdf)
    assert app.session_state.render_appearance.split_gap_mm == 2.0


def test_pdf_callable_uses_the_rendered_snapshot_off_the_script_thread(tmp_path):
    app = _heatmap_app(tmp_path).run()
    initial_download = app.session_state.download_pdf
    png = tmp_path / "heatmap.png"
    initial_file = png.stat()
    assert initial_download() == b"Exp(log2):0"
    assert not (tmp_path / "heatmap.pdf").exists()
    assert png.stat().st_mtime_ns == initial_file.st_mtime_ns

    app.toggle(key="changed_expression").set_value(True).run()
    assert app.session_state.download_pdf() == b"Z-Score:-2"
    assert initial_download() == b"Exp(log2):0"
    assert not (tmp_path / "heatmap.pdf").exists()


def test_shared_palettes_recolor_drawn_pancancer_and_reuse_survival_fits(tmp_path):
    app = _heatmap_app(tmp_path, shared_colors=True)
    app.session_state["pancancer"] = True
    app.run()
    sample = "heatmap_annotation_color:'Cluster':'0'"
    gene = "heatmap_annotation_color:'Gene Cluster':'G1'"
    app.color_picker(key=sample).set_value("#112233").run()
    assert not app.exception
    first_pdf = app.session_state.download_pdf
    assert app.session_state.render_calls == app.session_state.survival_calls == 1
    assert app.session_state.recolor_calls == 1
    assert b"#112233" in first_pdf()
    assert app.session_state.download_survival_pdf() == b"#112233"
    assert app.color_picker(key="scatter_cluster_color:sample:'0'").value.lower() == "#112233"

    app.color_picker(key="scatter_cluster_color:sample:'0'").set_value("#334455")
    app.color_picker(key="scatter_cluster_color:gene:'G1'").set_value("#abcdef")
    app.button[0].click().run()
    assert not app.exception and not app.error
    assert app.session_state.render_calls == app.session_state.survival_calls == 1
    assert app.session_state.recolor_calls == 2
    assert b"#334455" in (tmp_path / "heatmap.png").read_bytes()
    assert b"#ABCDEF" in app.session_state.download_pdf()
    assert b"#112233" in first_pdf()
    assert app.session_state.download_survival_pdf() == b"#334455"
    assert app.color_picker(key=sample).value.lower() == "#334455"
    assert app.color_picker(key=gene).value.lower() == "#abcdef"

    app.color_picker(key=gene).set_value("#345678").run()
    app.toggle(key="heatmap_sample_cluster_track").set_value(False)
    app.slider(key="heatmap_gene_split_gap").set_value(2.5).run()
    assert not app.exception and not app.error
    assert app.session_state.render_calls == 2
    assert not app.session_state.render_appearance.sample_cluster_track
    assert app.session_state.render_appearance.gene_split_gap_mm == 2.5
    assert b"#345678" in app.session_state.download_pdf()

    app.toggle(key="changed_expression").set_value(True).run()
    assert app.session_state.render_calls == 3
    assert app.session_state.survival_calls == 1
    assert (tmp_path / "heatmap.png").is_file()
    assert app.session_state.download_pdf().startswith(b"Z-Score:-2")
    assert first_pdf().startswith(b"Z-Score:0")


def test_survival_pdf_reuses_preview_plan_and_keeps_its_colors(tmp_path):
    app = _heatmap_app(tmp_path).run()
    first_download = app.session_state.download_survival_pdf
    assert app.session_state.survival_calls == 1
    assert first_download() == b"#E41A1C"
    app.run()
    assert app.session_state.survival_calls == 1
    assert app.session_state.download_survival_pdf() == b"#E41A1C"

    app.color_picker(key="heatmap_annotation_color:'Cluster':'0'").set_value("#10ab20").run()
    assert app.session_state.survival_calls == 2
    assert app.session_state.download_survival_pdf() == b"#10AB20"
    assert first_download() == b"#E41A1C"
    assert not (tmp_path / "survival.pdf").exists()


def test_eager_survival_preview_upgrades_without_redrawing_heatmap(tmp_path):
    app = _heatmap_app(tmp_path).run()
    prior_revision, _plan = app.session_state["_clustering_survival_render"]
    app.session_state["_clustering_survival_render"] = prior_revision
    pdf = tmp_path / "survival.pdf"
    pdf.write_bytes(b"a previously eager PDF")

    app.run()

    assert app.session_state.render_calls == 1
    assert app.session_state.survival_calls == 2
    assert callable(app.session_state.download_survival_pdf)
    assert not pdf.exists()


def test_live_session_replaces_pre_style_survival_snapshot_only(tmp_path):
    app = _heatmap_app(tmp_path, shared_colors=True).run()
    revision, _ = app.session_state["_clustering_survival_render"]
    app.session_state["_clustering_survival_render"] = (revision[1:], "pre-style plot")
    app.run()
    assert not app.exception and not app.error
    assert app.session_state.render_calls == 1
    assert app.session_state.survival_calls == 2
    assert app.session_state.download_survival_pdf() == b"#E41A1C"


def test_invalid_cluster_groups_explain_the_requirement_instead_of_prompting_for_draw(tmp_path):
    app = _heatmap_app(tmp_path)
    app.session_state["pancancer"] = True
    app.session_state["invalid_groups"] = True
    app.run()

    assert not app.exception
    assert not app.button
    assert [notice.value for notice in app.info] == [
        "The heatmap requires 2–19 sample clusters and 1–19 gene groups."
    ]


def test_appearance_updates_live_and_reuses_survival(tmp_path):
    app = _heatmap_app(tmp_path).run()
    survival_path = tmp_path / "survival.png"
    first_survival_stamp = survival_path.stat().st_mtime_ns
    first_order_revision = app.session_state.order_revision

    app.selectbox(key="heatmap_gene_labels").select("Hide")
    app.toggle(key="heatmap_outline").set_value(False)
    app.toggle(key="heatmap_annotation_legends").set_value(False)
    app.toggle(key="heatmap_color_cluster_labels").set_value(False)
    app.slider(key="heatmap_split_gap").set_value(2.5).run()
    assert not app.exception
    assert app.session_state.render_calls == 2
    appearance = app.session_state.render_appearance
    assert appearance.gene_labels == "Hide"
    assert not appearance.outline
    assert appearance.annotation_outline
    assert not appearance.annotation_legends
    assert not appearance.color_cluster_labels
    assert appearance.split_gap_mm == 2.5
    assert app.session_state.survival_calls == 1
    assert survival_path.stat().st_mtime_ns == first_survival_stamp
    assert app.session_state.order_revision == first_order_revision

    app.color_picker(key="heatmap_annotation_color:'Cluster':'0'").set_value("#10ab20").run()
    assert app.session_state.render_calls == 2 and app.session_state.recolor_calls == 1
    assert app.session_state.survival_calls == 2
    assert survival_path.stat().st_mtime_ns != first_survival_stamp


def test_heatmap_and_annotation_outlines_and_cells_have_independent_live_styles(tmp_path):
    app = _heatmap_app(tmp_path).run()
    appearance = app.session_state.render_appearance
    assert appearance.outline and appearance.annotation_outline
    assert not appearance.cell_outline and not appearance.annotation_cell_outline

    app.color_picker(key="heatmap_outline_color").set_value("#aabbcc")
    app.number_input(key="heatmap_outline_width").set_value(1.75).run()
    app.color_picker(key="heatmap_annotation_outline_color").set_value("#1a2b3c")
    app.number_input(key="heatmap_annotation_outline_width").set_value(0.5).run()
    assert not app.exception
    appearance = app.session_state.render_appearance
    assert (appearance.outline_color, appearance.outline_width) == ("#AABBCC", 1.75)
    assert (appearance.annotation_outline_color, appearance.annotation_outline_width) == ("#1A2B3C", 0.5)

    app.toggle(key="heatmap_annotation_outline").set_value(False).run()
    app.toggle(key="heatmap_annotation_cell_outline").set_value(True).run()
    app.color_picker(key="heatmap_annotation_cell_outline_color").set_value("#d03018")
    app.number_input(key="heatmap_annotation_cell_outline_width").set_value(0.75).run()
    appearance = app.session_state.render_appearance
    assert appearance.outline and not appearance.annotation_outline
    assert not appearance.cell_outline and appearance.annotation_cell_outline
    assert (appearance.annotation_cell_outline_color, appearance.annotation_cell_outline_width) == ("#D03018", 0.75)
    assert app.color_picker(key="heatmap_annotation_outline_color").proto.disabled
    assert not app.color_picker(key="heatmap_outline_color").proto.disabled

    app.toggle(key="heatmap_outline").set_value(False)
    app.toggle(key="heatmap_cell_outline").set_value(True).run()
    app.color_picker(key="heatmap_cell_outline_color").set_value("#329b98")
    app.number_input(key="heatmap_cell_outline_width").set_value(0.5).run()
    appearance = app.session_state.render_appearance
    assert not appearance.outline and not appearance.annotation_outline
    assert appearance.cell_outline and appearance.annotation_cell_outline
    assert (appearance.cell_outline_color, appearance.cell_outline_width) == ("#329B98", 0.5)
    assert app.session_state.survival_calls == 1


def test_both_grids_are_off_at_any_size_until_enabled_manually():
    app = AppTest.from_string(dedent("""
        import streamlit as st
        from survsig_remastered.heatmap_settings import _show_appearance_controls

        samples = st.number_input("Samples", min_value=1, value=99, key="samples")
        genes = st.number_input("Genes", min_value=1, value=99, key="genes")
        _show_appearance_controls(st.container(), samples, genes, has_gene_colors=False)
    """)).run()
    matrix_grid = "heatmap_cell_outline"
    annotation_grid = "heatmap_annotation_cell_outline"
    assert not app.toggle(key=matrix_grid).value and not app.toggle(key=annotation_grid).value
    assert not app.number_input(key="heatmap_gene_font_size").disabled

    app.number_input(key="genes").set_value(100).run()
    assert not app.toggle(key=matrix_grid).value and not app.toggle(key=annotation_grid).value
    assert not app.number_input(key="heatmap_gene_font_size").disabled
    app.number_input(key="genes").set_value(101).run()
    assert app.number_input(key="heatmap_gene_font_size").disabled
    assert app.selectbox(key="heatmap_gene_name_rotation").disabled
    assert any("101 genes" in box.value and "Show" in box.value for box in app.caption)
    app.selectbox(key="heatmap_gene_labels").select("Show").run()
    assert not app.number_input(key="heatmap_gene_font_size").disabled
    assert not app.selectbox(key="heatmap_gene_name_rotation").disabled
    app.number_input(key="samples").set_value(100).run()
    assert not app.toggle(key=matrix_grid).value and not app.toggle(key=annotation_grid).value

    app.toggle(key=matrix_grid).set_value(True).run()
    assert app.toggle(key=matrix_grid).value and not app.toggle(key=annotation_grid).value
    app.toggle(key=annotation_grid).set_value(True).run()
    app.number_input(key="samples").set_value(160).run()
    assert app.toggle(key=matrix_grid).value and app.toggle(key=annotation_grid).value

    app.toggle(key=matrix_grid).set_value(False).run()
    app.number_input(key="samples").set_value(99)
    app.number_input(key="genes").set_value(99).run()
    assert not app.toggle(key=matrix_grid).value and app.toggle(key=annotation_grid).value
    assert not app.exception and not app.warning


def test_heatmap_name_controls_are_independent_and_reuse_order(tmp_path):
    app = _heatmap_app(tmp_path).run()
    order_revision = app.session_state.order_revision
    assert app.selectbox(key="heatmap_gene_labels").value == "Auto"
    assert app.selectbox(key="heatmap_sample_labels").value == "Hide"
    assert app.number_input(key="heatmap_sample_font_size").disabled
    assert app.selectbox(key="heatmap_sample_name_rotation").disabled
    assert app.selectbox(key="heatmap_gene_name_rotation").value == 0
    assert app.selectbox(key="heatmap_sample_name_rotation").value == 90
    app.selectbox(key="heatmap_sample_labels").select("Show").run()
    assert not app.number_input(key="heatmap_sample_font_size").disabled
    assert not app.selectbox(key="heatmap_sample_name_rotation").disabled
    app.number_input(key="heatmap_gene_font_size").set_value(6.5)
    app.number_input(key="heatmap_sample_font_size").set_value(5.)
    app.selectbox(key="heatmap_gene_name_rotation").select(45)
    app.selectbox(key="heatmap_sample_name_rotation").select(-90).run()
    style = app.session_state.render_appearance
    assert style.sample_labels == "Show" and style.gene_labels == "Auto"
    assert (style.gene_font_size, style.gene_name_rotation) == (6.5, 45)
    assert (style.sample_font_size, style.sample_name_rotation) == (5., -90)
    assert app.session_state.download_pdf.args[1].appearance == style
    app.run()
    assert app.session_state.render_calls == 3
    app.selectbox(key="heatmap_sample_labels").select("Hide").run()
    hidden = app.session_state.render_appearance
    assert hidden.sample_font_size is None and hidden.sample_name_rotation == 90
    assert hidden.gene_font_size == 6.5
    app.selectbox(key="heatmap_sample_labels").select("Show").run()
    assert app.session_state.render_appearance == style
    assert app.session_state.order_revision == order_revision
    assert app.session_state.survival_calls == 1
    assert not app.error and not app.exception


def test_existing_session_discards_previous_automatic_grid_but_keeps_manual_choice(tmp_path):
    app = _heatmap_app(tmp_path)
    app.session_state.heatmap_cell_outline = True
    app.session_state.heatmap_annotation_cell_outline = True
    app.session_state["_heatmap_annotation_cell_outline_override"] = True
    app.run()
    assert not app.toggle(key="heatmap_cell_outline").value
    assert app.toggle(key="heatmap_annotation_cell_outline").value
    app.toggle(key="heatmap_cell_outline").set_value(True)
    app.toggle(key="heatmap_annotation_cell_outline").set_value(False).run()
    assert app.toggle(key="heatmap_cell_outline").value
    assert not app.toggle(key="heatmap_annotation_cell_outline").value
    assert not app.exception and not app.warning


def test_heatmap_layout_controls_refresh_preview_and_download_only(tmp_path):
    from dataclasses import replace

    from survsig_remastered.tilesig_expression import DEFAULT_HEATMAP_APPEARANCE

    app = _heatmap_app(tmp_path, shared_colors=True).run()
    initial = app.session_state.download_pdf
    assert initial.args[1].appearance == DEFAULT_HEATMAP_APPEARANCE
    assert app.selectbox(key="heatmap_gene_title_rotation").value == "Auto"
    order_revision = app.session_state.order_revision
    changes = {
        "gene_font_size": 5.5, "sample_title_size": 9., "gene_title_size": 11.5,
        "annotation_font_size": 8., "legend_title_size": 10.5, "legend_label_size": 8.5,
    }
    for field, value in changes.items():
        app.number_input(key=f"heatmap_{field}").set_value(value)
    selections = {
        "sample_title_rotation": 45, "gene_title_rotation": 90, "annotation_rotation": -45,
        "legend_position": "Bottom", "scale_position": "Right",
    }
    for field, value in selections.items():
        app.selectbox(key=f"heatmap_{field}").select(value)
    app.selectbox(key="heatmap_aspect_ratio").select("16:9").run()
    assert not app.exception and not app.error
    assert app.session_state.render_calls == 2
    assert app.session_state.order_revision == order_revision
    assert app.session_state.survival_calls == 1
    expected = replace(DEFAULT_HEATMAP_APPEARANCE, aspect_ratio=16/9, **changes, **selections)
    assert app.session_state.render_appearance == expected
    assert app.session_state.download_pdf.args[1].appearance == expected
    assert initial.args[1].appearance == DEFAULT_HEATMAP_APPEARANCE
    app.selectbox(key="heatmap_aspect_ratio").select("Custom").run()
    app.slider(key="heatmap_custom_ratio").set_value(1.7).run()
    assert app.session_state.render_appearance.aspect_ratio == 1.7
    app.selectbox(key="heatmap_aspect_ratio").select("Default").run()
    assert app.session_state.render_appearance == replace(expected, aspect_ratio=None)
    app.selectbox(key="heatmap_gene_title_rotation").select(0).run()
    assert app.session_state.render_appearance.gene_title_rotation == 0
    app.selectbox(key="heatmap_gene_title_rotation").select("Auto").run()
    assert app.session_state.render_appearance.gene_title_rotation is None
    app.toggle(key="heatmap_annotation_legends").set_value(False).run()
    assert app.selectbox(key="heatmap_scale_position").disabled
    app.toggle(key="heatmap_expression_legend").set_value(False).run()
    assert app.selectbox(key="heatmap_legend_position").disabled
    assert not app.exception and not app.warning


def test_reset_heatmap_only_restores_plot_controls(tmp_path):
    app = _heatmap_app(tmp_path).run()
    name = app.text_input(key="hm_name").value
    app.text_input(key="hm_name").set_value("Other")
    app.toggle(key="heatmap_cell_outline").set_value(True)
    app.selectbox(key="heatmap_aspect_ratio").select("16:9").run()
    assert app.text_input(key="hm_name").value == "Other"
    app.button(key="cluster_heatmap_reset").click().run()
    assert not app.exception
    assert app.text_input(key="hm_name").value == name
    assert not app.toggle(key="heatmap_cell_outline").value
    assert app.selectbox(key="heatmap_aspect_ratio").value == "Default"
