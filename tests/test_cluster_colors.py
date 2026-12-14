import pandas as pd
from streamlit.testing.v1 import AppTest

from survsig_remastered.cluster_colors import default_cluster_palette


def test_default_palette_preserves_numeric_looking_labels_and_extends_light24():
    palette = default_cluster_palette(pd.Series(["10", "01", "2", "01", pd.NA]))
    assert tuple(palette) == ("01", "2", "10")
    assert palette == {"01": "#E41A1C", "2": "#377EB8", "10": "#4DAF4A"}
    extended = default_cluster_palette(pd.Series([f"S{number}" for number in range(30)]))
    assert len(set(extended.values())) == 30


def test_two_color_forms_share_committed_values_and_keep_axes_independent():
    app = AppTest.from_string("""
import pandas as pd
import streamlit as st
from survsig_remastered.cluster_colors import cluster_palette, commit_cluster_colors, render_cluster_color_editor

labels = pd.Series(["1", "2"])
sample = cluster_palette(labels, axis="sample")
gene = cluster_palette(labels, axis="gene")
st.session_state["palettes"] = sample, gene
for editor in ("scatter", "heatmap"):
    form = st.form(editor)
    sample_controls = render_cluster_color_editor(form, sample, axis="sample", editor=editor)
    gene_controls = render_cluster_color_editor(form, gene, axis="gene", editor=editor)
    form.form_submit_button("Apply " + editor, on_click=commit_cluster_colors, args=(sample_controls, gene_controls))
""").run()

    sample_scatter = "scatter_cluster_color:sample:'1'"
    sample_heatmap = "heatmap_annotation_color:'Cluster':'1'"
    gene_scatter = "scatter_cluster_color:gene:'1'"
    gene_heatmap = "heatmap_annotation_color:'Gene Cluster':'1'"
    app.color_picker(key=sample_heatmap).set_value("#10ab20")
    app.button[1].click().run()
    assert not app.exception
    assert app.session_state.palettes[0]["1"] == "#10AB20"
    assert app.color_picker(key=sample_scatter).value.lower() == "#10ab20"
    assert app.color_picker(key=sample_scatter).proto.set_value
    assert app.color_picker(key=gene_heatmap).value.lower() == "#e41a1c"

    app.color_picker(key=gene_scatter).set_value("#2030ab")
    app.button[0].click().run()
    assert not app.exception
    assert app.session_state.palettes[1]["1"] == "#2030AB"
    assert app.color_picker(key=gene_heatmap).value.lower() == "#2030ab"
    assert app.color_picker(key=gene_heatmap).proto.set_value
    assert app.color_picker(key=sample_heatmap).value.lower() == "#10ab20"
