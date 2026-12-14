from streamlit.testing.v1 import AppTest


def test_pancancer_multiselect_reflects_the_selected_types():
    app = AppTest.from_string(
        """
from survsig_remastered.selection import render_tumor_types
import streamlit as st

st.text(",".join(render_tumor_types(("LUAD", "LUSC", "ACC"))))
"""
    ).run()

    assert list(app.selectbox[0].options) == ["PanCancer", "LUAD", "LUSC", "ACC"]
    assert app.selectbox[0].value == "PanCancer"
    assert app.multiselect[0].value == [] and not app.multiselect[0].disabled
    app.button(key="tcga_select_all").click().run()
    assert app.multiselect[0].value == ["LUAD", "LUSC", "ACC"]
    app.multiselect[0].unselect("ACC").run()
    assert app.multiselect[0].value == ["LUAD", "LUSC"]
    assert app.text[-1].value == "LUAD,LUSC"
    app.multiselect[0].set_value([]).run()
    assert app.multiselect[0].value == []
    app.selectbox[0].select("LUAD").run()
    assert app.multiselect[0].value == ["LUAD"] and app.multiselect[0].disabled
    app.selectbox[0].select("PanCancer").run()
    assert not app.exception and app.multiselect[0].value == []


def test_gene_source_switches_stay_visible_and_are_mutually_exclusive():
    app = AppTest.from_string(
        """
import streamlit as st
from survsig_remastered.selection import render_gene_source

st.text(render_gene_source())
"""
    ).run()

    assert not app.exception and app.text[0].value == "manual"
    for name, value in [("My list", "manual"), ("Demo", "demo"), ("Finder", "finder"),
                        ("Demo", "demo"), ("My list", "manual")]:
        widget = app.sidebar.segmented_control(key="gene_source")
        assert list(widget.options) == ["My list", "Finder", "Demo"]
        widget.set_value(name).run()
        assert not app.exception
        assert app.text[0].value == value
        assert app.sidebar.segmented_control(key="gene_source").value == name
