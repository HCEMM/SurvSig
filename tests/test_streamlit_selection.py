from streamlit.testing.v1 import AppTest


def test_subtype_counts_keep_raw_values_and_source_order_across_sidebar_filters():
    app = AppTest.from_string("""
import pandas as pd
import streamlit as st
from survsig_remastered.cohort import CohortData
from survsig_remastered.selection import render_global_subtypes

fields = pd.DataFrame({
    "Group": pd.Categorical(["B", "A", "A", "B", "A", "A"], categories=["A", "B", "C"]),
    "Stage": pd.array([2, None, 1, 2, None, 1], dtype="Int64"),
})
data = CohortData("George-SCLC", pd.DataFrame([[2., 4., 3., 1., 0., 2.]]), fields,
                  pd.DataFrame(columns=["Time", "Status"]), "OS", ("Group", "Stage"), "r1")
filters = {}
selected = render_global_subtypes(data, (data.cohort, (), False), filters=filters)
st.session_state.filters = filters
st.session_state.samples = list(selected.expression.columns)
""").run()

    assert not app.exception
    group, stage = app.sidebar.multiselect
    assert group.options == ["B (2)", "A (4)"]
    assert stage.options == ["2 (2)", "1 (2)", "(Missing) (2)"]
    app.sidebar.radio[0].set_value("AND")
    group.select("A")
    stage.set_value([None, 1]).run()
    assert not app.exception
    assert app.session_state.filters == {"combine_fields": "AND", "filter: Group": ["A"], "filter: Stage": [None, 1]}
    assert app.session_state.samples == [1, 2, 4, 5]
    assert app.sidebar.multiselect[0].options == ["B (2)", "A (4)"]
    assert app.sidebar.multiselect[1].values == ["(Missing) (2)", "1 (2)"]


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
