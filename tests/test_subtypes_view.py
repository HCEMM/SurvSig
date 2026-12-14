import pandas as pd
from streamlit.testing.v1 import AppTest


def test_subtypes_tab_shows_counts_for_the_global_selection():
    app = AppTest.from_string(
        """
import pandas as pd

from survsig_remastered.cohort import CohortData
from survsig_remastered.selection import render_global_subtypes
from survsig_remastered.subtypes_view import render_subtypes

samples = pd.Index(["a", "b", "c", "d"])
data = CohortData(
    cohort="TCGA",
    expression=pd.DataFrame([[1, 2, 3, 4]], index=["G"], columns=samples),
    annotations=pd.DataFrame({
        "Cancer Type": ["LUAD", "LUSC", "LUAD", "LUAD"],
        "Gender": ["FEMALE", "MALE", None, pd.NA],
        "Excluded field": ["W", "X", "Y", "Z"],
    }, index=samples),
    survival=pd.DataFrame({"Time": [1, 2], "Status": [0, 1]}, index=samples[:2]),
    endpoint="DSS",
    subtype_fields=("Cancer Type", "Gender"),
)
selected = render_global_subtypes(data, ("TCGA",))
render_subtypes(selected, total_samples=len(samples))
"""
    ).run()

    assert not app.exception
    assert len(app.multiselect) == 2
    app.multiselect[0].select("LUAD").run()

    assert not app.exception
    assert app.main.caption[0].value == "3 of 4 samples selected. 1 with a complete DSS endpoint."
    expected = pd.DataFrame({
        "Annotation": ["Cancer Type", "Gender", "Gender"],
        "Value": ["LUAD", "FEMALE", "(Missing)"],
        "Samples": [3, 1, 2],
    })
    pd.testing.assert_frame_equal(app.dataframe[0].value, expected)

    app.radio[0].set_value("AND")
    app.multiselect[1].select("MALE").run()

    assert not app.exception
    assert not app.dataframe
    assert app.main.caption[0].value == "0 of 4 samples selected. 0 with a complete DSS endpoint."
