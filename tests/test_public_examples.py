from pathlib import Path

from streamlit.testing.v1 import AppTest

from examples.cohort_template import example_cohort


def test_synthetic_cohort_keeps_samples_without_follow_up():
    data = example_cohort()
    assert data.expression.columns.difference(data.survival.index).tolist() == ["S03"]
    app = AppTest.from_file(str(Path(__file__).parents[1] / "examples" / "cohort_template.py"))
    app.run(timeout=20)
    assert not app.exception
    assert [metric.value for metric in app.metric] == ["6", "5"]
    app.multiselect[0].select("A")
    app.selectbox[0].select("GENE_B")
    app.run(timeout=20)
    assert not app.exception
    assert [metric.value for metric in app.metric] == ["3", "2"]
    assert app.dataframe[0].value.index.tolist() == ["S01", "S03", "S05"]
