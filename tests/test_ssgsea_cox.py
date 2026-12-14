from io import BytesIO

import numpy as np
import pandas as pd
import pytest
from PIL import Image

from survsig_remastered.cohort import CohortData
from survsig_remastered.ssgsea_cox_model import fit_cox, prepare_cox_data


def _cohort(annotations, rows, cohort="George-SCLC"):
    return CohortData(
        cohort, pd.DataFrame(columns=annotations.index), annotations,
        rows[["Time", "Status"]], "OS", tuple(annotations.columns),
    )


@pytest.fixture
def tied():
    rng = np.random.default_rng(814)
    rows = pd.DataFrame({
        "Time": rng.integers(1, 16, 90),
        "Status": rng.binomial(1, 0.65, 90),
        "Cluster": np.tile(["Low", "High", "Intermediate"], 30),
        "Sex": rng.choice(["F", "M"], 90),
        "Age": rng.integers(40, 80, 90),
    })
    rows.loc[[0, 2, 7], "Sex"] = None
    return rows


def test_george_stages_missing_codes_and_rare_filter_are_field_specific(tied):
    annotations = tied[["Sex", "Age"]].copy()
    annotations["UICC"] = ["IA", "IB", "IIA", "IIB", "IIIA", "IIIB"] * 15
    annotations.loc[0, "UICC"] = "NA_UICC"
    annotations.loc[1, "UICC"] = "IV"
    annotations["Ethnicity Category"] = ["NA_EC", "A", "B"] * 30
    annotations["Chemotherapy"] = ["yes"] * 89 + ["no"]
    annotations["EMT"] = ["a", "b"] * 45
    annotations["NE"] = ["a", "b", "c"] * 30
    annotations["NAPY"] = ["a", "b", "c", "d", "e"] * 18
    annotations["Status"] = 0
    data = _cohort(annotations, tied)
    rows = tied[["Time", "Status", "Cluster"]].iloc[::-1]
    result = prepare_cox_data(data, rows)
    assert result.frame.index.equals(rows.index)
    assert result.defaults == ("UICC_stage", "Cluster", "NE", "EMT", "NAPY")
    assert set(result.options) == {*result.defaults, "Chemotherapy", "Sex", "Ethnicity_Category", "Age"}
    assert result.frame["Status"].equals(rows["Status"])
    assert set(result.frame["UICC_stage"].dropna()) == {"Ia", "Ib", "IIa", "IIb", "IIIa", "IIIb"}
    assert result.frame.loc[[0, 1], "UICC_stage"].isna().all()
    assert result.frame["Ethnicity_Category"].isna().sum() == 30
    assert result.frame.loc[89, "Chemotherapy"] == "no"
    assert prepare_cox_data(data, rows, 1).frame.loc[1, "UICC_stage"] == "IV"
    assert data.annotations.loc[0, "UICC"] == "NA_UICC"


def test_tcga_uses_legacy_aliases_clinical_order_and_no_outcome_leakage(tied):
    annotations = pd.DataFrame({
        "AJCC Stage": ["Stage II", "Stage I", "[Unknown]"] * 30,
        "Clinical Stage": ["[Not Applicable]"] * 90,
        "Hist. Type": ["A", "B"] * 45,
        "Hist. Grade": ["G1", "G2"] * 45,
        "ST-Selected": ["a", "b"] * 45,
        "ST-other": ["a", "b"] * 45,
        "ST-mRNA": ["1_mRNA", "2_mRNA"] * 45,
        "Race": ["A", "B"] * 45,
        "OS.time": tied["Time"],
        "DSS": tied["Status"],
        "age_at_initial_pathologic_diagnosis": tied["Age"],
    })
    result = prepare_cox_data(_cohort(annotations, tied, "TCGA"), tied)
    assert result.defaults == ("AJCC_Stage", "Hist.type", "Cluster")
    assert set(result.options) == {*result.defaults, "Hist.grade", "ST_mRNA", "Race"}
    assert set(result.frame["AJCC_Stage"].dropna()) == {"Stage I", "2"}


@pytest.mark.parametrize("cohort,source,field", [
    ("Anish-SCLC", "Immunotherapy prior to biopsy", "Immunotherapy"),
    ("Jiang-SCLC", "UICC stage", "SCLC_staging"),
    ("George-LCNEC", "UICC Stage", "SCLC_staging"),
    ("Fernandez-Carcinoid", "cluster_LNET", "cluster_LNET"),
    ("Alcala-Carcinoid", "Molecular_clusters", "Molecular_clusters"),
    ("Liu-SCLC", "TNM_Stage", "Stage"),
    ("Rousseaux-Mixed(non-NE)", "Histology", "Histology"),
])
def test_cohort_specific_default_fields(tied, cohort, source, field):
    annotations = pd.DataFrame({source: ["A", "B"] * 45, "age": tied.Age})
    result = prepare_cox_data(_cohort(annotations, tied, cohort), tied)
    assert result.defaults == ("Cluster", field)
    assert result.frame[field].tolist() == annotations[source].tolist()
    assert result.frame.age.dtype == float


def test_efron_model_matches_r_and_reports_one_year_age_effect(tied):
    result = fit_cox(tied, ("Cluster", "Sex", "Age"), {"Cluster": "Low", "Sex": "F"})
    assert result["Variable"].tolist() == ["ssGSEA group", "ssGSEA group", "Sex", "Age"]
    assert result["Contrast"].tolist() == ["High", "Intermediate", "M", "Per year"]
    assert result["Reference"].tolist() == ["Low", "Low", "F", ""]
    assert (result[["Samples", "Events", "Excluded"]] == [87, 61, 3]).all().all()
    # survival 3.8-6 coxph(Surv(Time,Status) ~ Cluster + Sex + Age, na.action=na.exclude)
    # and survivalAnalysis 0.3.0 analyse_multivariate, factors releveled to Low and F.
    expected = [
        [1.619370015692009, 0.843770220941767, 3.107906847903941, 0.147271337880535],
        [0.903971450528680, 0.484749717331531, 1.685744940439128, 0.750842136107307],
        [0.921663364924832, 0.536565045775771, 1.583150756710962, 0.767581858076073],
        [1.009285129403723, 0.988844554408121, 1.030148235022858, 0.375970095034805],
    ]
    np.testing.assert_allclose(
        result[["HR", "Lower 95% CI", "Upper 95% CI", "Wald p"]], expected, rtol=2e-7,
    )


def test_intermediate_exclusion_precedes_complete_cases_and_ignores_other_fields(tied):
    data = _cohort(tied[["Sex", "Age"]].assign(EMT=None), tied)
    rows = tied.loc[tied.Cluster != "Intermediate", ["Time", "Status", "Cluster"]]
    inputs = prepare_cox_data(data, rows)
    assert "Intermediate" not in set(inputs.frame.Cluster)
    selected = ("Cluster", "Sex")
    result = fit_cox(inputs.frame, selected, {"Cluster": "Low", "Sex": "F"})
    assert (result["Samples"] == 58).all()
    assert (result["Excluded"] == 2).all()
    assert (result["Events"] == rows.drop(index=[0, 7]).Status.sum()).all()
    reverse = fit_cox(inputs.frame, selected, {"Cluster": "High", "Sex": "F"})
    assert result["HR"].iat[0] * reverse["HR"].iat[0] == pytest.approx(1.0, abs=1e-7)


def test_cox_diagnostics_for_lost_reference_no_events_and_singular_models(tied):
    tied.loc[tied.Cluster == "Low", "Sex"] = None
    with pytest.raises(ValueError, match="reference.*Low"):
        fit_cox(tied, ("Cluster", "Sex"), {"Cluster": "Low", "Sex": "F"})
    with pytest.raises(ValueError, match="events"):
        fit_cox(tied.assign(Status=0), ("Cluster",), {"Cluster": "High"})
    with pytest.raises(ValueError, match="No events.*Low"):
        fit_cox(tied.assign(Status=tied.Cluster.ne("Low").astype(int)), ("Cluster",), {"Cluster": "High"})
    with pytest.raises(ValueError, match="collinear"):
        fit_cox(tied.assign(Copy=tied.Cluster), ("Cluster", "Copy"), {"Cluster": "Low", "Copy": "High"})
    with pytest.raises(ValueError, match="five"):
        fit_cox(tied, tuple("abcdef"), {})


def test_forest_exports_use_estimates_without_refitting(tied, monkeypatch):
    from lifelines import CoxPHFitter

    from survsig_remastered.ssgsea_cox import forest_bytes

    result = fit_cox(tied, ("Cluster", "Sex", "Age"), {"Cluster": "Low", "Sex": "F"})
    monkeypatch.setattr(CoxPHFitter, "fit", lambda *a, **k: pytest.fail("Unexpected refit"))
    with Image.open(BytesIO(forest_bytes(result, "png"))) as image:
        assert image.width >= 1600
        assert image.height >= 400
    pdf = forest_bytes(result, "pdf")
    assert pdf.startswith(b"%PDF") and b"/FontFile2" in pdf and b"/Subtype /Image" not in pdf


def test_forest_style_only_changes_the_estimates_and_intervals(tied):
    from matplotlib.colors import to_hex

    from survsig_remastered.ssgsea_cox import ForestStyle, _forest_figure

    result = fit_cox(tied, ("Cluster",), {"Cluster": "Low"})
    default = _forest_figure(result).axes[0]
    intervals, markers = default.collections
    assert markers.get_sizes() == [58]
    assert to_hex(markers.get_facecolor()[0]) == to_hex(intervals.get_color()[0]) == "#156790"
    assert intervals.get_linewidths() == [1.8]
    style = ForestStyle(marker_size=10., border_width=2., ci_width=3., marker_color="#112233",
                        border_color="#aabbcc", ci_color="#441199")
    edited = _forest_figure(result, style).axes[0]
    lines, points = edited.collections
    assert points.get_sizes() == [100]
    assert points.get_linewidths() == [2.]
    assert lines.get_linewidths() == [3.]
    assert to_hex(points.get_facecolor()[0]) == style.marker_color
    assert to_hex(points.get_edgecolor()[0]) == style.border_color
    assert to_hex(lines.get_color()[0]) == style.ci_color
    np.testing.assert_array_equal(points.get_offsets(), markers.get_offsets())
    np.testing.assert_array_equal(lines.get_segments(), intervals.get_segments())
    assert edited.get_xscale() == "log"
    assert edited.get_xlim() == default.get_xlim()


def test_controls_keep_only_applied_results_and_cache_ui_reruns(monkeypatch):
    from streamlit.testing.v1 import AppTest

    from survsig_remastered import ssgsea_cox

    calls = []
    original = ssgsea_cox.fit_cox

    def counted(*args, **kwargs):
        calls.append(True)
        return original(*args, **kwargs)

    monkeypatch.setattr(ssgsea_cox, "fit_cox", counted)
    callbacks = {}
    monkeypatch.setattr(ssgsea_cox, "render_plot_downloads",
                        lambda plots, *, key, render_on_download: callbacks.update(render_on_download))
    app = AppTest.from_string("""
import numpy as np
import pandas as pd
import streamlit as st
from survsig_remastered.cohort import CohortData
from survsig_remastered.ssgsea_cox import render_cox

rng = np.random.default_rng(814)
rows = pd.DataFrame({
    "Time": rng.integers(1,16,90), "Status": rng.binomial(1,0.65,90),
    "Cluster": np.tile(["Low","High","Intermediate"],30),
})
annotations = pd.DataFrame({"Sex":rng.choice(["F","M"],90), "Age":rng.integers(40,80,90)})
data = CohortData(
    "George-SCLC",pd.DataFrame(columns=rows.index),annotations,rows[["Time","Status"]],"OS",(),
)
exports = {}
exclude = st.checkbox("Exclude")
if exclude:
    rows = rows[rows.Cluster != "Intermediate"]
render_cox(data, rows, str(exclude), exports)
st.text(",".join(exports))
""", default_timeout=15).run()
    assert not app.exception
    assert app.multiselect[0].value == ["Cluster"]
    assert app.selectbox[0].value == "High"
    assert app.selectbox[0].options == ["Low (n=30)", "High (n=30)", "Intermediate (n=30)"]
    assert not calls and not app.text[-1].value
    app.button[0].click().run()
    assert not app.exception
    assert app.text[-1].value == "ssgsea_cox.csv"
    assert app.dataframe[0].value.Samples.tolist() == [90, 90]
    app.run()
    assert app.text[-1].value == "ssgsea_cox.csv"
    assert len(calls) == 1
    initial = callbacks["Download PNG"]()
    original_table = app.dataframe[0].value
    app.number_input(key="ssgsea_marker_size:forest").set_value(10.)
    app.number_input(key="ssgsea_ci_width:forest").set_value(3.)
    app.color_picker(key="ssgsea_border_color:forest").set_value("#123456").run()
    assert not app.exception
    style = ssgsea_cox.ForestStyle(marker_size=10., ci_width=3., border_color="#123456")
    assert callbacks["Download PNG"]() != initial
    assert callbacks["Download PNG"]() == ssgsea_cox.forest_bytes(original_table, "png", style)
    assert callbacks["Download PDF"].args[-1] == style
    assert callbacks["Download PDF"]().startswith(b"%PDF")
    assert app.dataframe[0].value.equals(original_table)
    app.button(key="ssgsea_marker_reset:forest").click().run()
    assert not app.exception
    assert callbacks["Download PNG"]() == initial
    assert len(calls) == 1
    app.selectbox[0].select("Low").run()
    assert not app.text[-1].value and not app.dataframe
    app.button[0].click().run()
    assert len(calls) == 2 and app.dataframe[0].value.Reference.tolist() == ["Low", "Low"]
    app.checkbox[0].check().run()
    assert not app.text[-1].value and not app.dataframe
    assert not any("Intermediate" in option for option in app.selectbox[0].options)
    app.button[0].click().run()
    assert not app.exception and app.dataframe[0].value.Samples.tolist() == [60]
    app.number_input[0].set_value(4).run()
    assert not app.text[-1].value and not app.dataframe
