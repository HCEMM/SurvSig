"""Numerical checks for cluster Cox predictions and their pointwise intervals."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from survsig_remastered import statistics_cox_model, statistics_prediction
from survsig_remastered.ssgsea_cox_model import fit_cox_details
from survsig_remastered.statistics_cox_model import fit_cluster_cox
from survsig_remastered.statistics_prediction import survival_curves

_REFERENCES = {"Cluster": "S2", "Sex": "F"}
_CLINICAL = ("Age", "Sex")
_CI = ["Lower 95% CI", "Upper 95% CI"]


@pytest.fixture
def cases():
    rng = np.random.default_rng(815)
    frame = pd.DataFrame({
        "Time": rng.integers(1, 21, 180).astype(float),
        "Status": rng.binomial(1, .7, 180),
        "Cluster": np.tile(["S1", "S2", "S3"], 60),
        "Sex": rng.choice(["F", "M"], 180),
        "Age": rng.integers(4, 8, 180).astype(float) * 10,
    })
    frame.loc[:2, "Time"] = 0
    frame.loc[:2, "Status"] = [1, 0, 1]
    frame.loc[3, ["Time", "Status"]] = [27., 0]
    frame.loc[frame.Cluster.eq("S2"), "Time"] *= .5
    frame.loc[4:8, "Age"] = np.nan
    frame.loc[8:11, "Sex"] = None
    return frame


@pytest.mark.parametrize("clinical", [(), _CLINICAL])
def test_curves_average_lifelines_predictions_over_entire_common_case_set(cases, clinical):
    result = fit_cluster_cox(cases, clinical, _REFERENCES, age_years=10)
    assert not result.prediction_issue
    output = survival_curves(result.prediction, confidence=True)
    cases = cases.dropna(subset=list(clinical)).copy()
    cases["Age"] /= 10
    assert set(output.Model) == ({"Adjusted", "Unadjusted"} if clinical else {"Unadjusted"})
    assert (output["Lower 95% CI"] <= output.Survival).all()
    assert (output.Survival <= output["Upper 95% CI"]).all()
    assert output[_CI].min().min() >= 0 and output[_CI].max().max() <= 1
    for model, curves in output.groupby("Model"):
        fields = ("Cluster", *clinical) if model == "Adjusted" else ("Cluster",)
        terms, fit, data = fit_cox_details(cases, fields, _REFERENCES, group_label="Cluster")
        for level, curve in curves.groupby("Cluster"):
            assert curve.Time.iloc[0] == curve.Time.iloc[1] == 0
            assert curve.Survival.iloc[0] == 1 and curve.Survival.iloc[1] < 1
            assert curve.Time.iloc[-1] == cases.Time[cases.Cluster == level].max()
            assert curve.Survival.is_monotonic_decreasing
            design = data[fit.params_.index].copy()
            for idx, row in terms[terms.Variable == "Cluster"].iterrows():
                design[fit.params_.index[idx]] = float(row.Contrast == level)
            expected = fit.predict_survival_function(design).loc[curve.Time.iloc[1:]].mean(axis=1)
            np.testing.assert_allclose(curve.Survival.iloc[1:], expected, atol=1e-12)
            if level == "S1":
                assert curve.Survival.iloc[-1] == curve.Survival.iloc[-2]


def test_delta_ci_matches_finite_differences_including_baseline_dependence(cases):
    """Rebuild the risk sets directly, without centering, blocking or grouping profiles."""
    data = cases.dropna()
    _, model, training = fit_cox_details(data, ("Cluster", *_CLINICAL), _REFERENCES)
    beta = model.params_.to_numpy()
    observed = training[model.params_.index].to_numpy()
    target = observed.copy()
    target[:, :2] = [0, 1]  # S3, with S2 as reference
    events = data.Time[data.Status.eq(1) & data.Time.le(7)].value_counts().sort_index()
    at_risk = np.array([data.Time >= time for time in events.index], dtype=float)

    def components(b):
        denominators = at_risk @ np.exp(observed @ b)
        hazard = (events.to_numpy() / denominators).sum()
        risk = np.exp(target @ b)
        return denominators, risk, np.exp(-hazard * risk)

    def standardized(b):
        return components(b)[-1].mean()

    totals, risk, individual = components(beta)
    eps = 1e-6
    gradient = np.array([
        (standardized(beta + step) - standardized(beta - step)) / (2 * eps)
        for step in eps * np.eye(len(beta))
    ])
    var = np.mean(risk * individual) ** 2 * np.sum(events.to_numpy() / totals ** 2)
    var += gradient @ model.variance_matrix_.to_numpy() @ gradient
    s = individual.mean()
    delta = norm.ppf(.975) * np.sqrt(var) / (-s * np.log(s))
    expected = s ** np.exp([delta, -delta])
    prediction = fit_cluster_cox(cases, _CLINICAL, _REFERENCES).prediction
    curves = survival_curves(prediction, confidence=True)
    row = curves.loc[(curves.Cluster == "S3") & (curves.Model == "Adjusted") & (curves.Time <= 7)].iloc[-1]
    np.testing.assert_allclose(row[_CI].to_numpy(float), expected, atol=1e-9, rtol=1e-8)


def test_blocking_reference_and_age_units_preserve_predictions_without_refits(cases, monkeypatch):
    result = fit_cluster_cox(cases, _CLINICAL, _REFERENCES)
    other = fit_cluster_cox(cases, _CLINICAL, {"Cluster": "S3", "Sex": "M"}, age_years=10)
    monkeypatch.setattr(statistics_cox_model, "fit_cox_details", lambda *a, **k: pytest.fail("refitted"))
    full = survival_curves(result.prediction, confidence=True)
    monkeypatch.setattr(statistics_prediction, "_BLOCK_CELLS", 8)
    small = survival_curves(other.prediction, confidence=True)
    order = ["Model", "Cluster", "Time"]
    pd.testing.assert_frame_equal(full.sort_values(order, ignore_index=True),
                                  small.sort_values(order, ignore_index=True))
    monkeypatch.setattr(statistics_prediction, "_baseline_terms", lambda *a: pytest.fail("computed CI"))
    plain = survival_curves(result.prediction, confidence=False)
    assert plain[_CI].isna().all().all()
    pd.testing.assert_frame_equal(plain.drop(columns=_CI), full.drop(columns=_CI))


def test_failed_prediction_snapshot_does_not_hide_existing_cox_results(cases, monkeypatch):
    def fail(*args):
        raise ValueError("Invalid baseline")

    monkeypatch.setattr(statistics_cox_model, "prepare_prediction", fail)
    result = fit_cluster_cox(cases, _CLINICAL, _REFERENCES)
    assert result.prediction is None and result.prediction_issue == "Invalid baseline"
    assert not result.models.empty and not result.diagnostics.empty
