"""Nested Cox models for sample clusters using a single complete-case analysis set."""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import chi2

from .cohort import CohortData
from .ssgsea_cox_model import AGE_FIELDS, CoxData, _fields, cox_frame, fit_cox_details
from .statistics_prediction import CoxPrediction, prepare_prediction

AGE_SOURCES = {
    "George-SCLC": "Diagnosis Age", "Anish-SCLC": "Age at diagnosis",
    "TCGA": "age_at_initial_pathologic_diagnosis",
}

# The original cluster-based model offered these molecular annotations in addition
# to the shared score-based model fields. Only Statistics uses this extension.
_CLUSTER_FIELDS = {
    "Jiang-SCLC": ("EMT", "NE"),
    "George-LCNEC": ("EMT", "NE", "NAPY"),
    "Fernandez-Carcinoid": ("EMT", "NE", "NAPY"),
    "Liu-SCLC": ("EMT", "NE", "NAPY"),
    "Alcala-Carcinoid": ("EMT", "NE", "NAPY"),
}


@dataclass(frozen=True)
class ClusterCox:
    estimates: pd.DataFrame
    models: pd.DataFrame
    global_test: pd.DataFrame
    diagnostics: pd.DataFrame
    residuals: pd.DataFrame
    diagnostic_issue: str = ""
    prediction: CoxPrediction | None = None
    prediction_issue: str = ""


def statistics_cox_sources(data: CohortData) -> dict[str, str]:
    sources, _ = _fields(data)
    sources.update({name: name for name in _CLUSTER_FIELDS.get(data.cohort, ())})
    return sources


def grouping_source(data: CohortData, field: str | None) -> str | None:
    """Resolve the selected display field to its clinical source before testing."""
    if not field or field in data.subtype_fields:
        return field
    from .lung import LUNG_HEATMAP_ANNOTATIONS
    from .tcga import TCGA_HEATMAP_ANNOTATIONS

    extras = TCGA_HEATMAP_ANNOTATIONS if data.cohort == "TCGA" else LUNG_HEATMAP_ANNOTATIONS.get(data.cohort, {})
    return extras.get(field, field)


def prepare_statistics_cox(data: CohortData, labels: pd.Series, minimum: int = 3) -> CoxData:
    """Screen every categorical field among clustered samples with a valid endpoint."""
    rows = data.survival.reindex(labels.index).dropna()
    rows = rows[np.isfinite(rows.Time) & rows.Time.ge(0) & rows.Status.isin([0, 1])]
    # A clinical variable defining the groups would duplicate the group contrasts.
    grouping = grouping_source(data, labels.attrs.get("sample_annotation"))
    sources = {key: value for key, value in statistics_cox_sources(data).items() if value != grouping}
    categorical = tuple(field for field in sources if field not in AGE_FIELDS)
    frame = cox_frame(data, rows.assign(Cluster=labels), minimum, sources, categorical)
    # These continuous fields are not offered by the legacy score-based Cox views.
    source = AGE_SOURCES.get(data.cohort)
    if source != grouping and source in data.annotations and not set(AGE_FIELDS).intersection(frame):
        age = pd.to_numeric(data.annotations[source].reindex(rows.index), errors="coerce")
        age = age.where(np.isfinite(age)).astype(float)
        if age.nunique() >= 2:
            frame["Age"] = age
    options = tuple(frame.columns[2:])
    defaults = tuple(field for field in AGE_FIELDS if field in options)[:1]
    return CoxData(frame, options, defaults, tuple(field for field in categorical if field in options))


def selected_cox_frame(inputs: CoxData, fields: tuple[str, ...], minimum: int) -> pd.DataFrame:
    """Recheck the joint analysis set. Excluding one rare level can make another rare."""
    frame = inputs.frame.loc[:, ["Time", "Status", *fields]].copy()
    categorical = [field for field in fields if field in inputs.filtered]
    if minimum <= 1 or len(fields) == 1 or not categorical:
        return frame
    complete = frame.notna().all(axis=1)
    while complete.any() and not complete.all():
        # All fields see the same rows within a pass. Track the reason for each
        # exclusion on the original sample axis used by the preview and export.
        changed = False
        for field in categorical:
            values = frame.loc[complete, field]
            counts = values.value_counts()
            rare = counts.index[(counts > 0) & (counts < minimum)]
            if len(rare):
                frame.loc[values.index[values.isin(rare)], field] = pd.NA
                changed = True
        if not changed:
            break
        complete = frame.notna().all(axis=1)
    return frame


def cox_samples(labels: pd.Series, frame: pd.DataFrame, fields: tuple[str, ...]) -> pd.DataFrame:
    """Record all clustered samples, including those absent from the survival table."""
    reason = pd.Series("Missing or invalid endpoint", index=labels.index)
    reason.loc[frame.index] = ""
    for field in fields:
        missing = frame.index[frame[field].isna()]
        name = labels.attrs.get("sample_annotation", field) if field == "Cluster" else field
        reason.loc[missing] += name + ", "
    reasons = reason.str.rstrip(", ")
    return pd.DataFrame({
        "Sample": labels.index, "Cluster": labels, "Time": frame.Time, "Status": frame.Status,
        "Included": reasons.eq(""), "Missing or filtered": reasons,
    }, index=labels.index).reset_index(drop=True)


def _diagnostics(model, training, terms):
    """Align event rows and term IDs explicitly. Lifelines sorts rows and test names."""
    from lifelines.statistics import proportional_hazard_test

    if training.loc[training.Status.eq(1), "Time"].nunique() < 2:
        raise ValueError("At least two distinct event times are required.")
    residuals = model.compute_residuals(training, kind="scaled_schoenfeld")
    tests = proportional_hazard_test(
        model, training, time_transform="km", precomputed_residuals=residuals,
    ).summary.reindex(model.params_.index)
    if not np.isfinite(tests[["test_statistic", "p"]]).all().all():
        raise ValueError("A proportional hazards test could not be estimated.")
    table = terms[["Model", "Variable", "Contrast", "Reference"]].copy()
    table["Term"] = model.params_.index
    table["PH statistic"] = tests.test_statistic.to_numpy()
    table["PH p"] = tests.p.to_numpy()
    table["Time transform"] = "1 - Kaplan-Meier survival"
    residuals.insert(0, "Time", training.loc[residuals.index, "Time"])
    residuals.insert(0, "Sample", residuals.index)
    return table, residuals.reset_index(drop=True)


def fit_cluster_cox(
    frame: pd.DataFrame, clinical: tuple[str, ...], references: dict[str, str], *,
    age_years: int = 1, total: int | None = None, include_cluster: bool = True,
) -> ClusterCox:
    """Fit the primary model and its nested alternatives without retaining estimators."""
    if age_years not in (1, 10):
        raise ValueError("Choose age in years or decades.")
    fields = ("Cluster", *clinical) if include_cluster else clinical
    cases = frame.loc[:, ["Time", "Status", *fields]].dropna()
    if cases.Time.lt(0).any():
        raise ValueError("Survival time must be non-negative.")
    for field in clinical:
        if field in AGE_FIELDS:
            cases[field] = cases[field] / age_years
    excluded = (len(frame) if total is None else total) - len(cases)
    estimates, models = [], []

    def fit(name, selected):
        table, model, training = fit_cox_details(cases, selected, references, group_label="Cluster")
        table.insert(0, "Model", name)
        table["Excluded"] = excluded
        if age_years == 10:
            table.loc[table.Variable.isin(AGE_FIELDS), "Contrast"] = "Per 10 years"
        estimates.append(table)
        models.append({
            "Model": name, "Variables": ", ".join(selected), "Samples": len(cases),
            "Events": int(cases.Status.sum()), "Excluded": excluded, "Parameters": len(table),
            "Log partial likelihood": float(model.log_likelihood_), "Ties": "Efron",
        })
        return model, training

    name = "Clinical only"
    if include_cluster:
        name = "Adjusted" if clinical else "Unadjusted"
    primary, training = fit(name, fields)
    issue = ""
    try:
        diagnostic, residuals = _diagnostics(primary, training, estimates[0])
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as error:
        issue = str(error)
        diagnostic, residuals = pd.DataFrame(), pd.DataFrame()
    if not include_cluster:
        return ClusterCox(estimates[0], pd.DataFrame(models), pd.DataFrame(), diagnostic, residuals, issue)
    unadjusted = fit("Unadjusted", ("Cluster",))[0] if clinical else None
    prediction, prediction_issue = None, ""
    try:
        prediction = prepare_prediction(training, cases, estimates[0], primary, unadjusted)
    except (ValueError, KeyError, ArithmeticError, np.linalg.LinAlgError) as error:
        prediction_issue = str(error)
    del unadjusted
    if clinical:
        fit("Clinical only", clinical)
        statistic = 2 * (primary.log_likelihood_ - models[-1]["Log partial likelihood"])
        df = len(primary.params_) - models[-1]["Parameters"]
    else:
        statistic = primary.log_likelihood_ratio_test().test_statistic
        df = len(primary.params_)
    if df < 1 or not np.isfinite(statistic) or statistic < -1e-7:
        raise ValueError("The nested models did not produce a valid likelihood ratio.")
    statistic = max(0.0, float(statistic))
    test = pd.DataFrame([{
        "Model": name, "Baseline": "Clinical only" if clinical else "Null",
        "Samples": len(cases), "Events": int(cases.Status.sum()),
        "LR statistic": statistic, "df": df, "Global cluster p": chi2.sf(statistic, df),
    }])
    return ClusterCox(pd.concat(estimates, ignore_index=True), pd.DataFrame(models),
                      test, diagnostic, residuals, issue, prediction, prediction_issue)
