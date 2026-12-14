"""Clinical fields and complete-case Cox estimates for applied survival groups."""

from dataclasses import dataclass
from typing import TYPE_CHECKING
from warnings import catch_warnings, simplefilter

import numpy as np
import pandas as pd

from .cohort import CohortData

if TYPE_CHECKING:
    from lifelines import CoxPHFitter

# sg_ssgsea_multi_data filters the first tuple for rare levels. Other eligible
# fields in the second tuple are never filtered by frequency or preselected.
_LUNG = {
    "George-SCLC": (
        ("UICC_stage", "Cluster", "NE", "EMT", "NAPY"),
        ("Chemotherapy", "Sex", "Ethnicity_Category"),
    ),
    "Rousseaux-Mixed(non-NE)": (
        ("Cluster", "Gender", "Histology", "NE", "EMT"), ("NAPY", "SurvSig_Mol.Subtype"),
    ),
    "Anish-SCLC": (("Cluster", "SCLC_staging", "Immunotherapy", "Sex"), ("EMT", "NAPY", "NE")),
    "Jiang-SCLC": (("Cluster", "SCLC_staging", "Chemotherapy", "Gender"), ()),
    "George-LCNEC": (("Cluster", "SCLC_staging", "Gender", "Classification"), ()),
    "Fernandez-Carcinoid": (("Cluster", "SCLC_staging", "Gender", "Histopathology", "cluster_LNET"), ()),
    "Liu-SCLC": (("Cluster", "Stage", "Gender", "Tumor_site", "Smoke"), ()),
    "Alcala-Carcinoid": (
        ("Cluster", "Smoke", "Gender", "Histopathology", "Molecular_clusters"),
        ("Histopathology_simplified",),
    ),
}
_LUNG_SOURCES = {
    "UICC_stage": "UICC", "Ethnicity_Category": "Ethnicity Category",
    "Immunotherapy": "Immunotherapy prior to biopsy", "Stage": "TNM_Stage",
}
_TCGA_SOURCES = {
    "AJCC_Stage": "AJCC Stage", "Clinical_Stage": "Clinical Stage",
    "Hist.type": "Hist. Type", "Hist.grade": "Hist. Grade",
    "Cancer Type": "Cancer Type", "Gender": "Gender", "Race": "Race",
}
AGE_FIELDS = ("Age", "age")
_MISSING = {
    "", "NA", "NaN", "nan", "NA_UICC", "NA_EC", "NA_Sex", "NA_Smoke",
    "[Not Available]", "[Unknown]", "[Not Evaluated]", "[Not Applicable]", "[Discrepancy]",
}
# Undo display-only renames in lung._load_annotations for the legacy Cox table.
_RECODE = {
    ("George-SCLC", "UICC_stage"): {
        "IA": "Ia", "IB": "Ib", "IIA": "IIa", "IIB": "IIb", "IIIA": "IIIa", "IIIB": "IIIb",
    },
    ("Alcala-Carcinoid", "Molecular_clusters"): {"Supra_carcinoid_MC": "Supra_carcinoid"},
    ("Alcala-Carcinoid", "Histopathology_simplified"): {
        "Supra_carcinoid_HS": "Supra_carcinoid", "Atypical_HS": "Atypical", "Typical_HS": "Typical",
    },
    ("Liu-SCLC", "Smoke"): {"unknown": pd.NA},
    ("TCGA", "AJCC_Stage"): {"Stage II": "2"},
}


@dataclass(frozen=True)
class CoxData:
    frame: pd.DataFrame
    options: tuple[str, ...]
    defaults: tuple[str, ...]
    filtered: tuple[str, ...]


def variable_label(field: str, *, group_label: str = "ssGSEA group") -> str:
    return group_label if field == "Cluster" else field


def _fields(data):
    if data.cohort == "TCGA":
        # Clinical columns precede the annotation aliases in the legacy merge.
        sources = _TCGA_SOURCES.copy()
        for field in data.subtype_fields:
            if field.startswith("ST-") and field not in ("ST-Selected", "ST-other"):
                sources[field.replace("ST-", "ST_")] = field
        filtered = (*sources, "Cluster")
    else:
        filtered, others = _LUNG.get(data.cohort, (("Cluster",), ()))
        sources = {key: _LUNG_SOURCES.get(key, key) for key in (*filtered, *others)}
        if "SCLC_staging" in sources:
            sources["SCLC_staging"] = {
                "Anish-SCLC": "Tumor_Stage", "Jiang-SCLC": "UICC stage",
            }.get(data.cohort, "UICC Stage")
    sources["Cluster"] = "Cluster"
    sources.update({field: field for field in AGE_FIELDS})
    return sources, filtered


def cox_frame(data: CohortData, rows: pd.DataFrame, minimum: int, sources: dict[str, str],
              filtered: tuple[str, ...]) -> pd.DataFrame:
    """Align and recode the supplied fields, screening the designated categorical levels."""
    if not 1 <= minimum <= 10:
        raise ValueError("The minimum category size must be between 1 and 10.")
    if not rows.index.is_unique or not rows.index.isin(data.annotations.index).all():
        raise ValueError("Cox samples must have unique identifiers from the active cohort.")
    columns = {"Time": rows["Time"], "Status": rows["Status"]}
    for field, source in sources.items():
        if field == "Cluster":
            values = rows[field]
        elif source in data.annotations:
            values = data.annotations[source].reindex(rows.index)
        else:
            continue
        if field in AGE_FIELDS:
            values = pd.to_numeric(values, errors="coerce").astype(float)
            values = values.where(np.isfinite(values))
        else:
            values = values.astype("string").str.strip()
            values = values.mask(values.isin(_MISSING))
            if mapping := _RECODE.get((data.cohort, field)):
                values = values.replace(mapping)
            if field in filtered and minimum > 1:
                counts = values.value_counts()
                values = values.mask(values.isin(counts[counts < minimum].index))
        if values.nunique() >= 2:
            columns[field] = values
    return pd.DataFrame(columns)


def prepare_cox_data(data: CohortData, rows: pd.DataFrame, minimum: int = 3) -> CoxData:
    """Align annotations to the survival rows *after* any Intermediate exclusion."""
    sources, filtered = _fields(data)
    frame = cox_frame(data, rows, minimum, sources, filtered)
    options = tuple(frame.columns[2:])
    filtered = tuple(f for f in filtered if f in options)
    if data.cohort == "TCGA":
        clinical = tuple(field for field in filtered if field != "Cluster")
        defaults = clinical[:2] + (("Cluster",) if "Cluster" in options else ())
    else:
        defaults = filtered
    return CoxData(frame, options, defaults, filtered)


def fit_cox(
    frame: pd.DataFrame, selected: tuple[str, ...], references: dict[str, str], *,
    group_label: str = "ssGSEA group",
) -> pd.DataFrame:
    """Fit one unpenalized Efron model. No implicit baseline changes or imputation."""
    return fit_cox_details(frame, selected, references, group_label=group_label)[0]


def fit_cox_details(
    frame: pd.DataFrame, selected: tuple[str, ...], references: dict[str, str], *,
    group_label: str = "ssGSEA group",
) -> tuple[pd.DataFrame, "CoxPHFitter", pd.DataFrame]:
    """Expose the fitted estimator and exact training rows for model comparisons and diagnostics."""
    from lifelines import CoxPHFitter
    from lifelines.exceptions import ConvergenceError, ConvergenceWarning
    from scipy.linalg import LinAlgWarning

    if not 1 <= len(selected) <= 5 or len(set(selected)) != len(selected):
        raise ValueError("Select one to five distinct covariates.")
    cases = frame.loc[:, ["Time", "Status", *selected]].dropna()
    if cases.empty:
        raise ValueError("No complete cases remain. Select fewer covariates.")
    if not np.isfinite(cases["Time"]).all() or not cases["Status"].isin([0, 1]).all():
        raise ValueError("Cox regression requires finite survival times and binary events.")
    events = int(cases["Status"].sum())
    if not events:
        raise ValueError("No events remain among complete cases.")

    # Use internal term IDs so punctuation and repeated level names are safe.
    terms = []
    design = {}
    for field in selected:
        label = variable_label(field, group_label=group_label)
        values = cases[field]
        reference = references.get(field)
        if field not in AGE_FIELDS and reference not in set(values):
            raise ValueError(
                f"The reference '{reference}' for {label} is absent from complete cases. "
                "Select another reference level."
            )
        if values.nunique() < 2:
            raise ValueError(f"{label} is constant among complete cases. Remove this covariate.")
        if field in AGE_FIELDS:
            design[f"x{len(design)}"] = values.astype(float)
            terms.append((label, "Per year", ""))
            continue
        for level in sorted(values.unique()):
            member = values.eq(level)
            if not cases.loc[member, "Status"].any():
                raise ValueError(f"No events for {label} = {level}. A finite effect cannot be estimated.")
            if level != reference:
                design[f"x{len(design)}"] = member.astype(float)
                terms.append((label, level, reference))

    predictors = pd.DataFrame(design)
    if np.linalg.matrix_rank(predictors - predictors.mean()) < len(terms):
        raise ValueError("The selected covariates are collinear. Remove a redundant covariate.")
    model = CoxPHFitter(penalizer=0.0)
    training = predictors.assign(Time=cases["Time"], Status=cases["Status"])
    try:
        with catch_warnings():
            simplefilter("error", ConvergenceWarning)
            simplefilter("error", LinAlgWarning)
            model.fit(training, "Time", "Status", fit_options={"precision": 1e-14, "r_precision": 1e-12})
            summary = model.summary
    except (ConvergenceError, ConvergenceWarning, LinAlgWarning, np.linalg.LinAlgError) as error:
        raise ValueError(
            "Cox regression could not estimate stable effects. Check for separation or "
            "collinearity and try fewer covariates."
        ) from error

    estimates = summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].to_numpy()
    if not np.isfinite(estimates).all() or (estimates[:, :3] <= 0).any():
        raise ValueError("The model could not estimate finite hazard ratios and confidence intervals.")
    result = pd.DataFrame(terms, columns=["Variable", "Contrast", "Reference"])
    result[["HR", "Lower 95% CI", "Upper 95% CI", "Wald p"]] = estimates
    result = result.assign(Samples=len(cases), Events=events, Excluded=len(frame) - len(cases))
    return result, model, training
