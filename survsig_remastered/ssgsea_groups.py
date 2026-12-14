"""Shared cutoff rules for a gene or a scored set with distinct threshold populations."""

from dataclasses import dataclass, replace

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, __version__ as _LIFELINES_VERSION
from lifelines.exceptions import ConvergenceError
from lifelines.statistics import logrank_test
from statsmodels.stats.multitest import multipletests

from .analysis_data_cache import cache_analysis_data
from .elbow import BOTH, ELBOW, LOWER, UPPER, distribution_cutoffs
from .large_data import FINE_CUTOFF_LIMIT
from .numerical_cache import _content_key

# The two legacy scans used different Cox estimators. Include these settings in
# the shared scan key as well as explicitly passing them to the fitter.
_SCAN_MODELS = {"NES": (0.0001, None), "Expression": (0.0, {"step_size": 0.1})}
ELBOW_LABELS = {
    BOTH: ("Low", "Intermediate", "High"),
    LOWER: ("Low", "Rest"),
    UPPER: ("Rest", "High"),
}


def default_scan_step(population: int) -> int:
    """Choose the initial grid for the samples used to compute percentiles."""
    return 5 if population > FINE_CUTOFF_LIMIT else 1


@dataclass(frozen=True)
class GroupResult:
    profile: pd.DataFrame
    rows: pd.DataFrame
    thresholds: tuple[float, ...]
    scan: pd.DataFrame | None = None
    fallback: str | None = None
    elbow_mode: str | None = None

    def exclude_intermediate(self):
        """Mask analysis rows without changing the profile or its cutoffs."""
        return replace(self, rows=self.rows.loc[self.rows.Cluster.ne("Intermediate")])


def valid_endpoint(profile: pd.DataFrame) -> pd.Series:
    """Censoring and follow-up at time zero are valid."""
    time = pd.to_numeric(profile.Time, errors="coerce")
    return (np.isfinite(time) & time.ge(0) & profile.Status.isin([0, 1])).fillna(False).astype(bool)


def _aligned(values: pd.Series, survival: pd.DataFrame, unit: str) -> pd.DataFrame:
    if not values.index.is_unique or not survival.index.is_unique:
        raise ValueError(f"{unit} and survival data must have unique sample IDs.")
    profile = values.rename(unit).to_frame().join(
        survival[["Time", "Status"]], how="left", sort=False,
    ).rename_axis("sample").apply(pd.to_numeric, errors="coerce").astype(float)
    return profile.loc[profile.index.notna() & np.isfinite(profile[unit])]


def matched_scores(scores: pd.Series, survival: pd.DataFrame) -> pd.DataFrame:
    """Only ssGSEA removes missing endpoints before computing thresholds."""
    profile = _aligned(scores, survival, "NES")
    return profile.loc[valid_endpoint(profile)].astype({"Status": int})


def elbow_partition(values: pd.Series, mode: str) -> tuple[tuple[float, ...], np.ndarray]:
    """Use the first value in each right-hand interval, including ties, in preview and analysis."""
    thresholds = distribution_cutoffs(values, mode)
    return thresholds, np.searchsorted(thresholds, values.to_numpy(dtype=float), side="right")


def _partition_statistics(profile: pd.DataFrame, low: np.ndarray) -> tuple[float, float]:
    if not low.any() or low.all():
        raise ValueError("A percentile in the scan produced an empty group.")
    left, right = profile.loc[low], profile.loc[~low]
    p = logrank_test(left.Time, right.Time, left.Status, right.Status).p_value
    data = profile[["Time", "Status"]].assign(High_Group=(~low).astype(int))
    penalty, options = _SCAN_MODELS[profile.columns[0]]
    # This optional specialization uses a protected method in one verified
    # release. Keep all other lifelines versions on the public API.
    if len(data) >= 500 and _LIFELINES_VERSION == "0.30.3":
        from .scan_cox import CutoffCox

        fitter = CutoffCox
    else:
        fitter = CoxPHFitter
    model = fitter(penalizer=penalty).fit(data, "Time", event_col="Status", fit_options=options)
    hr = float(model.hazard_ratios_["High_Group"])
    if not np.isfinite(p) or not np.isfinite(hr) or hr <= 0:
        raise ValueError("The scan produced a non-finite statistic.")
    return float(p), hr


@cache_analysis_data(max_entries=8 * 91)
def _partition_fit(revision: tuple, n_low: int, _rows: pd.DataFrame, _low: np.ndarray):
    """Share raw values between grids. A given profile has nested Low sets."""
    return _partition_statistics(_rows, _low)


@cache_analysis_data(max_entries=8, show_spinner="Testing percentile cutoffs…")
def _automatic_scan(
    revision: tuple, interval: tuple[int, int], step: int, _profile: pd.DataFrame,
) -> tuple[pd.DataFrame | None, str | None]:
    percentiles = range(interval[0], interval[1] + 1, step)
    unit = _profile.columns[0]
    thresholds = _profile[unit].quantile(np.asarray(percentiles) / 100).to_numpy()
    # Keep each legacy fitter's row order. Gene cutoffs include all measured X
    # values even when a particular sample cannot contribute to the tests.
    rows = _profile.sort_values("NES") if unit == "NES" else _profile.loc[valid_endpoint(_profile)]
    values = rows[unit].to_numpy()
    partitions = {}
    records = []
    sizes = []
    for percentile, threshold in zip(percentiles, thresholds, strict=True):
        low = values < threshold
        # Within this fixed vector the Low sets are nested. Equal sizes therefore
        # identify identical partitions even when interpolated thresholds differ.
        n_low = int(low.sum())
        if n_low not in partitions:
            try:
                partitions[n_low] = _partition_fit(revision, n_low, rows, low)
            except (ConvergenceError, ValueError, ArithmeticError, np.linalg.LinAlgError):
                reason = (
                    "a group had no valid endpoint samples" if n_low in (0, len(rows))
                    else "the log-rank test or Cox model could not be estimated"
                )
                return None, f"The automatic scan failed at percentile {percentile} because {reason}."
        p, hr = partitions[n_low]
        records.append((percentile, threshold, p, hr, 1 / hr))
        sizes.append(n_low)
    scan = pd.DataFrame(records, columns=[
        "Threshold_Percentage", "Threshold_Value", "P_Value", "HR", "HR_reciprocal",
    ])
    # The complete grid, including repeated partitions, defines the BH family.
    scan["P_Value_FDR"] = multipletests(scan.P_Value, method="fdr_bh")[1]
    if unit == "Expression":
        scan["N_Low"] = sizes
        scan["N_High"] = len(rows) - scan.N_Low
    return scan, None


def _fallback(values: pd.Series, eligible: pd.Series, reason: str) -> tuple[float, str]:
    for percentile in (50, 25, 75):
        threshold = float(values.quantile(percentile / 100))
        if eligible.le(threshold).any() and eligible.gt(threshold).any():
            return threshold, (
                f"{reason} The {percentile}th percentile was used instead. "
                "Values equal to this fallback threshold are in Low."
            )
    raise ValueError(f"{reason} Fallback percentiles could not form two groups with valid endpoints.")


def group_expression(
    expression: pd.Series, survival: pd.DataFrame, method: str, *, endpoint: str, **options,
) -> GroupResult:
    """Assign every finite expression value, then select analysis rows by endpoint."""
    profile = _aligned(expression, survival, "Expression")
    if len(profile) < 2:
        raise ValueError("At least two samples with finite expression are required.")
    if profile.Expression.nunique() < 2:
        raise ValueError("Expression is constant in the selected samples.")
    return _group_profile(profile, expression.name, endpoint, method, **options)


def group_scores(scores: pd.Series, survival: pd.DataFrame, method: str, **options) -> GroupResult:
    """Use only scored samples with complete endpoints for both thresholds and survival."""
    profile = matched_scores(scores, survival)
    if len(profile) < 2:
        raise ValueError("At least two scored samples with a valid endpoint are required.")
    if profile.NES.nunique() < 2:
        raise ValueError("NES is constant in the samples with a valid endpoint.")
    return _group_profile(profile, scores.name, None, method, **options)


def _group_profile(
    profile: pd.DataFrame, name, endpoint, method: str, *, percentile: int = 50,
    limits: tuple[int, int] = (33, 66), cutoff: float | None = None,
    interval: tuple[int, int] = (10, 90), step: int = 1, exclude: bool = False,
    elbow_mode: str = BOTH,
) -> GroupResult:
    """Apply the legacy boundary conventions before masking Intermediate samples."""
    unit = profile.columns[0]
    values = profile[unit]
    eligible = valid_endpoint(profile)
    scan = fallback = None
    if method == "Automatic":
        if not 5 <= interval[0] <= interval[1] <= 95 or step not in (1, 5, 10):
            raise ValueError("Choose percentiles from 5 to 95 and a step of 1, 5 or 10.")
        key = (unit, name, endpoint, _LIFELINES_VERSION, _SCAN_MODELS[unit], _content_key(profile))
        scan, reason = _automatic_scan(key, interval, step, profile)
        if scan is None:
            threshold, fallback = _fallback(values, values[eligible], reason)
        else:
            threshold = scan.loc[scan.P_Value.idxmin(), "Threshold_Value"]
    elif method == ELBOW:
        thresholds, codes = elbow_partition(values, elbow_mode)
        profile["Cluster"] = np.asarray(ELBOW_LABELS[elbow_mode])[codes]
    elif method == "Median":
        threshold = values.median()
    elif method == "Single percentile":
        if not 10 <= percentile <= 90:
            raise ValueError("Choose a percentile from 10 to 90.")
        threshold = values.quantile(percentile / 100)
    elif method == f"{unit} cutoff":
        threshold = values.median() if cutoff is None else cutoff
    elif method == "Two percentiles":
        if not 10 <= limits[0] <= limits[1] <= 90:
            raise ValueError("Choose ordered percentiles from 10 to 90.")
        lower, upper = values.quantile(np.asarray(limits) / 100)
        thresholds = float(lower), float(upper)
        profile["Cluster"] = np.select(
            [values.lt(lower), values.gt(upper)], ["Low", "High"], default="Intermediate",
        )
    else:
        raise ValueError(f"Unknown separation method {method!r}.")

    if method not in ("Two percentiles", ELBOW):
        thresholds = (float(threshold),)
        low = values.le(threshold) if method == "Median" or fallback else values.lt(threshold)
        profile["Cluster"] = np.where(low, "Low", "High")
    if profile.Cluster.nunique() != len(thresholds) + 1:
        raise ValueError("A survival group is empty. Choose different thresholds.")

    rows = profile.loc[eligible, ["Time", "Status", "Cluster"]].astype({"Status": int})
    result = GroupResult(profile, rows, thresholds, scan, fallback, elbow_mode if method == ELBOW else None)
    return result.exclude_intermediate() if len(thresholds) == 2 and exclude else result
