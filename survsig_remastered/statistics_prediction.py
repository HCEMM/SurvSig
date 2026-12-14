"""Direct standardization of fitted cluster Cox models on the same complete cases.

The target is the observed mix of clinical profiles, held fixed in each cluster.
The model-based delta variance includes both the Breslow baseline hazard and the
coefficient covariance, including the dependence of the baseline on the fitted
coefficients. See SAS/STAT PHREG, Survivor Function Estimators, Direct Adjusted
Survival Curve, https://support.sas.com/documentation/cdl/en/statug/67523/HTML/default/statug_phreg_details54.htm
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.special import ndtri

_BLOCK_CELLS = 262_144  # At most 2 MiB per time-by-profile array in the supported cohorts.
_Z = ndtri(.975)


@dataclass(frozen=True)
class _Fit:
    name: str
    beta: np.ndarray
    covariance: np.ndarray
    increments: np.ndarray


@dataclass(frozen=True)
class CoxPrediction:
    """Only numeric model inputs and cluster levels. No identifiers or estimators."""

    clusters: tuple[str, ...]  # reference first, then the indicator columns
    followup: np.ndarray
    times: np.ndarray
    events: np.ndarray
    risk_start: np.ndarray
    design: csr_matrix
    fits: tuple[_Fit, ...]


def prepare_prediction(training, cases, terms, primary, unadjusted) -> CoxPrediction:
    """Snapshot the shared design and lifelines' Breslow jumps before discarding the fits."""
    groups = terms.loc[terms.Variable.eq("Cluster")]
    levels = (groups.Reference.iloc[0], *groups.Contrast)
    ends = cases.groupby("Cluster", observed=True).Time.max().reindex(list(levels)).to_numpy(float)
    time = training.Time.to_numpy(float)
    order = np.argsort(time)
    times, events = np.unique(time[training.Status.eq(1).to_numpy(bool)], return_counts=True)
    # fit_cox_details always encodes Cluster first. The nested model uses that same prefix.
    design = csr_matrix(training[primary.params_.index].to_numpy(float)[order])
    fits = []
    for name, model in ((terms.Model.iloc[0], primary), ("Unadjusted", unadjusted)):
        if model is not None:
            jumps = model.baseline_hazard_.loc[times].iloc[:, 0].to_numpy(copy=True)
            if not np.all(np.isfinite(jumps) & (jumps > 0)):
                raise ValueError("The baseline hazard could not be estimated at every event time.")
            fits.append(_Fit(name, model.params_.to_numpy(copy=True),
                             model.variance_matrix_.to_numpy(copy=True), jumps))
    return CoxPrediction(levels, ends, times, events, time[order].searchsorted(times), design, tuple(fits))


def _baseline_terms(prediction, design, fit, center):
    """Return conditional baseline variance and minus its derivative w.r.t. beta.

    A tied event time has one jump d/R, with all subjects at that time still
    at risk (including censorings). Summing backwards gives every risk set once.
    """
    risk = np.exp(design @ fit.beta - center)
    weighted = design.multiply(risk[:, None]).toarray()
    np.cumsum(weighted[::-1], axis=0, out=weighted[::-1])
    factor = fit.increments ** 2 / prediction.events  # d/R²
    derivative = weighted[prediction.risk_start]
    derivative *= factor[:, None]
    np.cumsum(derivative, axis=0, out=derivative)
    return factor.cumsum(), derivative


def _bounds(survival, variance):
    """Approximate pointwise log-minus-log intervals, with exact boundary values."""
    lower, upper = survival.copy(), survival.copy()
    interior = (survival > 0) & (survival < 1)
    s = survival[interior]
    h = -np.log(s)
    width = _Z * np.sqrt(np.maximum(0, variance[interior])) / (s * h)
    with np.errstate(over="ignore"):
        lower[interior] = np.exp(-np.exp(np.log(h) + width))
        upper[interior] = np.exp(-np.exp(np.log(h) - width))
    return lower, upper


def _model_curves(prediction, fit, confidence):
    k = len(prediction.clusters) - 1
    x = prediction.design[:, :len(fit.beta)]
    # The fitted baseline uses centered predictors. Collapse identical clinical
    # profiles, retaining their exact frequencies in the complete-case cohort.
    center = (x @ fit.beta).mean()
    if len(fit.beta) == k:
        profiles, weights = np.empty((1, 0)), np.ones(1)
    else:
        profiles, counts = np.unique(x[:, k:].toarray(), axis=0, return_counts=True)
        weights = counts / counts.sum()
    clinical = profiles @ fit.beta[k:] - center
    hazard = fit.increments.cumsum()
    if confidence:
        baseline_var, derivative = _baseline_terms(prediction, x, fit, center)
    block = max(1, _BLOCK_CELLS // len(weights))
    for i, (level, end) in enumerate(zip(prediction.clusters, prediction.followup)):
        risks = np.exp(clinical + (fit.beta[i - 1] if i else 0))
        n = prediction.times.searchsorted(end, side="right")
        # Preserve the left limit at 0 even with an observed event at 0.
        times = np.r_[0., prediction.times[:n]]
        estimates = np.full((n + 1, 3), np.nan)
        estimates[0, 0] = 1.
        if confidence:
            estimates[0, 1:] = 1.
        for start in range(0, n, block):
            stop = min(start + block, n)
            dest = estimates[start + 1:stop + 1]
            h = hazard[start:stop, None]
            individual = np.exp(-h * risks)
            # At tiny first jumps a floating-point weighted sum can exceed 1 by an ulp.
            dest[:, 0] = np.minimum(individual @ weights, 1.)
            if not confidence:
                continue
            # Different subjects share one baseline and beta. Average the
            # derivatives first, then take the variance of that mean curve.
            individual *= risks * weights
            slope = individual.sum(axis=1)
            gradient = derivative[start:stop] * slope[:, None]
            if i:
                gradient[:, i - 1] -= h[:, 0] * slope
            gradient[:, k:] -= h * (individual @ profiles)
            variance = slope**2 * baseline_var[start:stop]
            variance += np.einsum("ij,ij->i", gradient @ fit.covariance, gradient)
            dest[:, 1], dest[:, 2] = _bounds(dest[:, 0], variance)
        if times[-1] < end:  # last observation in this cluster was censored
            times = np.append(times, end)
            estimates = np.vstack((estimates, estimates[-1]))
        yield pd.DataFrame({
            "Model": fit.name, "Cluster": level, "Time": times, "Survival": estimates[:, 0],
            "Lower 95% CI": estimates[:, 1], "Upper 95% CI": estimates[:, 2],
        })


def survival_curves(prediction: CoxPrediction, *, confidence: bool) -> pd.DataFrame:
    """Right-continuous model curves, ending at each cluster's last observed time.

    Both models standardize over all complete cases. At a zero-time event, the
    second row at zero contains the post-event value. Disabled CI columns are NaN.
    """
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        frames = [frame for fit in prediction.fits for frame in _model_curves(prediction, fit, confidence)]
    return pd.concat(frames, ignore_index=True)
