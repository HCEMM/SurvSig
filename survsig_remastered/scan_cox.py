"""Specialize the single-covariate Efron sums in automatic percentile scans."""

import numpy as np
from lifelines.fitters.coxph_fitter import SemiParametricPHFitter


class CutoffCox(SemiParametricPHFitter):
    """Keep lifelines' standardization, fitting, convergence and batch-mode decisions.

    The non-batch solver normally iterates over every sample at every Newton step.
    For the unweighted High vs Low contrast the three risk sums are scalars.
    Evaluate events with the same tie count together, in descending time order.
    """

    def _get_efron_values_single(self, X, T, E, weights, entries, beta):
        events = np.flatnonzero(E.to_numpy()[::-1])
        if (X.shape[1] != 1 or entries is not None or not events.size
                or not np.all(weights.to_numpy() == 1)):
            return super()._get_efron_values_single(X, T, E, weights, entries, beta)

        times = T.to_numpy()
        event_times = times[::-1][events]
        starts = np.r_[0, np.flatnonzero(np.diff(event_times)) + 1]
        counts = np.diff(np.r_[starts, events.size])
        # Include all subjects censored at the event time in its risk set.
        last = len(times) - 1 - np.searchsorted(times, event_times[starts], side="left")
        x = X.to_numpy()[::-1, 0]
        score = np.exp(np.dot(X.to_numpy(), beta))[::-1]
        score_x = score * x
        terms = np.column_stack((score, score_x, x * score_x))
        risk = terms.cumsum(axis=0)[last]

        # Preserve the order of the scalar additions in the lifelines solver.
        # In particular, do not replace sequential cumsums by pairwise reductions.
        parts = np.empty((len(starts), 5))
        for count in np.unique(counts):
            rows = np.flatnonzero(counts == count)
            ordinal = np.arange(count)
            deaths = events[starts[rows, None] + ordinal]
            observed = x[deaths].cumsum(axis=1)[:, -1]
            tie_0, tie_1, tie_2 = terms[deaths].cumsum(axis=1)[:, -1].T
            risk_0, risk_1, risk_2 = risk[rows].T
            fraction = ordinal / count
            inverse = 1.0 / (risk_0[:, None] - fraction * tie_0[:, None])
            expected = (risk_1[:, None] - fraction * tie_1[:, None]) * inverse
            second = (np.einsum("i,ij->i", risk_2, inverse)
                      - np.einsum("i,ij->i", tie_2, fraction * inverse))
            squared = (expected[:, None, :] @ expected[:, :, None])[:, 0, 0]
            parts[rows] = np.column_stack((
                observed, -expected.sum(axis=1), observed * beta[0],
                np.log(inverse).sum(axis=1), squared - second,
            ))

        gradient = parts[:, :2].ravel().cumsum()[-1]
        log_likelihood = parts[:, 2:4].ravel().cumsum()[-1]
        hessian = parts[:, 4].cumsum()[-1]
        return np.array([[hessian]]), np.array([gradient]), log_likelihood
