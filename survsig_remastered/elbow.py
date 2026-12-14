"""Kneedle-inspired bends on rank curves, independent of display and survival fits.

Work from each extreme towards the flat part of the curve. A bend is a
positive peak of normalized progress minus normalized rank. Use the same
rule for decreasing Finder scores and the two ends of an increasing profile.
"""

from __future__ import annotations

import numpy as np

from .analysis_data_cache import cache_analysis_data
from .numerical_cache import _content_key

ELBOW = "Elbow (Distribution)"
BOTH = "Both elbows"
LOWER = "Lower elbow"
UPPER = "Upper elbow"


def _bend(curve: np.ndarray) -> int | None:
    """Zero-based peak index on a monotone curve, or None for weak/unstable bends."""
    n = len(curve)
    if n < 5 or curve[0] == curve[-1]:
        return None
    progress = (curve - curve[0]) / (curve[-1] - curve[0])
    distance = progress - np.linspace(0., 1., n)
    # Check that the peak survives a local moving average. Bound the window
    # so a long tail of low scores cannot obscure a small top gene set.
    radius = min(16, max(1, n // 80))
    span = 2 * radius + 1
    sums = np.cumsum(np.r_[0., distance])
    smooth = (sums[span:] - sums[:-span]) / span
    peak = int(smooth.argmax()) + radius
    # Six percent of the normalized range, with a higher floor for short
    # noisy profiles. Reject competing peaks far from the smoothed maximum.
    if smooth[peak - radius] < max(.06, .65 / np.sqrt(n)):
        return None
    raw = int(distance.argmax())
    if abs(raw - peak) > max(2 * radius, .05 * n):
        return None
    return raw


def finder_k(scores) -> int | None:
    """Suggest K on the entire descending reference ranking before any budget cap."""
    values = np.asarray(scores, dtype=float)
    return _rank_cut(_content_key(values), values)


@cache_analysis_data(max_entries=16)
def _rank_cut(key, _values):
    # Ignore artificial plot heights and missing scores. Count +inf at the
    # head of the original ranking when mapping back to a one-based K.
    ranks = np.flatnonzero(np.isfinite(_values))
    values = _values[ranks]
    bend = _bend(values)
    if bend is None:
        return None
    # If the flat part starts with a tie, end the selection before the
    # plateau. Otherwise retain the point at the bend.
    if values[bend] == values[bend + 1]:
        bend -= 1
    return int(ranks[bend]) + 1


def _tail_size(tail, anchor):
    # Anchor the chord just inside the extreme to limit the influence of
    # isolated outliers. All observations still count towards group sizes.
    bend = _bend(tail[anchor:])
    if bend is None:
        return None
    boundary = bend + anchor
    # The first member of a plateau belongs to the central group. Never
    # divide a run of equal observations, including ties across the anchor.
    if tail[boundary - 1] == tail[boundary]:
        return None
    return boundary


@cache_analysis_data(max_entries=16)
def _tails(key, _values):
    """Cache only two scalar results, shared by preview, grouping and modes."""
    ordered = np.sort(_values)
    n = len(ordered)
    middle = (n + 1) // 2
    anchor = n // 50
    minimum = max(5, (n + 9) // 10)
    low = _tail_size(ordered[:middle], anchor)
    high = _tail_size(ordered[::-1][:middle], anchor)
    lower = (low, float(ordered[low])) if low is not None and low >= minimum else None
    upper = (high, float(ordered[n - high])) if high is not None and high >= minimum else None
    return minimum, lower, upper


def distribution_cutoffs(values, mode: str = BOTH) -> tuple[float, ...]:
    """Return the first value of each right-hand group. Use < vs >= for all cuts."""
    if mode not in (LOWER, UPPER, BOTH):
        raise ValueError(f"Unknown elbow mode {mode!r}.")
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    if not finite.all():
        values = values[finite]
    minimum, lower, upper = _tails(_content_key(values), values)
    if mode == LOWER and lower:
        return (lower[1],)
    if mode == UPPER and upper:
        return (upper[1],)
    if mode == BOTH and lower and upper and len(values) - lower[0] - upper[0] >= minimum:
        return lower[1], upper[1]
    available = [name for name, result in ((LOWER, lower), (UPPER, upper)) if result]
    hint = f"Try {' or '.join(available)}." if available else "Choose another separation method."
    raise ValueError(
        f"No clear elbow detected for this grouping. Each group needs at least {minimum:,} samples "
        f"(10% of the profile, minimum 5). {hint}"
    )
