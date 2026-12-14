"""Deployment-wide sample admission and independent display budgets."""
import os

DEFAULT_SAMPLE_LIMIT = 5_000
LIMIT_ENV = "SURVSIG_MAX_SAMPLES"

INTERACTIVE_POINT_LIMIT = 1_000_000
SVG_POINT_LIMIT = 2_000
# The consensus heatmap is square in the sample count, independent of scatter points.
INTERACTIVE_CONSENSUS_LIMIT = 2_000
FINE_CUTOFF_LIMIT = 1_000


def sample_limit() -> int:
    """Zero is an explicit operator opt-out. A typo cannot silently disable the cap."""
    raw = os.environ.get(LIMIT_ENV, "")
    try:
        value = int(raw)
    except ValueError:
        return DEFAULT_SAMPLE_LIMIT
    return value if value >= 0 else DEFAULT_SAMPLE_LIMIT


def over_limit(count: int) -> bool:
    limit = sample_limit()
    return 0 < limit < count


def check_saved_count(count: int) -> None:
    if over_limit(count):
        raise ValueError(
            f"This session selects {count:,} samples. This installation allows {sample_limit():,}. "
            "Narrow the selection in the original installation and save it again, "
            "or restore it on an installation with a higher limit."
        )


def use_static(point_count: int) -> bool:
    """The threshold applies to rendered observations, never to the statistical sample."""
    return point_count > INTERACTIVE_POINT_LIMIT


def use_webgl(point_count: int) -> bool:
    """Keep large point layers interactive without one SVG node per observation."""
    return SVG_POINT_LIMIT < point_count <= INTERACTIVE_POINT_LIMIT
